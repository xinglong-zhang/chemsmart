"""
Node-limited batches: many tasks packed onto the nodes of one allocation.

``chemsmart sub -N`` asks the scheduler for N whole nodes and runs every task
inside that one allocation, with as many tasks on each node at a time as its
cores, memory and GPUs allow. SLURM places tasks with ``srun --exact``; PBS
and LSF start them on named hosts.

The submitter writes a :class:`NodeBatch` to a manifest file, and the submit
script runs it inside the allocation through :func:`run_node_batch`.
"""

import json
import logging
import os
import queue
import shlex
import shutil
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence, Union

from chemsmart.jobs import SHELL_LAUNCHERS, SLURM_STEP_INHERITED_ENV_VARS

logger = logging.getLogger(__name__)

NODE_BATCH_TASK_ID_ENV_VAR = "CHEMSMART_TASK_ID"


@dataclass(frozen=True)
class NodeBatch:
    """Tasks packed onto the whole nodes of one scheduler allocation.

    Attributes:
        manifest_path: File that stores the batch. The task script is in the
            same directory, and task outputs are collected beside it.
        num_nodes: Nodes in the allocation.
        node: Resources of one node (``cores``, ``mem_gb``, ``gpus``).
        task: Resources of one task, with the same keys as *node*.
        placement: How tasks reach a node: ``{"kind": "slurm"}``, or
            ``{"kind": "hosts"}`` with ``host_file_env`` and ``launchers``.
        task_script: Name of the script that runs one task.
        labels: Task labels in order; task id 1 is the first label.
    """

    manifest_path: Path
    num_nodes: int
    node: Mapping[str, int]
    task: Mapping[str, int]
    placement: Mapping[str, Any]
    task_script: str
    labels: Sequence[str]

    @classmethod
    def from_manifest(cls, manifest_path: Union[str, Path]) -> "NodeBatch":
        """Read a batch written by :meth:`write_manifest`."""
        manifest_path = Path(manifest_path).resolve()
        return cls(
            manifest_path=manifest_path,
            **json.loads(manifest_path.read_text()),
        )

    def write_manifest(self) -> None:
        """Write the batch to ``manifest_path`` as JSON."""
        manifest = {
            "num_nodes": self.num_nodes,
            "node": dict(self.node),
            "task": dict(self.task),
            "placement": dict(self.placement),
            "task_script": self.task_script,
            "labels": list(self.labels),
        }
        with open(self.manifest_path, "w") as f:
            json.dump(manifest, f, indent=2)

    @property
    def uses_slurm(self) -> bool:
        """Whether SLURM places the tasks, rather than a host launcher."""
        return self.placement["kind"] == "slurm"

    @property
    def output_dir(self) -> Path:
        """Directory holding task outputs until they reach the batch log."""
        return Path(self.manifest_path).with_suffix(".tasks")

    @property
    def tasks_per_node(self) -> int:
        """How many tasks fit on one node at the same time.

        The scarcest resource sets the limit, e.g. 128 cores / 2 per
        task = 64. Raises ``ValueError`` if a task does not fit on a node.
        """
        for name in ("cores", "mem_gb"):
            if self.task[name] < 1:
                raise ValueError(f"Each task needs at least 1 for {name}.")
            if self.task[name] > self.node[name]:
                raise ValueError(
                    f"A task needs {name}={self.task[name]} but a node has "
                    f"only {self.node[name]}."
                )
        task_gpus = self.task.get("gpus") or 0
        node_gpus = self.node.get("gpus") or 0
        if task_gpus > node_gpus:
            raise ValueError(
                f"A task needs gpus={task_gpus} but a node has only "
                f"{node_gpus}."
            )
        per_node = min(
            self.node["cores"] // self.task["cores"],
            self.node["mem_gb"] // self.task["mem_gb"],
        )
        if task_gpus:
            per_node = min(per_node, node_gpus // task_gpus)
        return per_node

    @property
    def step_command(self) -> list[str]:
        """The ``srun`` prefix that places one task inside the allocation.

        ``--exact`` gives the step only the cores it asks for, so Slurm packs
        steps onto any node with free cores and starts the next as one ends.
        """
        command = [
            "srun",
            "--exact",
            "--nodes=1",
            "--ntasks=1",
            f"--cpus-per-task={self.task['cores']}",
            f"--mem={self.task['mem_gb']}G",
        ]
        if self.task.get("gpus"):
            command.append(f"--gres=gpu:{self.task['gpus']}")
        return command

    def run(self) -> int:
        """Run every task, keeping all task slots busy.

        Runs inside the scheduler allocation. Each node offers
        ``tasks_per_node`` slots; a task takes a free slot and the next task
        starts on it as soon as it finishes. Every task runs the batch's task
        script, which sets up the job environment and writes the task's
        output and exit status next to the manifest; those are then written
        to the batch log as one headed block per task, as array tasks do.

        Returns:
            int: 1 if any task failed, else 0.
        """
        tasks_per_node = self.tasks_per_node
        self.output_dir.mkdir(exist_ok=True)

        # Spread slots round-robin so early tasks use every node.
        slots: queue.SimpleQueue = queue.SimpleQueue()
        prefixes = self._launch_prefixes()
        for _ in range(tasks_per_node):
            for prefix in prefixes:
                slots.put(prefix)
        num_slots = tasks_per_node * len(prefixes)
        env = self._step_env()
        log_lock = threading.Lock()

        logger.info(
            "Running %s task(s), at most %s at once",
            len(self.labels),
            num_slots,
        )
        with ThreadPoolExecutor(
            max_workers=max(1, min(num_slots, len(self.labels)))
        ) as pool:
            codes = list(
                pool.map(
                    lambda task_id: self._run_task(
                        task_id, slots, env, log_lock
                    ),
                    range(1, len(self.labels) + 1),
                )
            )
        with suppress(OSError):
            self.output_dir.rmdir()
        return self._report(codes)

    @staticmethod
    def read_hosts(host_file: Union[str, Path]) -> list[str]:
        """Return the distinct hosts listed in a scheduler host file, in order.

        PBS (``PBS_NODEFILE``) and LSF (``LSB_DJOB_HOSTFILE``) list a host
        once per core or slot; each host is returned once.
        """
        hosts = []
        for line in Path(host_file).read_text().splitlines():
            host = line.split()[0] if line.strip() else ""
            if host and host not in hosts:
                hosts.append(host)
        if not hosts:
            raise ValueError(f"No hosts listed in {host_file}.")
        return hosts

    @staticmethod
    def select_launcher(launchers: Sequence[Sequence[str]]) -> list[str]:
        """Return the first launcher whose program is available on ``PATH``.

        Each launcher is a command prefix with a ``{host}`` placeholder, e.g.
        ``["pbsdsh", "-h", "{host}", "--"]``.
        """
        for launcher in launchers:
            if shutil.which(launcher[0]):
                return list(launcher)
        names = ", ".join(launcher[0] for launcher in launchers)
        raise RuntimeError(
            f"None of the node launchers ({names}) is available; set "
            "NODE_LAUNCHER in the server yaml, e.g. 'ssh {host}'."
        )

    def _launch_prefixes(self) -> list[list[str]]:
        """Return one launch prefix per node of the allocation.

        SLURM places each task itself (``srun --exact``); other schedulers
        start it on a named host from the allocation's host file.
        """
        if self.uses_slurm:
            return [self.step_command] * self.num_nodes
        variable = self.placement["host_file_env"]
        host_file = os.environ.get(variable)
        if not host_file:
            raise RuntimeError(
                f"{variable} is not set; run the node batch inside its "
                "scheduler allocation."
            )
        launcher = self.select_launcher(self.placement["launchers"])
        return [
            [part.replace("{host}", host) for part in launcher]
            for host in self.read_hosts(host_file)
        ]

    def _step_env(self) -> Optional[dict[str, str]]:
        """Return the environment for launching a task, or None to inherit.

        SLURM steps must not see allocation-level settings that conflict
        with their own flags.
        """
        if not self.uses_slurm:
            return None
        return {
            key: value
            for key, value in os.environ.items()
            if key not in SLURM_STEP_INHERITED_ENV_VARS
        }

    def _run_task(
        self,
        task_id: int,
        slots: queue.SimpleQueue,
        env: Optional[Mapping[str, str]],
        log_lock: threading.Lock,
    ) -> int:
        """Run one task on the next free slot and return its exit code."""
        output = self.output_dir / f"task{task_id}"
        # Clear leftover capture files for this task from any previously
        # killed run so a failed launch cannot read a stale exit code.
        for suffix in (".out", ".err", ".status"):
            Path(f"{output}{suffix}").unlink(missing_ok=True)
        task_script = Path(self.manifest_path).parent / self.task_script
        task_args = [str(task_script), str(task_id), str(output)]
        prefix = slots.get()
        if Path(prefix[0]).name in SHELL_LAUNCHERS:
            task_args = [shlex.quote(arg) for arg in task_args]
        try:
            result = subprocess.run(
                [*prefix, "bash", *task_args],
                capture_output=True,
                text=True,
                stdin=subprocess.DEVNULL,
                env=env,
                check=False,
            )
        finally:
            slots.put(prefix)
        status = Path(f"{output}.status")
        # A missing status means the task script never reached the job.
        code = (
            int(status.read_text())
            if status.exists()
            else (result.returncode or 1)
        )
        with log_lock:
            self._log_task_output(task_id, output, result, code)
        status.unlink(missing_ok=True)
        return code

    def _log_task_output(
        self,
        task_id: int,
        output: Path,
        result: subprocess.CompletedProcess,
        code: int,
    ) -> None:
        """Move one task's output into the batch log as a headed block.

        *result* is the launcher's own process, whose messages follow the
        output captured by the task script.
        """
        name = f"task {task_id} ({self.labels[task_id - 1]})"
        for stream, suffix, launcher_text in (
            (sys.stdout, ".out", result.stdout),
            (sys.stderr, ".err", result.stderr),
        ):
            path = Path(f"{output}{suffix}")
            text = path.read_text() if path.exists() else ""
            text += launcher_text
            stream.write(f"===== BEGIN {name} =====\n{text}")
            if text and not text.endswith("\n"):
                stream.write("\n")
            stream.write(f"===== END {name} (exit={code}) =====\n")
            stream.flush()
            path.unlink(missing_ok=True)

    def _report(self, codes: Sequence[int]) -> int:
        """Print a summary and return 1 if any task failed, else 0."""
        failed = [
            label
            for label, code in zip(self.labels, codes, strict=True)
            if code
        ]
        print(
            f"Node batch finished: {len(self.labels) - len(failed)} "
            f"succeeded, {len(failed)} failed."
        )
        if failed:
            print("Failed tasks: " + ", ".join(failed))
        return 1 if failed else 0


def run_node_batch(manifest_path: Union[str, Path]) -> int:
    """Run the node batch stored in *manifest_path*.

    Entry point called by the generated submit script. Returns 1 if any task
    failed, else 0.
    """
    return NodeBatch.from_manifest(manifest_path).run()
