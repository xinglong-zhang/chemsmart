import inspect
import json
import logging
import os
import shlex
import sys
from abc import abstractmethod
from typing import Optional

from chemsmart.settings.executable import (  # noqa: F401
    CRESTExecutable,
    Executable,
    GaussianExecutable,
    NCIPLOTExecutable,
    ORCAExecutable,
    PySCFExecutable,
    XTBExecutable,
)
from chemsmart.settings.user import CHEMSMARTUserSettings
from chemsmart.utils.mixins import RegistryMixin
from chemsmart.utils.utils import quote_path

user_settings = CHEMSMARTUserSettings()


logger = logging.getLogger(__name__)

# These jobs run in Python, so server.yaml has no program section for them
PYTHON_PROGRAMS = ("grouper", "iterate", "sterimol", "thermochemistry")

# Mail directives that would notify per array task; strip them from array
# scripts so arrays use the submitter's array-level mail policy instead.
_MAIL_DIRECTIVE_PREFIXES = (
    "#PBS -m ",
    "#PBS -M ",
    "#SBATCH --mail-type=",
    "#SBATCH --mail-user=",
)


def _without_mail_directives(directives):
    """Return *directives* with mail-related scheduler lines removed."""
    if directives is None:
        return None
    lines = (
        directives.splitlines()
        if isinstance(directives, str)
        else list(directives)
    )
    kept = [
        line
        for line in lines
        if line.strip()
        and not any(
            line.strip().startswith(prefix)
            for prefix in _MAIL_DIRECTIVE_PREFIXES
        )
    ]
    if not kept:
        return None
    return "\n".join(kept) + "\n"


class RunScript:
    """
    Script generator for computational job execution.

    Creates Python scripts that handle job execution with proper environment
    setup and command line argument passing. Manages the execution context
    for computational chemistry jobs.

    Attributes:
        filename (str): Path to the output script file.
        batch (bool): Whether this is a batch job execution.
        cli_args: Command line arguments to pass to the job.
    """

    def __init__(self, filename, cli_args, batch=False):
        """
        Initialize the run script generator.

        Args:
            filename (str): Path where the script will be written.
            cli_args: Command line arguments for job execution.
            batch (bool): Whether this is a batch job. Defaults to False.
        """
        self.filename = filename
        self.batch = batch
        self.cli_args = cli_args

    def write(self):
        """
        Write the run script to the specified file.

        Creates a Python script file that can be executed to run the
        computational job with the specified arguments.
        """
        with open(self.filename, "w", encoding="utf-8") as f:
            self._write(f)

    def _write(self, f):
        """
        Write the script contents to the file handle.

        Generates a Python script with proper environment setup and
        job execution commands.

        Args:
            f: File handle to write the script contents to.
        """
        contents = f"""\
        #!/usr/bin/env python
        import os
        os.environ['OMP_NUM_THREADS'] = '1'
        
        from chemsmart.cli.run import run

        def run_job():
            run({self.cli_args!r})

        if __name__ == '__main__':
            run_job()
        """

        # Needed to remove leading whitespace in the docstring
        contents = inspect.cleandoc(contents)
        logger.debug(f"{self.cli_args!r}")

        f.write(contents)


class ArrayRunScript:
    """Shared array run script that selects CLI args by scheduler task id.

    Writes a per-array ``TASK_CLI`` map. Each array task resolves
    ``SLURM_ARRAY_TASK_ID`` / ``PBS_ARRAYID`` / ``LSB_JOBINDEX`` and runs
    the matching CLI list. Node batches run the same script with the task
    id in ``CHEMSMART_TASK_ID``.
    """

    def __init__(self, task_cli, filename):
        """
        Args:
            task_cli: Mapping of 1-based task id (int) to CLI arg lists.
            filename: Path for this array's run script.
        """
        self.filename = filename
        self.task_cli = {int(k): list(v) for k, v in task_cli.items()}

    def write(self):
        """Write the shared array run script."""
        with open(self.filename, "w") as f:
            self._write(f)

    def _write(self, f):
        contents = f"""\
        #!/usr/bin/env python
        import os

        os.environ['OMP_NUM_THREADS'] = '1'

        from chemsmart.cli.run import run

        TASK_CLI = {self.task_cli!r}


        def resolve_array_task_id():
            # A node batch passes its task id here; remove it so the job
            # run below never sees it.
            node_task_id = os.environ.pop('CHEMSMART_TASK_ID', '')
            if node_task_id:
                return int(node_task_id)
            for key in (
                'SLURM_ARRAY_TASK_ID',
                'PBS_ARRAYID',
                'LSB_JOBINDEX',
            ):
                value = os.environ.get(key)
                if value is None or value == '':
                    continue
                try:
                    return int(value)
                except ValueError as exc:
                    raise SystemExit(
                        f'Invalid {{key}}={{value!r}}; expected an integer '
                        f'task id.'
                    ) from exc
            raise SystemExit(
                'No supported array task environment variable found '
                '(CHEMSMART_TASK_ID / SLURM_ARRAY_TASK_ID / PBS_ARRAYID / '
                'LSB_JOBINDEX).'
            )


        def run_job():
            task_id = resolve_array_task_id()
            if task_id not in TASK_CLI:
                raise SystemExit(
                    f'Array task id {{task_id}} is not in TASK_CLI '
                    f'(keys={{sorted(TASK_CLI)}}).'
                )
            run(TASK_CLI[task_id])


        if __name__ == '__main__':
            run_job()
        """
        contents = inspect.cleandoc(contents)
        logger.debug("Array TASK_CLI keys: %s", sorted(self.task_cli))
        f.write(contents)


class Submitter(RegistryMixin):
    """
    Abstract base class for job submission systems.

    Provides the foundation for scheduler-specific job submitters that handle
    the creation and submission of computational chemistry jobs to various
    cluster management systems.

    Attributes:
        NAME (str): Class-level identifier for the submitter type.
        name (str): Instance identifier for
        this submitter (often same as NAME).
        job (Job): Job instance to be submitted.
        server (Server): Server configuration used for submission.
        kwargs (dict): Additional submission
        parameters passed through to subclasses.
    """

    NAME: Optional[str] = None
    SUPPORTS_ARRAY_JOBS: bool = False
    SUPPORTS_NODE_BATCH: bool = False

    def __init__(self, name, job, server, **kwargs):
        """
        Initialize the job submitter.

        Args:
            name (str): Name identifier for this submitter instance.
            job: Job instance to be submitted.
            server: Server configuration for submission.
            **kwargs: Additional submission parameters.
        """
        self.name = name
        self.job = job
        self.server = server
        self.kwargs = kwargs
        self.jobs = None
        self.array_concurrency = None
        self.batch_job = None

    def __str__(self):
        """
        String representation of the submitter.

        Returns:
            str: Human-readable submitter description.
        """
        return f"Submitter: {self.name}"

    def __eq__(self, other):
        """
        Check equality based on submitter name.

        Args:
            other (Submitter): Another submitter instance to compare.

        Returns:
            bool: True if submitter names are equal.
        """
        return self.name == other.name

    def __hash__(self):
        """
        Generate hash based on submitter name.

        Returns:
            int: Hash value for submitter name.
        """
        return hash(self.name)

    def __repr__(self):
        """
        Developer representation of the submitter.

        Returns:
            str: Detailed submitter representation for debugging.
        """
        return f"Submitter(name={self.name})"

    def __call__(self):
        """
        Create a submitter instance based on the name.

        Returns:
            Submitter: Configured submitter instance.

        Raises:
            ValueError: If no submitter is defined for the specified name.
        """
        submitter_cls = [
            s for s in Submitter.subclasses() if self.name == s.NAME
        ]
        if len(submitter_cls) == 0:
            raise ValueError(
                f"No submitter of defined name: {self.name}.\n"
                f"Available submitters: {Submitter.subclasses()}"
            )

        assert len(submitter_cls) == 1
        submitter_cls = submitter_cls[0]
        return submitter_cls(**self.kwargs)

    @classmethod
    def from_dict(cls, d):
        """
        Create a submitter instance from a dictionary.

        Args:
            d (dict): Dictionary containing submitter configuration.

        Returns:
            Submitter: Configured submitter instance.
        """
        return cls(**d)

    @property
    def submit_folder(self):
        """
        Get the submission folder for the job.

        Returns:
            str: Path to the job submission folder.
        """
        return self.job.folder

    @property
    def submit_script(self):
        """
        Get the submission script filename.

        Returns:
            str: Filename for the job submission script.
        """
        if self.job.label is not None:
            return f"chemsmart_sub_{self.job.execution_name}.sh"
        return "chemsmart_sub.sh"

    @property
    def array_label(self):
        """Return label used for array and node batch script naming.

        The ``BatchJob`` label once a batch is written, otherwise the
        template job's name.
        """
        if self.batch_job is not None:
            return self.batch_job.label
        if self.job is not None and self.job.label is not None:
            return self.job.execution_name
        return None

    @property
    def array_submit_script(self):
        """
        Get the array job submission script filename.

        Uses the ``BatchJob`` label when set, otherwise the template job
        label.
        """
        if self.array_label is not None:
            return f"chemsmart_sub_array_{self.array_label}.sh"
        return "chemsmart_sub_array.sh"

    @property
    def array_log_stem(self):
        """Basename for array job-name and shared stdout/stderr logs.

        Uses ``array_label`` when it already ends with ``_array``; otherwise
        appends ``_array``.
        """
        label = self.array_label if self.array_label is not None else "array"
        if label.endswith("_array"):
            return label
        return f"{label}_array"

    @property
    def array_run_script(self):
        """Per-array run script filename (avoids clobbering concurrent arrays)."""
        return f"chemsmart_run_array_{self.array_log_stem}.py"

    @property
    def array_stdout_file(self):
        """Shared scheduler stdout log for all array tasks."""
        return f"{self.array_log_stem}.out"

    @property
    def array_stderr_file(self):
        """Shared scheduler stderr log for all array tasks."""
        return f"{self.array_log_stem}.err"

    @property
    def array_log_lock_file(self):
        """Lock file used to serialize concurrent array log appends."""
        return f".{self.array_log_stem}.loglock"

    @property
    def node_batch_stem(self):
        """Basename for a node batch's job name, logs and manifest."""
        label = self.array_label if self.array_label is not None else "batch"
        return label if label.endswith("_nodes") else f"{label}_nodes"

    @property
    def node_batch_submit_script(self):
        return f"chemsmart_sub_{self.node_batch_stem}.sh"

    @property
    def node_batch_run_script(self):
        return f"chemsmart_run_{self.node_batch_stem}.py"

    @property
    def node_batch_task_script(self):
        return f"chemsmart_task_{self.node_batch_stem}.sh"

    @property
    def node_batch_manifest(self):
        return f"{self.node_batch_stem}.json"

    @property
    def run_script(self):
        """
        Get the run script filename.

        Returns:
            str: Filename for the job execution script.
        """
        if self.job.label is not None:
            return f"chemsmart_run_{self.job.execution_name}.py"
        return "chemsmart_run.py"

    @property
    def executable(self):
        """
        Get the executable configuration for the job's program.

        Returns:
            Executable | None: Instance of the ``Executable`` subclass
            whose ``PROGRAM`` matches ``job.PROGRAM``, or None for a job
            that runs in Python.

        Raises:
            ValueError: If no executable is registered for the job's program.

        Resolved from the ``Executable`` registry rather than a hardcoded
        if/elif chain, so a newly registered program works under ``sub`` as
        soon as it works under ``run``.
        """
        if str(self.job.PROGRAM or "").lower() in PYTHON_PROGRAMS:
            return None
        program = str(self.job.PROGRAM or "").upper()
        for executable_class in Executable.subclasses():
            if str(executable_class.PROGRAM or "").upper() == program:
                return executable_class.from_servername(self.server.name)
        raise ValueError(
            f"Program {self.job.PROGRAM} not supported: no Executable "
            f"subclass registered with PROGRAM={program!r}. Registered "
            f"programs: "
            f"{sorted(str(c.PROGRAM) for c in Executable.subclasses())}"
        )

    def write(self, cli_args):
        """
        Write the submission and run scripts for the job.

        Creates both the scheduler-specific submission script and the Python
        run script that will execute the computational job.

        Args:
            cli_args: Command line arguments for job execution.
        """
        if self.job.is_complete():
            logger.warning("Submitting an already complete job.")
        self._write_runscript(cli_args)
        self._write_submitscript()

    def write_array_job(
        self, batch_job, array_concurrency=None, cli_args=None
    ):
        """Write scripts for a scheduler array job over *batch_job*'s children.

        Creates one shared run script
        (``chemsmart_run_array_<array_log_stem>.py``) with a 1-based
        task-id → CLI map, and one array submit script
        (``chemsmart_sub_array_<label>.sh``). Each array task runs the shared
        script, which selects the matching CLI list from ``TASK_CLI`` using
        the scheduler array task id.

        Scheduler stdout/stderr are shared across all tasks
        (``<array_log_stem>.slurmout`` / ``.slurmerr``, or PBS/LSF equivalents).
        Each task buffers its output and appends a headed block under flock
        so concurrent tasks do not interleave.

        Args:
            batch_job: ``BatchJob`` whose children are the array tasks, in
                order (task id 1 → first child); its label names the scripts.
            array_concurrency: Optional concurrency throttle for scheduler
                array directives (SLURM ``--array=1-N%M``, PBS ``-J 1-N%M``,
                LSF ``-J "name[1-N%M]"``). When ``None``, no throttle is applied.
            cli_args: Shared CLI args for every task, or a sequence of
                per-job CLI arg lists, one per child.
        """
        if not batch_job.jobs:
            logger.warning("No jobs provided for array job")
            return

        if not self.SUPPORTS_ARRAY_JOBS:
            scheduler = self.NAME or self.name
            raise ValueError(
                f"Batch array submission is not supported for scheduler "
                f"{scheduler!r}. Use SLURM, PBS, or LSF, or submit "
                f"child jobs individually."
            )

        self.batch_job = batch_job
        self.jobs = list(batch_job.jobs)
        self.array_concurrency = array_concurrency

        self._write_array_runscripts(self.jobs, cli_args)
        self._write_array_submitscript(array_concurrency)

    @staticmethod
    def _normalize_array_task_cli(jobs, cli_args):
        """Return a 1-based task-id → CLI-args mapping for *jobs*."""
        num_jobs = len(jobs)
        if isinstance(cli_args, (list, tuple)) and len(cli_args) == num_jobs:
            if all(isinstance(item, (list, tuple)) for item in cli_args):
                return {
                    task_id: list(cli_args[task_id - 1])
                    for task_id in range(1, num_jobs + 1)
                }
        shared = list(cli_args) if cli_args is not None else []
        return {task_id: list(shared) for task_id in range(1, num_jobs + 1)}

    def write_node_batch_job(self, batch_job, num_nodes, task, cli_args=None):
        """Write scripts that run *batch_job*'s children on *num_nodes*.

        One allocation of *num_nodes* whole nodes runs every task; each task
        uses *task* resources (``cores``, ``mem_gb``, ``gpus``), so a node
        runs as many tasks at once as those allow. Tasks reuse the shared
        array run script (``TASK_CLI`` map) through a task script that sets
        up the job environment on whichever node runs the task; the
        scheduler's ``_node_batch_placement`` says how tasks reach a node.

        Submitters that set ``SUPPORTS_NODE_BATCH`` provide
        ``_node_batch_placement``, ``_write_node_batch_scheduler_options``
        and the ``node_batch_stdout_file``/``node_batch_stderr_file`` logs.

        Args:
            batch_job: ``BatchJob`` whose children are the tasks, in order
                (task id 1 is the first child); its label names the scripts.
            num_nodes: Nodes in the allocation.
            task: Resources of one task.
            cli_args: Shared CLI args, or one CLI list per child.
        """
        from chemsmart.jobs.batch import node_batch_tasks_per_node

        if not self.SUPPORTS_NODE_BATCH:
            raise ValueError(
                f"Node-limited batch submission (-N) is not supported for "
                f"scheduler {self.NAME or self.name!r}; use SLURM, PBS or "
                f"LSF."
            )
        if not batch_job.jobs:
            logger.warning("No jobs provided for node batch")
            return
        self.batch_job = batch_job
        self.jobs = list(batch_job.jobs)
        node = {
            "cores": self.server.num_cores,
            "mem_gb": self.server.mem_gb,
            "gpus": self.server.num_gpus or 0,
        }
        per_node = node_batch_tasks_per_node(node, task)
        placement = self._node_batch_placement()
        if placement["kind"] != "slurm" and task.get("gpus"):
            raise ValueError(
                "GPU jobs in a node batch need SLURM, which binds each job "
                f"to its own GPUs; {self.NAME} cannot."
            )

        task_cli = self._normalize_array_task_cli(self.jobs, cli_args)
        ArrayRunScript(task_cli, self.node_batch_run_script).write()
        self._write_node_batch_task_script()
        with open(self.node_batch_manifest, "w") as f:
            json.dump(
                {
                    "num_nodes": num_nodes,
                    "node": node,
                    "task": dict(task),
                    "placement": placement,
                    "task_script": self.node_batch_task_script,
                    "labels": [str(job.label) for job in self.jobs],
                },
                f,
                indent=2,
            )
        with open(self.node_batch_submit_script, "w") as f:
            self._write_bash_header(f)
            self._write_node_batch_scheduler_options(f, num_nodes)
            self._write_program_specifics(f)
            self._write_extra_commands(f)
            self._write_change_to_job_directory(f)
            f.write(
                'python -c "from chemsmart.jobs.batch import run_node_batch; '
                f'raise SystemExit(run_node_batch({self.node_batch_manifest!r}))"\n'
            )
        logger.info(
            "Wrote node batch of %s task(s): %s node(s) x %s task(s) per node",
            len(self.jobs),
            num_nodes,
            per_node,
        )

    def _write_node_batch_task_script(self):
        """Write the script that runs one node batch task on any node.

        Remote launchers (``pbsdsh``, ``blaunch``, ``ssh``) start a bare
        shell, so the script enters its own directory and repeats the job
        environment setup. It takes the task id and an output path prefix,
        and writes the task's stdout, stderr and exit status there.
        """
        with open(self.node_batch_task_script, "w") as f:
            self._write_bash_header(f)
            f.write('cd "$(dirname "$0")"\n\n')
            self._write_program_specifics(f)
            self._write_extra_commands(f)
            f.write('export CHEMSMART_TASK_ID="$1"\n')
            f.write(
                f"python {shlex.quote(self.node_batch_run_script)} "
                '>"$2.out" 2>"$2.err"\n'
            )
            f.write('echo $? >"$2.status"\n')
        os.chmod(self.node_batch_task_script, 0o755)

    def _host_placement(self, host_file_env, launchers):
        """Place tasks on hosts listed in *host_file_env*.

        *launchers* are command prefixes with a ``{host}`` placeholder,
        tried in order; the server's ``NODE_LAUNCHER`` replaces them.
        """
        if self.server.node_launcher is not None:
            launchers = [shlex.split(self.server.node_launcher)]
            if not any("{host}" in part for part in launchers[0]):
                raise ValueError(
                    "NODE_LAUNCHER must contain {host}, e.g. 'ssh {host}'."
                )
        return {
            "kind": "hosts",
            "host_file_env": host_file_env,
            "launchers": [list(launcher) for launcher in launchers],
        }

    def _write_array_runscripts(self, jobs, cli_args):
        """Write the per-array run script with a TASK_CLI map."""
        task_cli = self._normalize_array_task_cli(jobs, cli_args)
        runscript = ArrayRunScript(task_cli, self.array_run_script)
        logger.debug(
            "Writing shared array run script %s for %s task(s)",
            runscript.filename,
            len(task_cli),
        )
        runscript.write()

    def _write_array_submitscript(self, array_concurrency):
        """Write the array job submission script."""
        with open(self.array_submit_script, "w") as f:
            logger.debug(
                f"Writing array submission script: {self.array_submit_script}"
            )
            self._write_bash_header(f)
            self._write_array_scheduler_options(f, array_concurrency)
            self._write_program_specifics(f)
            self._write_extra_commands(f)
            self._write_change_to_job_directory(f)
            self._write_array_job_command(f)

    def _write_array_scheduler_options(self, f, array_concurrency):
        """Write scheduler options for array submission.

        Subclasses that set ``SUPPORTS_ARRAY_JOBS`` override this with
        scheduler-specific array directives.
        """
        scheduler = self.NAME or self.name
        raise ValueError(
            f"Batch array submission is not supported for scheduler "
            f"{scheduler!r}. Use SLURM, PBS, or LSF, or submit "
            f"child jobs individually."
        )

    def _write_array_job_command(self, f):
        """Write the command that runs the shared array run script.

        Exports the native 1-based scheduler task id
        (``SLURM_ARRAY_TASK_ID`` / ``PBS_ARRAYID`` / ``LSB_JOBINDEX``) as
        ``TASK_ID`` for log headers; the per-array run script reads the
        same environment variables to select the per-task CLI.

        Each task buffers its stdout/stderr, then emits a headed block to
        the shared scheduler logs under an exclusive flock so concurrent
        tasks do not interleave their output.
        """
        lock = self.array_log_lock_file
        run_script = self.array_run_script

        f.write("# Array job execution\n")
        f.write('if [ -n "$SLURM_ARRAY_TASK_ID" ]; then\n')
        f.write("  TASK_ID=$SLURM_ARRAY_TASK_ID\n")
        f.write('elif [ -n "$PBS_ARRAYID" ]; then\n')
        f.write("  TASK_ID=$PBS_ARRAYID\n")
        f.write('elif [ -n "$LSB_JOBINDEX" ]; then\n')
        f.write("  TASK_ID=$LSB_JOBINDEX\n")
        f.write("else\n")
        f.write(
            '  echo "Error: no supported array task environment '
            'variable found." >&2\n'
        )
        f.write("  exit 1\n")
        f.write("fi\n\n")
        f.write("TMP_OUT=$(mktemp)\n")
        f.write("TMP_ERR=$(mktemp)\n")
        f.write('trap \'rm -f "$TMP_OUT" "$TMP_ERR"\' EXIT\n\n')
        f.write("set +e\n")
        f.write(f'python {run_script} >"$TMP_OUT" 2>"$TMP_ERR"\n')
        f.write("status=$?\n")
        f.write("set -e\n\n")
        f.write(
            "# Serialize headed task blocks into shared array logs "
            f"(lock: {lock})\n"
        )
        f.write("(\n")
        f.write("  flock 9 || exit 1\n")
        f.write('  echo "===== BEGIN array task ${TASK_ID} ====="\n')
        f.write('  cat "$TMP_OUT"\n')
        f.write(
            '  echo "===== END array task ${TASK_ID} '
            '(exit=${status}) ====="\n'
        )
        f.write(f') 9>>"{lock}"\n\n')
        f.write("(\n")
        f.write("  flock 9 || exit 1\n")
        f.write('  echo "===== BEGIN array task ${TASK_ID} =====" >&2\n')
        f.write('  cat "$TMP_ERR" >&2\n')
        f.write(
            '  echo "===== END array task ${TASK_ID} '
            '(exit=${status}) =====" >&2\n'
        )
        f.write(f') 9>>"{lock}"\n\n')
        f.write("exit ${status}\n")

    def _write_runscript(self, cli_args):
        """
        Write the Python run script for job execution.

        Creates a Python script that handles the actual job execution
        with proper environment setup and argument passing.

        Args:
            cli_args: Command line arguments for the job.
        """
        runscript = RunScript(self.run_script, cli_args)
        logger.debug(f"Writing run script to: {runscript.filename}")
        runscript.write()

    def _write_submitscript(self):
        """
        Write the scheduler submission script.

        Creates a shell script with scheduler directives and job execution
        commands appropriate for the target cluster management system.
        """
        with open(self.submit_script, "w", encoding="utf-8") as f:
            logger.debug(f"Writing submission script to: {self.submit_script}")
            self._write_bash_header(f)
            self._write_scheduler_options(f)
            self._write_program_specifics(f)
            self._write_extra_commands(f)
            self._write_change_to_job_directory(f)
            self._write_job_command(f)

    @staticmethod
    def _format_walltime(hours, *, include_seconds=True):
        """Format an hour limit as ``H:MM:SS`` (SLURM/PBS) or ``H:MM`` (LSF).

        Avoids invalid scheduler directives such as ``48.0:00:00`` when
        ``-t/--time-hours`` supplies a float, and rounds fractional hours to
        the nearest second or minute.
        """
        if include_seconds:
            total_seconds = round(float(hours) * 3600)
            whole_hours, remainder = divmod(total_seconds, 3600)
            minutes, seconds = divmod(remainder, 60)
            return f"{whole_hours}:{minutes:02d}:{seconds:02d}"
        total_minutes = round(float(hours) * 60)
        whole_hours, minutes = divmod(total_minutes, 60)
        return f"{whole_hours}:{minutes:02d}"

    @staticmethod
    def _write_bash_header(f):
        """
        Write the bash shebang header to the script.

        Args:
            f: File handle for writing the script.
        """
        f.write("#!/bin/bash\n\n")

    @abstractmethod
    def _write_scheduler_options(self, f):
        """
        Write scheduler-specific options to the submission script.

        This method must be implemented by subclasses to provide
        scheduler-specific directives and resource requests.

        Args:
            f: File handle for writing scheduler options.

        Raises:
            NotImplementedError: If not implemented by subclass.
        """
        raise NotImplementedError

    def _write_program_specifics(self, f):
        """
        Write program-specific environment setup to the script.

        Includes conda environment activation, module loading, script
        sourcing, and environment variable configuration specific to
        the computational program being used.

        Args:
            f: File handle for writing program-specific setup.
        """
        if self.executable is None:
            self._write_python_environment(f)
            return
        self._write_program_specific_conda_env(f)
        self._write_load_program_specific_modules(f)
        self._write_source_program_specific_script(f)
        self._write_program_specific_environment_variables(f)

    @staticmethod
    def _write_python_environment(f):
        """
        Make the run script find the Python that submitted the job.

        A job without an executable has no conda environment configured in
        server.yaml, and not every scheduler passes on the submitting shell's
        environment. PBS, for example, does not by default.

        Args:
            f: File handle for writing the environment setup.
        """
        python_dir = quote_path(os.path.dirname(sys.executable))
        f.write("# python environment\n")
        f.write(f"export PATH={python_dir}:$PATH\n\n")

    def _write_program_specific_conda_env(self, f):
        """
        Write conda environment activation commands.

        Different computational programs may require different conda
        environments for proper execution. This method writes the
        necessary activation commands.

        Args:
            f: File handle for writing conda environment setup.
        """
        if self.executable.conda_env is not None:
            logger.debug(
                f"Writing conda environment: {self.executable.conda_env}"
            )
            f.write("# conda environment\n")
            for line in self.executable.conda_env:
                f.write(line)
            f.write("\n")

    def _write_load_program_specific_modules(self, f):
        """
        Write module loading commands for program dependencies.

        Different computational programs may require loading different
        environment modules for proper execution.

        Args:
            f: File handle for writing module loading commands.
        """
        if self.executable.modules is not None:
            logger.debug(f"Writing modules: {self.executable.modules}")
            f.write("# modules\n")
            for line in self.executable.modules:
                f.write(line)
            f.write("\n")

    def _write_source_program_specific_script(self, f):
        """
        Write script sourcing commands for program setup.

        Different computational programs may require sourcing specific
        setup scripts for proper environment configuration.

        Args:
            f: File handle for writing script sourcing commands.
        """
        if self.executable.scripts is not None:
            logger.debug(f"Writing scripts: {self.executable.scripts}")
            f.write("# program specific scripts\n")
            for line in self.executable.scripts:
                f.write(line)
            f.write("\n")

    def _write_extra_scheduler_directives(self, f, *, omit_mail=False):
        """
        Write additional scheduler directives from server settings.

        Args:
            f: File handle for writing scheduler directives.
            omit_mail: If True, skip mail-related lines so array scripts can
                apply their own array-level mail policy.
        """
        directives = self.server.extra_scheduler_directives
        if omit_mail:
            directives = _without_mail_directives(directives)
        if directives is None:
            return
        if isinstance(directives, str):
            f.write(directives)
            if directives and not directives.endswith("\n"):
                f.write("\n")
            return
        for line in directives:
            f.write(line)
            if line and not line.endswith("\n"):
                f.write("\n")

    def _write_extra_commands(self, f):
        """
        Write additional server-specific commands.

        Extra commands that may be required for the job execution.
        These commands are needed for all jobs across all programs
        and are specific to the server configuration.

        Args:
            f: File handle for writing extra commands.
        """
        if self.server.extra_commands is not None:
            for line in self.server.extra_commands:
                f.write(line)
            f.write("\n")

    def _write_program_specific_environment_variables(self, f):
        """
        Write program-specific environment variables.

        Different computational programs may require different environment
        variables for proper execution. May need to configure different
        scratch folders for different programs (e.g., Gaussian vs ORCA).

        Args:
            f: File handle for writing environment variable exports.
        """
        if self.executable.envars is not None:
            f.write("# Writing program specific environment variables\n")
            for key, value in self.executable.env.items():
                f.write(f"export {key}={value}\n")
            f.write("\n")

    @abstractmethod
    def _write_change_to_job_directory(self, f):
        """
        Write scheduler-specific directory change command.

        Each scheduler system has different environment variables
        for the job submission directory. This method must be
        implemented by subclasses.

        Args:
            f: File handle for writing directory change command.

        Raises:
            NotImplementedError: If not implemented by subclass.
        """
        raise NotImplementedError

    def _write_job_command(self, f):
        """
        Write the final job execution commands.

        Makes the run script executable and executes it in the background,
        then waits for it. Waiting for that process gives the script its exit
        status, so that the scheduler sees a failed job; a bare ``wait`` always
        succeeds.

        Args:
            f: File handle for writing job execution commands.
        """
        f.write(f"chmod +x ./{self.run_script}\n")
        f.write(f"./{self.run_script} &\n")
        f.write('wait "$!"\n')

    @classmethod
    def from_scheduler_type(cls, scheduler_type, **kwargs):
        """
        Create a submitter instance for the specified scheduler type.

        Factory method that finds and instantiates the appropriate
        submitter subclass based on the scheduler type name.

        Args:
            scheduler_type (str): Name of the scheduler system
                (e.g., "PBS", "SLURM", "LSF", "FUGAKU").
            **kwargs: Additional arguments passed to the submitter constructor.

        Returns:
            Submitter: Instance of the appropriate submitter subclass
            (one of PBSSubmitter, SLURMSubmitter, LSFSubmitter, or
            FUGAKUSubmitter) configured with the provided kwargs
            (e.g., job and server).

        Raises:
            ValueError: If no submitter is found
            for the specified scheduler type.
        """
        submitters = cls.subclasses()
        for submitter in submitters:
            if submitter.NAME == scheduler_type:
                return submitter(**kwargs)
        raise ValueError(
            f"Could not find any submitters for scheduler type: {scheduler_type}."
        )


class PBSSubmitter(Submitter):
    """
    PBS (Portable Batch System) job submitter.

    Handles job submission to PBS/Torque cluster management systems.
    Creates PBS-specific submission scripts with appropriate resource
    requests and scheduler directives.

    Attributes:
        NAME (str): Identifier for PBS scheduler type ('PBS').
        SUPPORTS_ARRAY_JOBS (bool): True; PBS array jobs use ``#PBS -J``.
        name (str): Inherited; instance identifier (often 'PBS').
        job (Job): Job instance to be submitted.
        server (Server): Server configuration used for submission.
        kwargs (dict): Additional submission
        parameters passed to the base class.
    """

    NAME = "PBS"
    SUPPORTS_NODE_BATCH = True
    SUPPORTS_ARRAY_JOBS = True

    def __init__(self, name="PBS", job=None, server=None, **kwargs):
        """
        Initialize PBS submitter.

        Args:
            name (str): Name identifier for this submitter. Defaults to "PBS".
            job: Job instance to be submitted.
            server: Server configuration for PBS submission.
            **kwargs: Additional submission parameters.
        """
        super().__init__(name=name, job=job, server=server, **kwargs)

    @property
    def array_stdout_file(self):
        """Shared PBS stdout log for all array tasks."""
        return f"{self.array_log_stem}.pbsout"

    @property
    def array_stderr_file(self):
        """Shared PBS stderr log for all array tasks."""
        return f"{self.array_log_stem}.pbserr"

    def _write_scheduler_options(self, f):
        """
        Write PBS-specific scheduler directives.

        Writes PBS directives for output files, resource requests,
        queue selection, walltime, and user notification settings.

        Args:
            f: File handle for writing PBS directives.
        """
        f.write(f"#PBS -N {self.job.execution_name}\n")
        f.write(f"#PBS -o {self.job.label}.pbsout\n")
        f.write(f"#PBS -e {self.job.label}.pbserr\n")
        if self.server.num_gpus > 0:
            f.write(f"#PBS -l gpus={self.server.num_gpus}\n")
        f.write(
            f"#PBS -l select=1:ncpus={self.server.num_cores}:"
            f"mpiprocs={self.server.num_cores}:mem={self.server.mem_gb}G\n"
        )
        # using only one node here
        if self.server.queue_name:
            f.write(f"#PBS -q {self.server.queue_name}\n")
        if self.server.num_hours:
            f.write(
                f"#PBS -l walltime="
                f"{self._format_walltime(self.server.num_hours)}\n"
            )
        if user_settings is not None:
            if user_settings.data.get("PROJECT"):
                f.write(f"#PBS -P {user_settings.data['PROJECT']}\n")
            if user_settings.data.get("EMAIL"):
                f.write(f"#PBS -M {user_settings.data['EMAIL']}\n")
                f.write("#PBS -m abe\n")
        self._write_extra_scheduler_directives(f)
        f.write("\n")
        f.write("\n")

    def _write_change_to_job_directory(self, f):
        """
        Write PBS-specific directory change command.

        Uses PBS_O_WORKDIR environment variable to change to the
        job submission directory.

        Args:
            f: File handle for writing directory change command.
        """
        f.write('cd "$PBS_O_WORKDIR"\n\n')

    def _node_batch_placement(self):
        """Start tasks on hosts from ``PBS_NODEFILE``.

        ``pbs_tmrsh`` (PBS Pro) and ``pbsdsh -h`` (Torque) start a task on
        a host inside the job; ``ssh`` is the fallback.
        """
        return self._host_placement(
            "PBS_NODEFILE",
            [
                ["pbs_tmrsh", "{host}"],
                ["pbsdsh", "-h", "{host}", "--"],
                ["ssh", "{host}"],
            ],
        )

    @property
    def node_batch_stdout_file(self):
        return f"{self.node_batch_stem}.pbsout"

    @property
    def node_batch_stderr_file(self):
        return f"{self.node_batch_stem}.pbserr"

    def _write_node_batch_scheduler_options(self, f, num_nodes):
        """Write PBS directives for one allocation of whole nodes."""
        f.write(f"#PBS -N {self.node_batch_stem}\n")
        f.write(f"#PBS -o {self.node_batch_stdout_file}\n")
        f.write(f"#PBS -e {self.node_batch_stderr_file}\n")
        if self.server.num_gpus:
            f.write(f"#PBS -l gpus={self.server.num_gpus}\n")
        f.write(
            f"#PBS -l select={num_nodes}:ncpus={self.server.num_cores}:"
            f"mpiprocs={self.server.num_cores}:mem={self.server.mem_gb}G\n"
        )
        if self.server.queue_name:
            f.write(f"#PBS -q {self.server.queue_name}\n")
        if self.server.num_hours:
            f.write(
                f"#PBS -l walltime="
                f"{self._format_walltime(self.server.num_hours)}\n"
            )
        if user_settings is not None:
            if user_settings.data.get("PROJECT"):
                f.write(f"#PBS -P {user_settings.data['PROJECT']}\n")
            if user_settings.data.get("EMAIL"):
                f.write(f"#PBS -M {user_settings.data['EMAIL']}\n")
                f.write("#PBS -m abe\n")
        self._write_extra_scheduler_directives(f)
        f.write("\n\n")

    def _write_array_scheduler_options(self, f, array_concurrency):
        """Write PBS array directives for one task per child job.

        Each array task uses one node with the server's full cores/memory.
        ``array_concurrency`` is the optional throttle ``%M`` on
        ``#PBS -J 1-N%M`` (maximum concurrent tasks).
        """
        num_jobs = len(self.jobs) if self.jobs is not None else 1

        f.write(f"#PBS -N {self.array_log_stem}\n")
        # One shared stdout/stderr for all array tasks; task blocks are
        # serialized with flock headers in ``_write_array_job_command``.
        f.write(f"#PBS -o {self.array_stdout_file}\n")
        f.write(f"#PBS -e {self.array_stderr_file}\n")
        if array_concurrency is not None:
            f.write(f"#PBS -J 1-{num_jobs}%{array_concurrency}\n")
        else:
            f.write(f"#PBS -J 1-{num_jobs}\n")
        if self.server.num_gpus > 0:
            f.write(f"#PBS -l gpus={self.server.num_gpus}\n")
        f.write(
            f"#PBS -l select=1:ncpus={self.server.num_cores}:"
            f"mpiprocs={self.server.num_cores}:mem={self.server.mem_gb}G\n"
        )
        if self.server.queue_name:
            f.write(f"#PBS -q {self.server.queue_name}\n")
        if self.server.num_hours:
            f.write(
                f"#PBS -l walltime="
                f"{self._format_walltime(self.server.num_hours)}\n"
            )
        if user_settings is not None:
            if user_settings.data.get("PROJECT"):
                f.write(f"#PBS -P {user_settings.data['PROJECT']}\n")
        # PBS mails per subjob; suppress that noise for arrays.
        f.write("#PBS -m n\n")
        self._write_extra_scheduler_directives(f, omit_mail=True)
        f.write("\n")
        f.write("\n")


class SLURMSubmitter(Submitter):
    """
    SLURM (Simple Linux Utility for Resource Management) job submitter.

    Handles job submission to SLURM cluster management systems.
    Creates SLURM-specific submission scripts with appropriate resource
    requests and scheduler directives.

    Attributes:
        NAME (str): Identifier for SLURM scheduler type ('SLURM').
        name (str): Inherited; instance identifier (often 'SLURM').
        job (Job): Job instance to be submitted.
        server (Server): Server configuration used for submission.
        kwargs (dict): Additional submission
        parameters passed to the base class.
    """

    NAME = "SLURM"
    SUPPORTS_ARRAY_JOBS = True
    SUPPORTS_NODE_BATCH = True

    def __init__(self, name="SLURM", job=None, server=None, **kwargs):
        """
        Initialize SLURM submitter.

        Args:
            name (str): Name identifier for
            this submitter. Defaults to "SLURM".
            job: Job instance to be submitted.
            server: Server configuration for SLURM submission.
            **kwargs: Additional submission parameters.
        """
        super().__init__(name=name, job=job, server=server, **kwargs)

    @property
    def array_stdout_file(self):
        """Shared SLURM stdout log for all array tasks."""
        return f"{self.array_log_stem}.slurmout"

    @property
    def array_stderr_file(self):
        """Shared SLURM stderr log for all array tasks."""
        return f"{self.array_log_stem}.slurmerr"

    def _write_scheduler_options(self, f):
        """
        Write SLURM-specific scheduler directives.

        Writes SLURM directives for job name, output files, resource
        requests, partition selection, time limits, and user notifications.

        Args:
            f: File handle for writing SLURM directives.
        """
        f.write(f"#SBATCH --job-name={self.job.execution_name}\n")
        f.write(f"#SBATCH --output={self.job.label}.slurmout\n")
        f.write(f"#SBATCH --error={self.job.label}.slurmerr\n")
        if self.server.num_gpus:
            f.write(f"#SBATCH --gres=gpu:{self.server.num_gpus}\n")
        f.write(
            f"#SBATCH --nodes=1 --ntasks-per-node={self.server.num_cores} --mem={self.server.mem_gb}G\n"
        )
        if self.server.queue_name:
            f.write(f"#SBATCH --partition={self.server.queue_name}\n")
        if self.server.num_hours:
            f.write(
                f"#SBATCH --time="
                f"{self._format_walltime(self.server.num_hours)}\n"
            )
        if user_settings is not None:
            if user_settings.data.get("PROJECT"):
                f.write(f"#SBATCH --account={user_settings.data['PROJECT']}\n")
            if user_settings.data.get("EMAIL"):
                f.write(f"#SBATCH --mail-user={user_settings.data['EMAIL']}\n")
                f.write("#SBATCH --mail-type=END,FAIL\n")
        self._write_extra_scheduler_directives(f)
        f.write("\n")
        f.write("\n")

    def _write_array_scheduler_options(self, f, array_concurrency):
        """
        Write SLURM array directives for one task per child job.

        Each array task uses one node with the server's full cores/memory.
        ``array_concurrency`` is the optional concurrency throttle ``%M`` on
        ``--array=1-N%M`` (maximum concurrent tasks), not nodes per task.
        """
        num_jobs = len(self.jobs) if self.jobs is not None else 1

        f.write(f"#SBATCH --job-name={self.array_log_stem}\n")
        # One shared stdout/stderr for all array tasks; task blocks are
        # serialized with flock headers in ``_write_array_job_command``.
        f.write(f"#SBATCH --output={self.array_stdout_file}\n")
        f.write(f"#SBATCH --error={self.array_stderr_file}\n")
        f.write("#SBATCH --open-mode=append\n")

        if array_concurrency is not None:
            f.write(f"#SBATCH --array=1-{num_jobs}%{array_concurrency}\n")
        else:
            f.write(f"#SBATCH --array=1-{num_jobs}\n")

        if self.server.num_gpus:
            f.write(f"#SBATCH --gres=gpu:{self.server.num_gpus}\n")
        f.write(
            f"#SBATCH --nodes=1 --ntasks-per-node={self.server.num_cores} "
            f"--mem={self.server.mem_gb}G\n"
        )
        if self.server.queue_name:
            f.write(f"#SBATCH --partition={self.server.queue_name}\n")
        if self.server.num_hours:
            f.write(
                f"#SBATCH --time="
                f"{self._format_walltime(self.server.num_hours)}\n"
            )
        if user_settings is not None:
            if user_settings.data.get("PROJECT"):
                f.write(f"#SBATCH --account={user_settings.data['PROJECT']}\n")
            if user_settings.data.get("EMAIL"):
                # Without ARRAY_TASKS, END/FAIL notify once for the whole array.
                f.write(f"#SBATCH --mail-user={user_settings.data['EMAIL']}\n")
                f.write("#SBATCH --mail-type=END,FAIL\n")
        self._write_extra_scheduler_directives(f, omit_mail=True)
        f.write("\n")
        f.write("\n")

    @property
    def node_batch_stdout_file(self):
        return f"{self.node_batch_stem}.slurmout"

    @property
    def node_batch_stderr_file(self):
        return f"{self.node_batch_stem}.slurmerr"

    def _node_batch_placement(self):
        """Slurm places each task on a node with free cores (``--exact``)."""
        return {"kind": "slurm"}

    def _write_node_batch_scheduler_options(self, f, num_nodes):
        """Write SLURM directives for one allocation of whole nodes.

        Tasks run as ``srun --exact`` steps inside it (see
        ``chemsmart.jobs.batch.run_node_batch``).
        """
        f.write(f"#SBATCH --job-name={self.node_batch_stem}\n")
        f.write(f"#SBATCH --output={self.node_batch_stdout_file}\n")
        f.write(f"#SBATCH --error={self.node_batch_stderr_file}\n")
        if self.server.num_gpus:
            f.write(f"#SBATCH --gres=gpu:{self.server.num_gpus}\n")
        f.write(
            f"#SBATCH --nodes={num_nodes} "
            f"--ntasks-per-node={self.server.num_cores} "
            f"--mem={self.server.mem_gb}G\n"
        )
        if self.server.queue_name:
            f.write(f"#SBATCH --partition={self.server.queue_name}\n")
        if self.server.num_hours:
            f.write(
                f"#SBATCH --time="
                f"{self._format_walltime(self.server.num_hours)}\n"
            )
        if user_settings is not None:
            if user_settings.data.get("PROJECT"):
                f.write(f"#SBATCH --account={user_settings.data['PROJECT']}\n")
            if user_settings.data.get("EMAIL"):
                f.write(f"#SBATCH --mail-user={user_settings.data['EMAIL']}\n")
                f.write("#SBATCH --mail-type=END,FAIL\n")
        self._write_extra_scheduler_directives(f)
        f.write("\n\n")

    def _write_change_to_job_directory(self, f):
        """
        Write SLURM-specific directory change command.

        Uses SLURM_SUBMIT_DIR environment variable to change to the
        job submission directory.

        Args:
            f: File handle for writing directory change command.
        """
        f.write('cd "$SLURM_SUBMIT_DIR"\n\n')


class LSFSubmitter(Submitter):
    """
    LSF (Load Sharing Facility) job submitter.

    Handles job submission to IBM LSF cluster management systems.
    Creates LSF-specific submission scripts with appropriate resource
    requests and scheduler directives.

    Attributes:
        NAME (str): Identifier for LSF scheduler type ('LSF').
        name (str): Inherited; instance identifier (often 'LSF').
        job (Job): Job instance to be submitted.
        server (Server): Server configuration used for submission.
        kwargs (dict): Additional submission
        parameters passed to the base class.
    """

    NAME = "LSF"
    SUPPORTS_ARRAY_JOBS = True
    SUPPORTS_NODE_BATCH = True

    def __init__(self, name="LSF", job=None, server=None, **kwargs):
        """
        Initialize LSF submitter.

        Args:
            name (str): Name identifier for this submitter. Defaults to "LSF".
            job: Job instance to be submitted.
            server: Server configuration for LSF submission.
            **kwargs: Additional submission parameters.
        """
        super().__init__(name=name, job=job, server=server, **kwargs)

    @property
    def array_stdout_file(self):
        """Shared LSF stdout log for all array tasks."""
        return f"{self.array_log_stem}.bsubout"

    @property
    def array_stderr_file(self):
        """Shared LSF stderr log for all array tasks."""
        return f"{self.array_log_stem}.bsuberr"

    def _write_scheduler_options(self, f):
        """
        Write LSF-specific scheduler directives.

        Writes LSF directives for job name, output files, project assignment,
        node requests, GPU allocation, and walltime limits.

        Args:
            f: File handle for writing LSF directives.
        """
        f.write(f"#BSUB -J {self.job.execution_name}\n")
        f.write(f"#BSUB -o {self.job.label}.bsubout\n")
        f.write(f"#BSUB -e {self.job.label}.bsuberr\n")
        project_number = None
        if user_settings is not None:
            project_number = user_settings.data.get("PROJECT")
        if project_number is not None:
            f.write(f"#BSUB -P {project_number}\n")
        f.write(f"#BSUB -nnodes {self.server.num_nodes}\n")
        if self.server.num_gpus:
            f.write(f"#BSUB -gpu num={self.server.num_gpus}\n")
        if self.server.num_hours:
            # LSF -W is [hour:]minute; bare integers are minutes.
            walltime = self._format_walltime(
                self.server.num_hours, include_seconds=False
            )
            f.write(f"#BSUB -W {walltime}\n")
        f.write("#BSUB -alloc_flags gpumps\n")
        f.write("\n")
        f.write("\n")

    def _write_change_to_job_directory(self, f):
        """
        Write LSF-specific directory change command.

        Uses LS_SUBCWD environment variable to change to the
        job submission directory.

        Args:
            f: File handle for writing directory change command.
        """
        f.write('cd "$LS_SUBCWD"\n\n')

    def _node_batch_placement(self):
        """Start tasks on hosts from ``LSB_DJOB_HOSTFILE`` with ``blaunch``."""
        return self._host_placement(
            "LSB_DJOB_HOSTFILE", [["blaunch", "{host}"], ["ssh", "{host}"]]
        )

    @property
    def node_batch_stdout_file(self):
        return f"{self.node_batch_stem}.bsubout"

    @property
    def node_batch_stderr_file(self):
        return f"{self.node_batch_stem}.bsuberr"

    def _write_node_batch_scheduler_options(self, f, num_nodes):
        """Write LSF directives for one allocation of whole nodes."""
        f.write(f"#BSUB -J {self.node_batch_stem}\n")
        f.write(f"#BSUB -o {self.node_batch_stdout_file}\n")
        f.write(f"#BSUB -e {self.node_batch_stderr_file}\n")
        if user_settings is not None and user_settings.data.get("PROJECT"):
            f.write(f"#BSUB -P {user_settings.data['PROJECT']}\n")
        f.write(f"#BSUB -nnodes {num_nodes}\n")
        if self.server.num_gpus:
            f.write(f"#BSUB -gpu num={self.server.num_gpus}\n")
        if self.server.num_hours:
            # LSF -W is [hour:]minute; bare integers are minutes.
            walltime = self._format_walltime(
                self.server.num_hours, include_seconds=False
            )
            f.write(f"#BSUB -W {walltime}\n")
        self._write_extra_scheduler_directives(f)
        f.write("\n\n")

    def _write_array_scheduler_options(self, f, array_concurrency):
        """Write LSF array directives for one task per child job.

        Each array task uses the server's node/GPU allocation.
        ``array_concurrency`` is the optional throttle ``%M`` in
        ``#BSUB -J "name[1-N%M]"`` (maximum concurrent tasks).
        """
        num_jobs = len(self.jobs) if self.jobs is not None else 1
        stem = self.array_log_stem

        # IBM LSF requires quotes around arrayName[indexList] (%slot limit optional).
        if array_concurrency is not None:
            f.write(f'#BSUB -J "{stem}[1-{num_jobs}%{array_concurrency}]"\n')
        else:
            f.write(f'#BSUB -J "{stem}[1-{num_jobs}]"\n')
        # One shared stdout/stderr for all array tasks; task blocks are
        # serialized with flock headers in ``_write_array_job_command``.
        f.write(f"#BSUB -o {self.array_stdout_file}\n")
        f.write(f"#BSUB -e {self.array_stderr_file}\n")
        project_number = None
        if user_settings is not None:
            project_number = user_settings.data.get("PROJECT")
        if project_number is not None:
            f.write(f"#BSUB -P {project_number}\n")
        f.write(f"#BSUB -nnodes {self.server.num_nodes}\n")
        if self.server.num_gpus:
            f.write(f"#BSUB -gpu num={self.server.num_gpus}\n")
        if self.server.num_hours:
            # LSF -W is [hour:]minute; bare integers are minutes.
            walltime = self._format_walltime(
                self.server.num_hours, include_seconds=False
            )
            f.write(f"#BSUB -W {walltime}\n")
        f.write("#BSUB -alloc_flags gpumps\n")
        f.write("\n")
        f.write("\n")


class FUGAKUSubmitter(Submitter):
    """
    FUGAKU supercomputer job submitter.

    Handles job submission to the FUGAKU supercomputer system using
    the Fujitsu Job Operation and Management (PJM) scheduler.
    Creates PJM-specific submission scripts with appropriate resource
    requests and scheduler directives.

    Attributes:
        NAME (str): Identifier for FUGAKU scheduler type ('FUGAKU').
        name (str): Inherited; instance identifier (often 'FUGAKU').
        job (Job): Job instance to be submitted.
        server (Server): Server configuration used for submission.
        kwargs (dict): Additional submission
        parameters passed to the base class.
    """

    NAME = "FUGAKU"

    def __init__(self, name="FUGAKU", job=None, server=None, **kwargs):
        """
        Initialize FUGAKU submitter.

        Args:
            name (str): Name identifier for this
            submitter. Defaults to "FUGAKU".
            job: Job instance to be submitted.
            server: Server configuration for FUGAKU submission.
            **kwargs: Additional submission parameters.
        """
        super().__init__(name=name, job=job, server=server, **kwargs)

    def _write_scheduler_options(self, f):
        """
        Write FUGAKU PJM-specific scheduler directives.

        Writes PJM directives for resource group, node allocation,
        elapsed time, MPI processes, project assignment, and output files.
        Includes FUGAKU-specific optimizations like LLIO cache settings.

        Args:
            f: File handle for writing PJM directives.
        """
        if user_settings is not None:
            f.write(f'#PJM -L rscgrp={user_settings.data["RSCGRP"]}\n')
        f.write("#PJM -L node=1\n")  # using one node here
        f.write(f"#PJM -L elapse={self.server.num_hours}\n")
        f.write(f"#PJM --mpi proc={self.server.num_cores}\n")
        f.write(f"#PJM -g {self.project}\n")
        f.write("#PJM -o pjm.%j.out\n")
        f.write("#PJM -e pjm.%j.err\n")
        f.write("#PJM -x PJM_LLIO_GFSCACHE=/vol0005:/vol0004\n")
        f.write("#PJM -S\n")
        f.write("\n")
        f.write("\n")

    def _write_change_to_job_directory(self, f):
        """
        Write FUGAKU PJM-specific directory change command.

        Uses PJM_O_WORKDIR environment variable to change to the
        job submission directory.

        Args:
            f: File handle for writing directory change command.
        """
        f.write('cd "$PJM_O_WORKDIR"\n\n')
