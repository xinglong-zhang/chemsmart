"""Node-limited batches: ``chemsmart sub -N`` packs jobs onto whole nodes."""

import json
import os
import threading
import time
from subprocess import CompletedProcess
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest
from click.testing import CliRunner

from chemsmart.cli.sub import sub
from chemsmart.jobs.batch import (
    BatchJob,
    node_batch_step_command,
    node_batch_tasks_per_node,
    run_node_batch,
)
from chemsmart.jobs.job import Job
from chemsmart.settings.server import (
    NodeBatchPolicy,
    SchedulerArrayPolicy,
    Server,
)
from chemsmart.settings.submitters import (
    ArrayRunScript,
    PBSSubmitter,
    SLURMSubmitter,
)
from tests.helpers import invoke_sub_process_pipeline_directly

NODE = {"cores": 128, "mem_gb": 256, "gpus": 0}


def _slurm_node_server(**overrides):
    """A SLURM server whose node has 128 cores and 256 GB."""
    settings = {
        "SCHEDULER": "SLURM",
        "NUM_CORES": 128,
        "MEM_GB": 256,
        "NUM_GPUS": 0,
        "SUBMIT_COMMAND": "sbatch",
    }
    settings.update(overrides)
    return Server("node-slurm", **settings)


@pytest.fixture
def node_batch_scripts(monkeypatch, tmp_path):
    """Write batch scripts into tmp_path without server program sections."""
    for name in ("_write_program_specifics", "_write_extra_commands"):
        monkeypatch.setattr(SLURMSubmitter, name, lambda self, f: None)
    monkeypatch.setattr(Server, "check_running_jobs", lambda self, job: None)
    monkeypatch.chdir(tmp_path)
    return tmp_path


class TestTasksPerNode:
    def test_cores_set_the_count(self):
        # 128 cores / 2 cores per job = 64 jobs on each node.
        task = {"cores": 2, "mem_gb": 4, "gpus": 0}
        assert node_batch_tasks_per_node(NODE, task) == 64

    def test_scarcest_resource_sets_the_count(self):
        task = {"cores": 2, "mem_gb": 64, "gpus": 0}
        assert node_batch_tasks_per_node(NODE, task) == 4
        gpu_node = {**NODE, "gpus": 4}
        task = {"cores": 2, "mem_gb": 4, "gpus": 1}
        assert node_batch_tasks_per_node(gpu_node, task) == 4

    @pytest.mark.parametrize(
        "task, message",
        [
            ({"cores": 256, "mem_gb": 4, "gpus": 0}, "cores=256"),
            ({"cores": 2, "mem_gb": 512, "gpus": 0}, "mem_gb=512"),
            ({"cores": 2, "mem_gb": 4, "gpus": 1}, "gpus=1"),
            ({"cores": 0, "mem_gb": 4, "gpus": 0}, "at least 1"),
        ],
    )
    def test_task_larger_than_a_node_is_rejected(self, task, message):
        with pytest.raises(ValueError, match=message):
            node_batch_tasks_per_node(NODE, task)

    def test_step_command_requests_only_the_task_resources(self):
        command = node_batch_step_command({"cores": 2, "mem_gb": 4, "gpus": 1})
        assert command == [
            "srun",
            "--exact",
            "--nodes=1",
            "--ntasks=1",
            "--cpus-per-task=2",
            "--mem=4G",
            "--gres=gpu:1",
        ]


class TestRunNodeBatch:
    @staticmethod
    def _write_manifest(tmp_path, num_tasks, num_nodes=2, task_cores=2):
        manifest = tmp_path / "mols_nodes.json"
        manifest.write_text(
            json.dumps(
                {
                    "num_nodes": num_nodes,
                    # 6 cores per node / 2 per task = 3 tasks per node.
                    "node": {"cores": 6, "mem_gb": 12, "gpus": 0},
                    "task": {"cores": task_cores, "mem_gb": 2, "gpus": 0},
                    "run_script": "chemsmart_run_mols_nodes.py",
                    "labels": [f"mol_idx{i}_opt" for i in range(num_tasks)],
                }
            )
        )
        return str(manifest)

    @staticmethod
    def _fake_srun(durations, failing=()):
        """Fake ``subprocess.run`` timing each task by its task id."""
        lock = threading.Lock()
        record = {"running": 0, "peak": 0, "start": {}, "end": {}, "cmd": []}

        def run(command, env, **kwargs):
            task_id = int(env["CHEMSMART_TASK_ID"])
            with lock:
                record["running"] += 1
                record["peak"] = max(record["peak"], record["running"])
                record["start"][task_id] = time.monotonic()
                record["cmd"].append(command)
            time.sleep(durations.get(task_id, 0.01))
            with lock:
                record["running"] -= 1
                record["end"][task_id] = time.monotonic()
            code = 1 if task_id in failing else 0
            return CompletedProcess(command, code, f"out {task_id}", "")

        return run, record

    def test_runs_nodes_times_tasks_per_node_at_once(self, tmp_path):
        manifest = self._write_manifest(tmp_path, num_tasks=20)
        fake, record = self._fake_srun({i: 0.05 for i in range(1, 21)})

        with patch("chemsmart.jobs.batch.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 0

        # 2 nodes x 3 tasks per node.
        assert record["peak"] == 6
        assert sorted(record["start"]) == list(range(1, 21))
        assert record["cmd"][0][:6] == [
            "srun",
            "--exact",
            "--nodes=1",
            "--ntasks=1",
            "--cpus-per-task=2",
            "--mem=2G",
        ]
        assert record["cmd"][0][-1] == "chemsmart_run_mols_nodes.py"

    def test_next_task_takes_a_freed_slot_at_once(self, tmp_path):
        # One node with 3 slots: task 1 is quick, tasks 2-3 are slow, so
        # task 4 must start on task 1's slot before the slow ones end.
        manifest = self._write_manifest(tmp_path, num_tasks=4, num_nodes=1)
        fake, record = self._fake_srun({1: 0.01, 2: 0.5, 3: 0.5, 4: 0.01})

        with patch("chemsmart.jobs.batch.subprocess.run", side_effect=fake):
            run_node_batch(manifest)

        assert record["start"][4] < min(record["end"][2], record["end"][3])

    def test_failed_tasks_are_reported(self, tmp_path, capsys):
        manifest = self._write_manifest(tmp_path, num_tasks=3)
        fake, _ = self._fake_srun({}, failing={2})

        with patch("chemsmart.jobs.batch.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 1

        out = capsys.readouterr().out
        assert "===== BEGIN task 2 (mol_idx1_opt) =====\nout 2\n" in out
        assert "===== END task 2 (mol_idx1_opt) (exit=1) =====" in out
        assert "2 succeeded, 1 failed" in out
        assert "Failed tasks: mol_idx1_opt" in out


class TestNodeBatchRunScript:
    def test_node_task_id_selects_the_task_and_is_removed(
        self, tmp_path, monkeypatch
    ):
        path = tmp_path / "run.py"
        ArrayRunScript({1: ["a"], 2: ["b"]}, str(path)).write()
        namespace = {"__name__": "node_batch_run_script"}
        exec(path.read_text(), namespace)
        namespace["run"] = Mock()
        monkeypatch.setenv("CHEMSMART_TASK_ID", "2")

        namespace["run_job"]()

        namespace["run"].assert_called_once_with(["b"])
        assert "CHEMSMART_TASK_ID" not in os.environ


class TestNodeBatchSubmitter:
    def test_writes_allocation_manifest_and_task_map(self, node_batch_scripts):
        server = _slurm_node_server(NUM_HOURS=12)
        jobs = [SimpleNamespace(label=f"mol_idx{i}_opt") for i in (1, 2)]
        submitter = SLURMSubmitter(job=jobs[0], server=server)

        submitter.write_node_batch_job(
            batch_job=BatchJob(jobs=jobs, label="mol_batch"),
            num_nodes=5,
            task={"cores": 2, "mem_gb": 4, "gpus": 0},
            cli_args=[["gaussian", "-i", "1"], ["gaussian", "-i", "2"]],
        )

        script = node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        text = script.read_text()
        assert "#SBATCH --job-name=mol_batch_nodes\n" in text
        assert "#SBATCH --nodes=5 --ntasks-per-node=128 --mem=256G\n" in text
        assert "#SBATCH --time=12:00:00\n" in text
        assert "run_node_batch('mol_batch_nodes.json')" in text
        manifest = json.loads(
            (node_batch_scripts / "mol_batch_nodes.json").read_text()
        )
        assert manifest == {
            "num_nodes": 5,
            "node": NODE,
            "task": {"cores": 2, "mem_gb": 4, "gpus": 0},
            "run_script": "chemsmart_run_mol_batch_nodes.py",
            "labels": ["mol_idx1_opt", "mol_idx2_opt"],
        }
        run_text = (
            node_batch_scripts / "chemsmart_run_mol_batch_nodes.py"
        ).read_text()
        assert "TASK_CLI = {1: ['gaussian', '-i', '1'], 2:" in run_text

    def test_scheduler_without_node_batches_is_rejected(self):
        server = _slurm_node_server(SCHEDULER="PBS")
        submitter = PBSSubmitter(job=SimpleNamespace(label="a"), server=server)
        with pytest.raises(ValueError, match="use SLURM"):
            submitter.write_node_batch_job(
                batch_job=BatchJob(jobs=[SimpleNamespace(label="a")]),
                num_nodes=1,
                task={"cores": 1, "mem_gb": 1, "gpus": 0},
            )

    def test_task_larger_than_a_node_writes_nothing(self, node_batch_scripts):
        server = _slurm_node_server()
        job = SimpleNamespace(label="a")
        with pytest.raises(ValueError, match="cores=256"):
            SLURMSubmitter(job=job, server=server).write_node_batch_job(
                batch_job=BatchJob(jobs=[job]),
                num_nodes=1,
                task={"cores": 256, "mem_gb": 1, "gpus": 0},
            )
        assert list(node_batch_scripts.iterdir()) == []


class TestServerNodeBatch:
    def test_policy_takes_task_resources_from_the_jobrunner(self):
        runner = SimpleNamespace(num_cores=2, mem_gb=4, num_gpus=None)
        policy = NodeBatchPolicy.from_jobrunner(runner, num_nodes=5)
        assert policy.num_nodes == 5
        assert policy.task == {"cores": 2, "mem_gb": 4, "gpus": 0}

    def test_node_policy_sends_batch_to_node_submission(self):
        server = _slurm_node_server()
        batch = BatchJob(jobs=[SimpleNamespace(label="a")], label="mols")
        policy = NodeBatchPolicy(num_nodes=2, task_cores=2, task_mem_gb=4)
        with (
            patch.object(server, "submit_node_batch") as node,
            patch.object(server, "submit_array_job") as array,
        ):
            server.submit_batch(batch, policy=policy, cli_args=["x"])
        node.assert_called_once_with(
            batch_job=batch, policy=policy, test=False, cli_args=["x"]
        )
        array.assert_not_called()

    def test_array_policy_still_submits_an_array(self):
        server = _slurm_node_server()
        batch = BatchJob(jobs=[SimpleNamespace(label="a")], label="mols")
        with (
            patch.object(server, "submit_node_batch") as node,
            patch.object(server, "submit_array_job") as array,
        ):
            server.submit_batch(batch, policy=SchedulerArrayPolicy())
        array.assert_called_once()
        node.assert_not_called()

    def test_test_mode_writes_without_queueing(self, node_batch_scripts):
        server = _slurm_node_server()
        jobs = [SimpleNamespace(label="a")]
        policy = NodeBatchPolicy(num_nodes=1, task_cores=2, task_mem_gb=4)
        with patch.object(server, "_queue_script") as queue:
            server.submit_node_batch(
                BatchJob(jobs=jobs, label="b"), policy, test=True
            )
            queue.assert_not_called()
            server.submit_node_batch(BatchJob(jobs=jobs, label="b"), policy)
        queue.assert_called_once_with("chemsmart_sub_b_nodes.sh")


class TestSubNodeBatchRouting:
    """``sub -N`` sends every kind of submission to one node batch."""

    NODE_RUNNER = {
        "num_cores": 2,
        "mem_gb": 4,
        "num_gpus": 0,
        "no_run_in_parallel": True,
        "cli_array_concurrency": None,
        "max_submitters": None,
    }

    @classmethod
    def _invoke(cls, job, subcommands=None):
        captured = {}
        invoke_sub_process_pipeline_directly(
            ["gaussian", "qrc"],
            job=job,
            captured=captured,
            subcommand_list=subcommands,
            jobrunner_attrs=cls.NODE_RUNNER,
            ctx_obj={"num_nodes": 5},
        )
        return captured

    def test_batch_job_uses_the_node_policy(self):
        from chemsmart.jobs.gaussian.batch import GaussianBatchJob

        batch = GaussianBatchJob(
            jobs=[SimpleNamespace(label="a"), SimpleNamespace(label="b")],
            label="mols_batch",
        )
        captured = self._invoke(batch)
        assert captured["batch_job"] is batch
        assert captured["policy"] == NodeBatchPolicy(
            num_nodes=5, task_cores=2, task_mem_gb=4, task_gpus=0
        )

    def test_nestable_job_is_expanded_even_without_run_in_parallel(self):
        children = [SimpleNamespace(label=f"ts_qrc_{i}") for i in range(2)]
        parent = Mock(label="ts_qrc", PROGRAM="gaussian")
        parent.get_array_child_jobs.return_value = children

        captured = self._invoke(
            parent,
            subcommands=[
                {"name": "sub", "kwargs": {}},
                {"name": "gaussian", "kwargs": {}},
                {"name": "qrc", "kwargs": {}},
            ],
        )

        assert captured["batch_job"].jobs == children
        assert isinstance(captured["policy"], NodeBatchPolicy)

    def test_single_job_becomes_a_one_task_batch(self):
        job = Mock(spec=Job, label="ts_qrc")
        captured = self._invoke(job)
        assert captured["batch_job"].jobs == [job]
        assert captured["batch_job"].label == "ts_qrc"
        assert captured["batch_cli_args"] == [["gaussian", "qrc"]]
        assert captured["cli_args"] is None

    def test_job_list_becomes_one_batch_with_a_cli_per_job(self):
        jobs = [Mock(spec=Job, label="frag_1"), Mock(spec=Job, label="frag_2")]
        captured = self._invoke(jobs)
        assert captured["batch_job"].jobs == jobs
        assert captured["batch_cli_args"] == [["gaussian", "qrc"]] * 2


class TestSubNodeBatchCli:
    """``-N 5 -n 2`` on 128-core nodes: 64 jobs per node, 320 at once."""

    @staticmethod
    def _submit(tmp_path, project, log, *options):
        server = _slurm_node_server()
        with patch("chemsmart.cli.sub.Server.current", return_value=server):
            result = CliRunner().invoke(
                sub,
                [
                    "--test",
                    "-N",
                    "5",
                    "-n",
                    "2",
                    *options,
                    "gaussian",
                    "-p",
                    project,
                    "-f",
                    log,
                    "-i",
                    "1-3",
                    "opt",
                ],
            )
        assert result.exit_code == 0, (result.output, result.exception)
        manifest = next(tmp_path.glob("*_nodes.json"))
        run_script = next(tmp_path.glob("chemsmart_run_*_nodes.py"))
        return json.loads(manifest.read_text()), run_script.read_text()

    @pytest.fixture
    def log(self, gaussian_outputs_test_directory):
        return os.path.join(
            gaussian_outputs_test_directory, "5PQ_Me_ts1_no_pd_opt.log"
        )

    def test_log_selection_runs_as_one_task_per_structure(
        self,
        node_batch_scripts,
        gaussian_yaml_settings_gas_solv_project_name,
        log,
    ):
        manifest, run_script = self._submit(
            node_batch_scripts,
            gaussian_yaml_settings_gas_solv_project_name,
            log,
        )

        assert manifest["num_nodes"] == 5
        # The server keeps describing one node; -n describes one job, and
        # -m defaults to the job's share of node memory (256 * 2 / 128).
        assert manifest["node"] == NODE
        assert manifest["task"] == {"cores": 2, "mem_gb": 4, "gpus": 0}
        assert (
            node_batch_tasks_per_node(manifest["node"], manifest["task"]) == 64
        )
        assert manifest["labels"] == [
            f"5PQ_Me_ts1_no_pd_opt_idx{i}_opt" for i in (1, 2, 3)
        ]
        # Each task replays the source with its own index, as arrays do.
        task_cli = eval(run_script.split("TASK_CLI = ")[1].split("\n")[0])
        for task_id in (1, 2, 3):
            args = task_cli[task_id]
            assert args[args.index("--index") + 1] == str(task_id)
            assert args[args.index("--filename") + 1] == log
            assert args[args.index("--mem-gb") + 1] == "4"
            assert "--num-nodes" not in args

    def test_explicit_memory_is_kept_and_max_tasks_is_ignored(
        self,
        node_batch_scripts,
        gaussian_yaml_settings_gas_solv_project_name,
        log,
    ):
        with patch("chemsmart.cli.sub.logger") as logger:
            manifest, run_script = self._submit(
                node_batch_scripts,
                gaussian_yaml_settings_gas_solv_project_name,
                log,
                "-m",
                "8",
                "-M",
                "7",
            )

        assert manifest["task"]["mem_gb"] == 8
        warnings = " ".join(
            str(c.args[0]) for c in logger.warning.call_args_list
        )
        assert "ignored with -N/--num-nodes" in warnings
        assert "--max-tasks" not in run_script
