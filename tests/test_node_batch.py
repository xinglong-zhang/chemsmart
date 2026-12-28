"""Node-limited batches: ``chemsmart sub -N`` packs jobs onto whole nodes."""

import json
import os
import shlex
import subprocess
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

from chemsmart.jobs.batch import BatchJob
from chemsmart.jobs.job import Job
from chemsmart.jobs.nodes import NodeBatch, run_node_batch
from chemsmart.settings.server import (
    NodeBatchPolicy,
    SchedulerArrayPolicy,
)
from chemsmart.settings.submitters import (
    ArrayRunScript,
    FUGAKUSubmitter,
    LSFSubmitter,
    PBSSubmitter,
    SLURMSubmitter,
    user_settings,
)
from tests.helpers import (
    NODE_BATCH_DEFAULT_NODE,
    NODE_BATCH_DEFAULT_TASK,
    invoke_sub_node_batch_cli,
    invoke_sub_process_pipeline_directly,
    make_fake_node_batch_launch,
    make_node_batch,
    make_node_server,
    parse_array_task_cli,
    write_node_batch_for_submitter,
    write_node_batch_manifest,
)


class TestTasksPerNode:
    def test_cores_set_the_count(self):
        # 128 cores / 2 cores per job = 64 jobs on each node.
        task = {"cores": 2, "mem_gb": 4, "gpus": 0}
        assert make_node_batch(task=task).tasks_per_node == 64

    def test_scarcest_resource_sets_the_count(self):
        task = {"cores": 2, "mem_gb": 64, "gpus": 0}
        assert make_node_batch(task=task).tasks_per_node == 4
        gpu_node = {**NODE_BATCH_DEFAULT_NODE, "gpus": 4}
        task = {"cores": 2, "mem_gb": 4, "gpus": 1}
        assert make_node_batch(node=gpu_node, task=task).tasks_per_node == 4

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
            make_node_batch(task=task).tasks_per_node

    def test_step_command_requests_only_the_task_resources(self):
        command = make_node_batch(
            task={"cores": 2, "mem_gb": 4, "gpus": 1}
        ).step_command
        assert command == [
            "srun",
            "--exact",
            "--nodes=1",
            "--ntasks=1",
            "--cpus-per-task=2",
            "--mem=4G",
            "--gres=gpu:1",
        ]


class TestManifest:
    def test_manifest_round_trip(self, tmp_path):
        batch = make_node_batch(
            manifest_path=(tmp_path / "mols_nodes.json").resolve(),
            num_nodes=3,
            labels=["a", "b"],
        )
        batch.write_manifest()
        assert NodeBatch.from_manifest(batch.manifest_path) == batch


class TestRunNodeBatch:
    def test_slurm_runs_nodes_times_tasks_per_node_at_once(self, tmp_path):
        manifest = write_node_batch_manifest(tmp_path, num_tasks=20)
        fake, record = make_fake_node_batch_launch(overlap_count=6)

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 0

        # 2 nodes x 3 tasks per node, all placed by srun --exact.
        assert sum(record["peak"].values()) == 6
        assert sorted(record["start"]) == list(range(1, 21))
        assert record["prefix"][1] == [
            "srun",
            "--exact",
            "--nodes=1",
            "--ntasks=1",
            "--cpus-per-task=2",
            "--mem=2G",
        ]
        # Task outputs are gathered and cleared.
        assert not (tmp_path / "mols_nodes.tasks").exists()

    def test_next_task_takes_a_freed_slot_at_once(self, tmp_path):
        # One node with 3 slots: task 1 finishes right away while tasks 2 and
        # 3 stay blocked until task 4 starts, proving task 4 took task 1's
        # freed slot before tasks 2-3 ended.
        manifest = write_node_batch_manifest(
            tmp_path, num_tasks=4, num_nodes=1
        )
        fake, record = make_fake_node_batch_launch(
            blocked_tasks=(2, 3), release_on_task=4
        )

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 0

        assert record["start"][4] < min(record["end"][2], record["end"][3])

    def test_failed_tasks_are_reported(self, tmp_path, capsys):
        manifest = write_node_batch_manifest(tmp_path, num_tasks=3)
        fake, _ = make_fake_node_batch_launch(failing={2})

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 1

        out = capsys.readouterr().out
        assert "===== BEGIN task 2 (mol_idx1_opt) =====\nout 2\n" in out
        assert "===== END task 2 (mol_idx1_opt) (exit=1) =====" in out
        assert "2 succeeded, 1 failed" in out
        assert "Failed tasks: mol_idx1_opt" in out

    def test_output_without_final_newline_keeps_blocks_apart(
        self, tmp_path, capsys
    ):
        manifest = write_node_batch_manifest(tmp_path, num_tasks=1)
        fake, _ = make_fake_node_batch_launch(newline=False)

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            run_node_batch(manifest)

        out = capsys.readouterr().out
        assert "out 1\n===== END task 1 (mol_idx0_opt) (exit=0) =====" in out

    def test_task_without_status_counts_as_failed(self, tmp_path, capsys):
        # The launcher succeeded but the task script never ran the job.
        manifest = write_node_batch_manifest(tmp_path, num_tasks=1)
        fake, _ = make_fake_node_batch_launch(write_status=False)

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 1
        assert "(exit=1)" in capsys.readouterr().out

    def test_rerun_clears_stale_task_status_before_launching(
        self, tmp_path, capsys
    ):
        # A previously killed allocation may leave task1.status=0 behind; a
        # rerun whose launcher fails to write a new status must not read 0,
        # while unrelated files already in .tasks/ are preserved.
        manifest = write_node_batch_manifest(tmp_path, num_tasks=1)
        stale_dir = tmp_path / "mols_nodes.tasks"
        stale_dir.mkdir()
        (stale_dir / "task1.status").write_text("0\n")
        (stale_dir / "earlier_run.txt").write_text("keep\n")
        fake, _ = make_fake_node_batch_launch(write_status=False)

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 1
        assert "(exit=1)" in capsys.readouterr().out
        assert (stale_dir / "earlier_run.txt").read_text() == "keep\n"

    def test_slurm_sanitizes_inherited_allocation_env_vars(
        self, tmp_path, monkeypatch
    ):
        monkeypatch.setenv("SLURM_JOB_ID", "999")
        monkeypatch.setenv("SLURM_NTASKS_PER_NODE", "128")
        monkeypatch.setenv("SLURM_NTASKS", "256")
        monkeypatch.setenv("SLURM_CPUS_PER_TASK", "1")
        manifest = write_node_batch_manifest(tmp_path, num_tasks=1)
        fake, record = make_fake_node_batch_launch()

        with patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake):
            assert run_node_batch(manifest) == 0

        env = record["env"][1]
        assert env["SLURM_JOB_ID"] == "999"
        assert "SLURM_NTASKS_PER_NODE" not in env
        assert "SLURM_NTASKS" not in env
        assert "SLURM_CPUS_PER_TASK" not in env
        assert record["stdin"][1] is subprocess.DEVNULL

    def test_hosts_placement_fills_each_listed_host(
        self, tmp_path, monkeypatch
    ):
        # PBS_NODEFILE lists each host once per core.
        nodefile = tmp_path / "nodefile"
        nodefile.write_text("n1\nn1\nn2\nn2\n")
        monkeypatch.setenv("PBS_NODEFILE", str(nodefile))
        placement = {
            "kind": "hosts",
            "host_file_env": "PBS_NODEFILE",
            "launchers": [["pbs_tmrsh", "{host}"], ["pbsdsh", "-h", "{host}"]],
        }
        manifest = write_node_batch_manifest(
            tmp_path, num_tasks=12, placement=placement
        )
        fake, record = make_fake_node_batch_launch(overlap_count=6)

        # Only Torque's pbsdsh is installed, so the first launcher is skipped.
        with (
            patch(
                "chemsmart.jobs.nodes.shutil.which",
                side_effect=lambda name: (
                    "/usr/bin/pbsdsh" if name == "pbsdsh" else None
                ),
            ),
            patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake),
        ):
            assert run_node_batch(manifest) == 0

        assert record["peak"] == {
            ("pbsdsh", "-h", "n1"): 3,
            ("pbsdsh", "-h", "n2"): 3,
        }

    def test_shell_launcher_quotes_paths_with_spaces(
        self, tmp_path, monkeypatch
    ):
        work_dir = tmp_path / "dir with spaces"
        work_dir.mkdir()
        nodefile = work_dir / "nodefile"
        nodefile.write_text("n1\n")
        monkeypatch.setenv("PBS_NODEFILE", str(nodefile))
        placement = {
            "kind": "hosts",
            "host_file_env": "PBS_NODEFILE",
            "launchers": [["ssh", "{host}"]],
        }
        manifest = write_node_batch_manifest(
            work_dir, num_tasks=1, placement=placement
        )
        fake, record = make_fake_node_batch_launch()

        with (
            patch(
                "chemsmart.jobs.nodes.shutil.which",
                return_value="/usr/bin/ssh",
            ),
            patch("chemsmart.jobs.nodes.subprocess.run", side_effect=fake),
        ):
            assert run_node_batch(manifest) == 0

        expected_script = str(
            (work_dir / "chemsmart_task_mols_nodes.sh").resolve()
        )
        expected_output = str(
            (work_dir / "mols_nodes.tasks" / "task1").resolve()
        )
        assert record["commands"][1] == [
            "ssh",
            "n1",
            "bash",
            shlex.quote(expected_script),
            "1",
            shlex.quote(expected_output),
        ]
        assert record["stdin"][1] is subprocess.DEVNULL

    def test_hosts_placement_runs_real_task_scripts(
        self, tmp_path, monkeypatch, capsys
    ):
        # A real launcher (env) and task script: each task reports the
        # host it was started on, and task 2 fails.
        nodefile = tmp_path / "nodefile"
        nodefile.write_text("n1\nn2\n")
        monkeypatch.setenv("PBS_NODEFILE", str(nodefile))
        (tmp_path / "chemsmart_task_mols_nodes.sh").write_text(
            'echo "task $1 on $NODE" >"$2.out"\n'
            'if [ "$1" = 2 ]; then echo 3; else echo 0; fi >"$2.status"\n'
        )
        placement = {
            "kind": "hosts",
            "host_file_env": "PBS_NODEFILE",
            "launchers": [["env", "NODE={host}"]],
        }
        manifest = write_node_batch_manifest(
            tmp_path, num_tasks=3, placement=placement
        )

        assert run_node_batch(manifest) == 1

        out = capsys.readouterr().out
        assert "===== BEGIN task 1 (mol_idx0_opt) =====\ntask 1 on n" in out
        assert "===== END task 2 (mol_idx1_opt) (exit=3) =====" in out
        assert "2 succeeded, 1 failed" in out
        assert not (tmp_path / "mols_nodes.tasks").exists()

    def test_hosts_placement_needs_the_allocation_host_file(
        self, tmp_path, monkeypatch
    ):
        monkeypatch.delenv("PBS_NODEFILE", raising=False)
        placement = {
            "kind": "hosts",
            "host_file_env": "PBS_NODEFILE",
            "launchers": [["ssh", "{host}"]],
        }
        manifest = write_node_batch_manifest(tmp_path, 1, placement=placement)
        with pytest.raises(RuntimeError, match="PBS_NODEFILE is not set"):
            run_node_batch(manifest)


class TestNodeLaunchHelpers:
    def test_hosts_are_listed_once_in_order(self, tmp_path):
        host_file = tmp_path / "hosts"
        host_file.write_text("n2\nn2\nn1\n\nn2\nn3 slots=4\n")
        assert NodeBatch.read_hosts(str(host_file)) == ["n2", "n1", "n3"]

    def test_empty_host_file_is_rejected(self, tmp_path):
        host_file = tmp_path / "hosts"
        host_file.write_text("\n")
        with pytest.raises(ValueError, match="No hosts"):
            NodeBatch.read_hosts(str(host_file))

    def test_missing_launchers_point_to_node_launcher(self):
        with (
            patch("chemsmart.jobs.nodes.shutil.which", return_value=None),
            pytest.raises(RuntimeError, match="NODE_LAUNCHER"),
        ):
            NodeBatch.select_launcher(
                [["blaunch", "{host}"], ["ssh", "{host}"]]
            )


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
    def test_slurm_writes_allocation_manifest_and_scripts(
        self, node_batch_scripts
    ):
        write_node_batch_for_submitter(
            SLURMSubmitter, make_node_server(NUM_HOURS=12)
        )

        text = (
            node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        ).read_text()
        assert "#SBATCH --job-name=mol_batch_nodes\n" in text
        assert "#SBATCH --nodes=5 --ntasks-per-node=128 --mem=256G\n" in text
        assert "#SBATCH --time=12:00:00\n" in text
        assert "from chemsmart.jobs.nodes import run_node_batch;" in text
        assert "run_node_batch('mol_batch_nodes.json')" in text
        manifest = json.loads(
            (node_batch_scripts / "mol_batch_nodes.json").read_text()
        )
        assert manifest == {
            "num_nodes": 5,
            "node": NODE_BATCH_DEFAULT_NODE,
            "task": NODE_BATCH_DEFAULT_TASK,
            "placement": {"kind": "slurm"},
            "task_script": "chemsmart_task_mol_batch_nodes.sh",
            "labels": ["mol_idx1_opt", "mol_idx2_opt"],
        }
        run_text = (
            node_batch_scripts / "chemsmart_run_mol_batch_nodes.py"
        ).read_text()
        assert "TASK_CLI = {1: ['gaussian', '-i', '1'], 2:" in run_text

    def test_task_script_sets_up_the_job_on_any_node(self, node_batch_scripts):
        write_node_batch_for_submitter(SLURMSubmitter, make_node_server())

        script = node_batch_scripts / "chemsmart_task_mol_batch_nodes.sh"
        assert os.access(script, os.X_OK)
        assert script.read_text() == (
            "#!/bin/bash\n\n"
            'cd "$(dirname "$0")"\n\n'
            'export CHEMSMART_TASK_ID="$1"\n'
            "python chemsmart_run_mol_batch_nodes.py "
            '>"$2.out" 2>"$2.err"\n'
            'echo $? >"$2.status"\n'
        )

    def test_task_script_quotes_run_script_with_spaces(
        self, node_batch_scripts
    ):
        jobs = [SimpleNamespace(label="mol 1")]
        SLURMSubmitter(
            job=jobs[0], server=make_node_server()
        ).write_node_batch_job(
            batch_job=BatchJob(jobs=jobs, label="mol batch"),
            num_nodes=1,
            task=NODE_BATCH_DEFAULT_TASK,
            cli_args=[["gaussian", "-i", "1"]],
        )
        script = node_batch_scripts / "chemsmart_task_mol batch_nodes.sh"
        assert (
            "python 'chemsmart_run_mol batch_nodes.py' "
            '>"$2.out" 2>"$2.err"\n'
        ) in script.read_text()

    def test_pbs_places_tasks_on_nodefile_hosts(self, node_batch_scripts):
        write_node_batch_for_submitter(
            PBSSubmitter, make_node_server("PBS", NUM_HOURS=12)
        )

        text = (
            node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        ).read_text()
        assert "#PBS -N mol_batch_nodes\n" in text
        assert "#PBS -o mol_batch_nodes.pbsout\n" in text
        assert "#PBS -l select=5:ncpus=128:mpiprocs=128:mem=256G\n" in text
        assert "#PBS -l walltime=12:00:00\n" in text
        assert 'cd "$PBS_O_WORKDIR"' in text
        manifest = json.loads(
            (node_batch_scripts / "mol_batch_nodes.json").read_text()
        )
        assert manifest["placement"] == {
            "kind": "hosts",
            "host_file_env": "PBS_NODEFILE",
            "launchers": [
                ["pbs_tmrsh", "{host}"],
                ["pbsdsh", "-h", "{host}", "--"],
                ["ssh", "{host}"],
            ],
        }

    def test_lsf_places_tasks_on_djob_hosts(self, node_batch_scripts):
        write_node_batch_for_submitter(
            LSFSubmitter, make_node_server("LSF", NUM_HOURS=12)
        )

        text = (
            node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        ).read_text()
        assert "#BSUB -J mol_batch_nodes\n" in text
        assert "#BSUB -nnodes 5\n" in text
        assert "#BSUB -W 12:00\n" in text
        manifest = json.loads(
            (node_batch_scripts / "mol_batch_nodes.json").read_text()
        )
        assert manifest["placement"] == {
            "kind": "hosts",
            "host_file_env": "LSB_DJOB_HOSTFILE",
            "launchers": [["blaunch", "{host}"], ["ssh", "{host}"]],
        }

    @pytest.mark.parametrize(
        "submitter_cls, scheduler, hours, expected",
        [
            (SLURMSubmitter, "SLURM", 48.0, "#SBATCH --time=48:00:00\n"),
            (SLURMSubmitter, "SLURM", 1.5, "#SBATCH --time=1:30:00\n"),
            (PBSSubmitter, "PBS", 1.5, "#PBS -l walltime=1:30:00\n"),
            (LSFSubmitter, "LSF", 1.5, "#BSUB -W 1:30\n"),
        ],
    )
    def test_float_time_hours_formats_valid_walltime(
        self, node_batch_scripts, submitter_cls, scheduler, hours, expected
    ):
        write_node_batch_for_submitter(
            submitter_cls, make_node_server(scheduler, NUM_HOURS=hours)
        )
        text = (
            node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        ).read_text()
        assert expected in text

    def test_node_launcher_replaces_the_default_launchers(
        self, node_batch_scripts
    ):
        server = make_node_server(
            "PBS", NODE_LAUNCHER="ssh -o BatchMode=yes {host}"
        )
        write_node_batch_for_submitter(PBSSubmitter, server)

        manifest = json.loads(
            (node_batch_scripts / "mol_batch_nodes.json").read_text()
        )
        assert manifest["placement"]["launchers"] == [
            ["ssh", "-o", "BatchMode=yes", "{host}"]
        ]

    def test_node_launcher_needs_a_host_placeholder(self, node_batch_scripts):
        server = make_node_server("PBS", NODE_LAUNCHER="ssh")
        with pytest.raises(ValueError, match="must contain"):
            write_node_batch_for_submitter(PBSSubmitter, server)

    def test_gpu_jobs_need_slurm(self, node_batch_scripts):
        server = make_node_server("PBS", NUM_GPUS=4)
        with pytest.raises(ValueError, match="GPU jobs"):
            write_node_batch_for_submitter(
                PBSSubmitter, server, {**NODE_BATCH_DEFAULT_TASK, "gpus": 1}
            )
        assert list(node_batch_scripts.iterdir()) == []

    @pytest.mark.parametrize(
        "submitter_cls, scheduler, expected",
        [
            (
                SLURMSubmitter,
                "SLURM",
                [
                    "#SBATCH --gres=gpu:4\n",
                    "#SBATCH --partition=short\n",
                    "#SBATCH --account=proj9\n",
                    "#SBATCH --mail-user=user@example.com\n",
                    "#SBATCH --mail-type=END,FAIL\n",
                ],
            ),
            (
                PBSSubmitter,
                "PBS",
                [
                    "#PBS -l gpus=4\n",
                    "#PBS -q short\n",
                    "#PBS -P proj9\n",
                    "#PBS -M user@example.com\n",
                    "#PBS -m abe\n",
                ],
            ),
            (LSFSubmitter, "LSF", ["#BSUB -P proj9\n", "#BSUB -gpu num=4\n"]),
        ],
    )
    def test_header_carries_gpus_queue_and_user_settings(
        self, node_batch_scripts, submitter_cls, scheduler, expected
    ):
        server = make_node_server(scheduler, NUM_GPUS=4, QUEUE_NAME="short")
        data = {"PROJECT": "proj9", "EMAIL": "user@example.com"}
        with patch.object(user_settings, "data", data):
            write_node_batch_for_submitter(submitter_cls, server)

        text = (
            node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        ).read_text()
        for line in expected:
            assert line in text

    @pytest.mark.parametrize(
        "submitter_cls, scheduler",
        [
            (SLURMSubmitter, "SLURM"),
            (PBSSubmitter, "PBS"),
            (LSFSubmitter, "LSF"),
        ],
    )
    @pytest.mark.parametrize("settings", [None, {}])
    def test_header_omits_unset_options(
        self, node_batch_scripts, submitter_cls, scheduler, settings
    ):
        # No user settings (or empty ones), no queue, GPUs or time limit.
        user = None if settings is None else SimpleNamespace(data=settings)
        with patch("chemsmart.settings.submitters.user_settings", user):
            write_node_batch_for_submitter(
                submitter_cls, make_node_server(scheduler)
            )

        text = (
            node_batch_scripts / "chemsmart_sub_mol_batch_nodes.sh"
        ).read_text()
        for option in (
            "gpu",
            "--partition",
            "--account",
            "--mail",
            "--time",
            "#PBS -q",
            "#PBS -P",
            "#PBS -M",
            "walltime",
            "#BSUB -P",
            "#BSUB -W",
        ):
            assert option not in text

    def test_empty_batch_writes_nothing(self, node_batch_scripts, caplog):
        job = SimpleNamespace(label="a")
        with caplog.at_level("WARNING"):
            SLURMSubmitter(
                job=job, server=make_node_server()
            ).write_node_batch_job(
                batch_job=BatchJob(jobs=[]),
                num_nodes=1,
                task=NODE_BATCH_DEFAULT_TASK,
            )
        assert "No jobs provided for node batch" in caplog.text
        assert list(node_batch_scripts.iterdir()) == []

    def test_scheduler_without_node_batches_is_rejected(self):
        server = make_node_server("FUGAKU")
        job = SimpleNamespace(label="a")
        with pytest.raises(ValueError, match="use SLURM, PBS or LSF"):
            FUGAKUSubmitter(job=job, server=server).write_node_batch_job(
                batch_job=BatchJob(jobs=[job]),
                num_nodes=1,
                task=NODE_BATCH_DEFAULT_TASK,
            )

    def test_task_larger_than_a_node_writes_nothing(self, node_batch_scripts):
        job = SimpleNamespace(label="a")
        with pytest.raises(ValueError, match="cores=256"):
            SLURMSubmitter(
                job=job, server=make_node_server()
            ).write_node_batch_job(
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
        server = make_node_server()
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
        server = make_node_server()
        batch = BatchJob(jobs=[SimpleNamespace(label="a")], label="mols")
        with (
            patch.object(server, "submit_node_batch") as node,
            patch.object(server, "submit_array_job") as array,
        ):
            server.submit_batch(batch, policy=SchedulerArrayPolicy())
        array.assert_called_once()
        node.assert_not_called()

    def test_empty_batch_is_not_submitted(self, caplog):
        server = make_node_server()
        policy = NodeBatchPolicy(num_nodes=1, task_cores=2, task_mem_gb=4)
        with (
            patch.object(server, "get_submitter") as get_submitter,
            caplog.at_level("WARNING"),
        ):
            server.submit_node_batch(BatchJob(jobs=[]), policy)
        assert "No jobs to submit as node batch" in caplog.text
        get_submitter.assert_not_called()

    def test_test_mode_writes_without_queueing(self, node_batch_scripts):
        server = make_node_server()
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

    def test_batch_job_uses_the_node_policy(self):
        from chemsmart.jobs.gaussian.batch import GaussianBatchJob

        batch = GaussianBatchJob(
            jobs=[SimpleNamespace(label="a"), SimpleNamespace(label="b")],
            label="mols_batch",
        )
        captured = {}
        invoke_sub_process_pipeline_directly(
            ["gaussian", "qrc"],
            job=batch,
            captured=captured,
            jobrunner_attrs=self.NODE_RUNNER,
            ctx_obj={"num_nodes": 5},
        )
        assert captured["batch_job"] is batch
        assert captured["policy"] == NodeBatchPolicy(
            num_nodes=5, task_cores=2, task_mem_gb=4, task_gpus=0
        )

    def test_nestable_job_is_expanded_even_without_run_in_parallel(self):
        children = [SimpleNamespace(label=f"ts_qrc_{i}") for i in range(2)]
        parent = Mock(label="ts_qrc", PROGRAM="gaussian")
        parent.get_array_child_jobs.return_value = children

        captured = {}
        invoke_sub_process_pipeline_directly(
            ["gaussian", "qrc"],
            job=parent,
            captured=captured,
            subcommand_list=[
                {"name": "sub", "kwargs": {}},
                {"name": "gaussian", "kwargs": {}},
                {"name": "qrc", "kwargs": {}},
            ],
            jobrunner_attrs=self.NODE_RUNNER,
            ctx_obj={"num_nodes": 5},
        )

        assert captured["batch_job"].jobs == children
        assert captured["batch_job"].label == "ts_qrc"
        assert isinstance(captured["policy"], NodeBatchPolicy)

    def test_single_job_becomes_a_one_task_batch(self):
        job = Mock(spec=Job, label="ts_qrc")
        captured = {}
        invoke_sub_process_pipeline_directly(
            ["gaussian", "qrc"],
            job=job,
            captured=captured,
            jobrunner_attrs=self.NODE_RUNNER,
            ctx_obj={"num_nodes": 5},
        )
        assert captured["batch_job"].jobs == [job]
        assert captured["batch_job"].label == "ts_qrc"
        assert captured["batch_cli_args"] == [["gaussian", "qrc"]]
        assert captured["cli_args"] is None

    def test_test_flag_warns_that_nothing_is_submitted(self):
        job = Mock(spec=Job, label="ts_qrc")
        with patch("chemsmart.cli.sub.logger") as logger:
            invoke_sub_process_pipeline_directly(
                ["gaussian", "qrc"],
                job=job,
                jobrunner_attrs=self.NODE_RUNNER,
                ctx_obj={"num_nodes": 5},
                test=True,
            )
        logger.warning.assert_any_call(
            'Not submitting as "test" flag specified.'
        )

    def test_job_list_becomes_one_batch_with_a_cli_per_job(self):
        jobs = [Mock(spec=Job, label="frag_1"), Mock(spec=Job, label="frag_2")]
        captured = {}
        invoke_sub_process_pipeline_directly(
            ["gaussian", "qrc"],
            job=jobs,
            captured=captured,
            jobrunner_attrs=self.NODE_RUNNER,
            ctx_obj={"num_nodes": 5},
        )
        assert captured["batch_job"].jobs == jobs
        assert captured["batch_cli_args"] == [["gaussian", "qrc"]] * 2


class TestSubNodeBatchCli:
    """``-N 5 -n 2`` on 128-core nodes: 64 jobs per node, 320 at once."""

    def test_log_selection_runs_as_one_task_per_structure(
        self,
        node_batch_scripts,
        gaussian_yaml_settings_gas_solv_project_name,
        gaussian_outputs_test_directory,
    ):
        log = os.path.join(
            gaussian_outputs_test_directory, "5PQ_Me_ts1_no_pd_opt.log"
        )
        manifest, run_script = invoke_sub_node_batch_cli(
            node_batch_scripts,
            gaussian_yaml_settings_gas_solv_project_name,
            log,
        )

        assert manifest["num_nodes"] == 5
        # The server keeps describing one node; -n describes one job, and
        # -m defaults to the job's share of node memory (256 * 2 / 128).
        assert manifest["node"] == NODE_BATCH_DEFAULT_NODE
        assert manifest["task"] == {"cores": 2, "mem_gb": 4, "gpus": 0}
        assert (
            make_node_batch(
                node=manifest["node"], task=manifest["task"]
            ).tasks_per_node
            == 64
        )
        assert manifest["labels"] == [
            f"5PQ_Me_ts1_no_pd_opt_idx{i}_opt" for i in (1, 2, 3)
        ]
        # Each task replays the source with its own index, as arrays do.
        task_cli = parse_array_task_cli(run_script)
        for task_id in (1, 2, 3):
            args = task_cli[task_id]
            assert args[args.index("--index") + 1] == str(task_id)
            assert args[args.index("--filename") + 1] == log
            assert args[args.index("--mem-gb") + 1] == "4"
            assert args[args.index("--num-gpus") + 1] == "0"
            assert "--num-nodes" not in args

    def test_explicit_memory_is_kept_and_max_tasks_is_ignored(
        self,
        node_batch_scripts,
        gaussian_yaml_settings_gas_solv_project_name,
        gaussian_outputs_test_directory,
    ):
        log = os.path.join(
            gaussian_outputs_test_directory, "5PQ_Me_ts1_no_pd_opt.log"
        )
        with patch("chemsmart.cli.sub.logger") as logger:
            manifest, run_script = invoke_sub_node_batch_cli(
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

    @pytest.mark.parametrize("scheduler", ["SLURM", "PBS"])
    def test_gpu_server_defaults_task_gpus_to_zero_under_node_batch(
        self,
        node_batch_scripts,
        gaussian_yaml_settings_gas_solv_project_name,
        gaussian_outputs_test_directory,
        scheduler,
    ):
        log = os.path.join(
            gaussian_outputs_test_directory, "5PQ_Me_ts1_no_pd_opt.log"
        )
        gpu_server = make_node_server(scheduler, NUM_GPUS=4)
        manifest, run_script = invoke_sub_node_batch_cli(
            node_batch_scripts,
            gaussian_yaml_settings_gas_solv_project_name,
            log,
            server=gpu_server,
        )

        assert manifest["node"]["gpus"] == 4
        assert manifest["task"]["gpus"] == 0
        assert (
            make_node_batch(
                node=manifest["node"], task=manifest["task"]
            ).tasks_per_node
            == 64
        )
        task_cli = parse_array_task_cli(run_script)
        assert task_cli[1][task_cli[1].index("--num-gpus") + 1] == "0"

    def test_explicit_gpu_flag_is_preserved_on_slurm_node_batch(
        self,
        node_batch_scripts,
        gaussian_yaml_settings_gas_solv_project_name,
        gaussian_outputs_test_directory,
    ):
        log = os.path.join(
            gaussian_outputs_test_directory, "5PQ_Me_ts1_no_pd_opt.log"
        )
        gpu_server = make_node_server("SLURM", NUM_GPUS=4)
        manifest, run_script = invoke_sub_node_batch_cli(
            node_batch_scripts,
            gaussian_yaml_settings_gas_solv_project_name,
            log,
            "-g",
            "1",
            server=gpu_server,
        )

        assert manifest["task"]["gpus"] == 1
        assert (
            make_node_batch(
                node=manifest["node"], task=manifest["task"]
            ).tasks_per_node
            == 4
        )
        task_cli = parse_array_task_cli(run_script)
        assert task_cli[1][task_cli[1].index("--num-gpus") + 1] == "1"
