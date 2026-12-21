from types import SimpleNamespace
from unittest.mock import patch

import click
from click.testing import CliRunner

from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from chemsmart.jobs.job import Job
from chemsmart.utils.cli import MyCommand
from tests.helpers import IncompleteTestJob, invoke_test_sub_jobs


def test_num_nodes_routes_job_list_to_one_batch_submission():
    result, server, jobs = invoke_test_sub_jobs(
        ["-N", "2", "--test", "test-batch"]
    )

    assert result.exit_code == 0, result.output
    server.submit_batch_job.assert_called_once()
    assert server.submit_batch_job.call_args.kwargs["jobs"] == jobs
    assert server.submit_batch_job.call_args.kwargs["num_nodes"] == 2
    assert all(
        "--batch-label" in args
        for args in server.submit_batch_job.call_args.kwargs["cli_args"]
    )
    server.submit.assert_not_called()


def test_omitting_num_nodes_keeps_individual_submissions():
    result, server, jobs = invoke_test_sub_jobs(["--test", "test-batch"])

    assert result.exit_code == 0, result.output
    assert server.submit.call_count == len(jobs)
    server.submit_batch_job.assert_not_called()


def test_batch_run_marks_incomplete_job_as_failed():
    job = IncompleteTestJob(molecule=None, label="structure_1", jobrunner=None)

    @click.command("test-batch-run", cls=MyCommand)
    def test_batch_run():
        return job

    run.add_command(test_batch_run)
    try:
        with (
            patch(
                "chemsmart.cli.run.JobRunner",
                return_value=SimpleNamespace(),
            ),
            patch("chemsmart.cli.run._run_single_job"),
        ):
            result = CliRunner().invoke(
                run,
                ["--batch-label", "structure_1", "test-batch-run"],
            )
    finally:
        run.commands.pop("test-batch-run", None)

    assert result.exit_code != 0
    assert "did not complete" in str(result.exception)


def test_empty_node_batch_is_not_submitted():
    result, server, _ = invoke_test_sub_jobs(
        ["-N", "1", "test-batch"], count=0
    )
    assert result.exit_code == 0
    server.submit_batch_job.assert_not_called()


def test_batch_run_rejects_batchjob_and_handles_single_job_list(
    tmp_path, monkeypatch
):
    from chemsmart.jobs.batch import BatchJob

    child = Job(molecule=None, label="orig", jobrunner=None)
    batch = BatchJob(jobs=[child], label="parent")

    @click.command("test-batch-reject", cls=MyCommand)
    def test_batch_reject():
        return batch

    @click.command("test-single-list", cls=MyCommand)
    def test_single_list():
        return [child]

    run.add_command(test_batch_reject)
    run.add_command(test_single_list)
    label_file = tmp_path / "resolved_label.txt"
    monkeypatch.setenv("CHEMSMART_BATCH_LABEL_FILE", str(label_file))
    monkeypatch.setenv("CHEMSMART_BATCH_RETRY", "1")
    try:
        with (
            patch(
                "chemsmart.cli.run.JobRunner",
                return_value=SimpleNamespace(),
            ),
            patch("chemsmart.cli.run._run_single_job"),
            patch.object(Job, "is_complete", return_value=True),
        ):
            bad = CliRunner().invoke(
                run, ["--batch-label", "sub_1", "test-batch-reject"]
            )
            assert bad.exit_code != 0
            assert "BatchJob" in str(bad.exception)

            good = CliRunner().invoke(
                run, ["--batch-label", "sub_1", "test-single-list"]
            )
            assert good.exit_code == 0, (good.output, good.exception)
    finally:
        run.commands.pop("test-batch-reject", None)
        run.commands.pop("test-single-list", None)

    assert child.label == "sub_1"
    assert child.skip_completed is False
    assert label_file.read_text() == "sub_1"


def test_sub_num_nodes_preserves_node_capacity_and_writes_batch_scripts(
    tmp_path, monkeypatch
):
    import json

    from chemsmart.settings.server import Server
    from tests.helpers import fake_executable_configuration

    xyz = tmp_path / "pair.xyz"
    xyz.write_text("1\na\nHe 0 0 0\n1\nb\nHe 1 0 0\n")
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=24, NUM_GPUS=1
    )
    monkeypatch.chdir(tmp_path)
    with (
        patch("chemsmart.cli.sub.Server.current", return_value=server),
        patch(
            "chemsmart.settings.executable.XTBExecutable.from_servername",
            return_value=fake_executable_configuration(),
        ),
    ):
        result = CliRunner().invoke(
            sub,
            [
                "-N",
                "2",
                "-n",
                "1",
                "-m",
                "2",
                "-g",
                "0",
                "--test",
                "xtb",
                "-p",
                "test",
                "-f",
                str(xyz),
                "-i",
                "1,2",
                "-c",
                "0",
                "-m",
                "1",
                "sp",
            ],
        )
    assert result.exit_code == 0, (result.output, result.exception)
    # Node capacity on server must not be overwritten by per-task flags
    assert server.num_cores == 8
    assert server.mem_gb == 24
    assert server.num_gpus == 1

    manifests = list(tmp_path.glob("xtb_*.json"))
    assert len(manifests) == 1
    manifest = json.loads(manifests[0].read_text())
    assert manifest["num_nodes"] == 2
    assert manifest["cores_per_node"] == 8
    assert manifest["memory_per_node_gb"] == 24
    assert manifest["gpus_per_node"] == 1
    assert manifest["task_cores"] == 1
    assert manifest["task_memory_gb"] == 2
    assert manifest["task_gpus"] == 0
    assert len(manifest["tasks"]) == 2
    for task in manifest["tasks"]:
        assert (tmp_path / task["runscript"]).is_file()
    submit_scripts = list(tmp_path.glob("xtb_*.sh"))
    assert len(submit_scripts) == 1
    script_text = submit_scripts[0].read_text()
    assert "#SBATCH --nodes=2" in script_text
    assert "#SBATCH --ntasks-per-node=8" in script_text


def test_prepare_structure_inputs_skips_table_batch_entries(
    tmp_path, monkeypatch
):
    from chemsmart.cli.utils import prepare_structure_inputs
    from chemsmart.jobs.batch import set_job_batch_entry

    monkeypatch.chdir(tmp_path)
    jobs = [
        Job(molecule=None, label="row_1", jobrunner=None),
        Job(molecule=None, label="row_2", jobrunner=None),
    ]
    set_job_batch_entry(
        jobs[0], {"filepath": "row1.xyz", "charge": 0, "scheme": "direct"}
    )
    set_job_batch_entry(
        jobs[1], {"filepath": "row2.xyz", "charge": -1, "scheme": "direct"}
    )
    prepared = list(
        prepare_structure_inputs(
            jobs,
            source="table.csv",
            commands=[{"name": "gaussian"}],
        )
    )
    assert [path for _, path in prepared] == [None, None]
    assert not list(tmp_path.glob("chemsmart_inputs_*"))


def test_slurm_write_batch_job_keeps_shared_flat_cli_args_when_len_matches_jobs(
    tmp_path, monkeypatch
):
    from chemsmart.settings.server import Server
    from chemsmart.settings.submitters import SLURMSubmitter
    from tests.helpers import fake_executable_configuration

    monkeypatch.chdir(tmp_path)
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=4, MEM_GB=8, NUM_GPUS=0
    )
    shared_cli = ["run", "xtb", "sp"]
    jobs = [
        SimpleNamespace(
            label=f"mol_{i}",
            execution_name=f"mol_{i}",
            PROGRAM="xtb",
            jobrunner=SimpleNamespace(num_cores=1, mem_gb=2, num_gpus=0),
        )
        for i in range(len(shared_cli))
    ]
    writer = SLURMSubmitter(server=server, job=jobs[0], batch_label="flat")
    with patch(
        "chemsmart.settings.executable.XTBExecutable.from_servername",
        return_value=fake_executable_configuration(),
    ):
        writer.write_batch_job(jobs, num_nodes=1, cli_args=shared_cli)
    runscript_text = (
        tmp_path / f"{writer.batch_prefix}_run_00001.py"
    ).read_text()
    assert "'run', 'xtb', 'sp'" in runscript_text or (
        '"run", "xtb", "sp"' in runscript_text
    )
