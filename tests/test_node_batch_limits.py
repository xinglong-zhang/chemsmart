import json
from io import StringIO
from types import SimpleNamespace

import click
import pytest

from chemsmart.cli.main import maybe_submit_deferred_npz
from chemsmart.io.xyz.xyzfile import XYZFile
from chemsmart.jobs.batch import (
    _batch_capacity,
    _replace_task_structure,
    run_slurm_batch,
    run_streaming_chunk,
    run_streaming_npz_batch,
)
from chemsmart.settings.server import Server
from chemsmart.settings.submitters import SLURMSubmitter


@pytest.mark.parametrize(
    "field,value",
    [
        ("num_nodes", 0),
        ("task_cores", 5),
        ("task_memory_gb", 9),
        ("task_gpus", 3),
        ("task_gpus", -1),
    ],
)
def test_invalid_allocation(field, value, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    resources = dict(
        num_nodes=1,
        cores_per_node=4,
        memory_per_node_gb=8,
        gpus_per_node=2,
        task_cores=1,
        task_memory_gb=1,
        task_gpus=1,
    )
    assert _batch_capacity(resources) == 2
    resources[field] = value
    with pytest.raises(ValueError):
        _batch_capacity(resources)
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=4, MEM_GB=8, NUM_GPUS=2
    )
    runner = SimpleNamespace(
        num_cores=resources["task_cores"],
        mem_gb=resources["task_memory_gb"],
        num_gpus=resources["task_gpus"],
    )
    job = SimpleNamespace(jobrunner=runner, label="sample")
    writer = SLURMSubmitter(server=server, job=job)
    writer.write_batch_job([], 1)
    with pytest.raises(ValueError):
        writer.write_batch_job([job], resources["num_nodes"])
    assert not list(tmp_path.iterdir())


def test_scheduler_commands(mocker):
    server = Server("test", SCHEDULER="SLURM", SUBMIT_COMMAND="sbatch")
    server.submit_batch_job([], 1)
    writer = SimpleNamespace(batch_submit_script="batch.sh")
    process = mocker.patch("chemsmart.settings.server.subprocess.Popen")
    process.return_value.wait.return_value = 3
    assert server._submit_batch_job(None, writer) == 3
    process.assert_called_once_with(["sbatch", "batch.sh"])
    pbs = Server("test", SCHEDULER="PBS")
    with pytest.raises(ValueError, match="SLURM"):
        pbs.submit_batch_job([object()], 1)
    with pytest.raises(ValueError, match="SLURM"):
        pbs.submit_streaming_npz_batch(
            script_path="job.sh",
            label="job",
            num_nodes=1,
            program="xtb",
            command=[],
        )


def test_script_setup():
    output = StringIO()
    setup = SimpleNamespace(
        conda_env="activate",
        modules=["module load xtb", "module load mpi\\n"],
        scripts=None,
        envars="export A=1",
        env={"A": "1"},
    )
    SLURMSubmitter._write_executable_configuration(output, setup)
    assert "activate\n" in output.getvalue()
    assert "module load xtb\n" in output.getvalue()
    assert "export A=1\n" in output.getvalue()


@pytest.mark.parametrize(
    "args", [[], ["sub", "convert"], ["sub", "xtb", "-f", "x.xyz", "sp"]]
)
def test_non_streaming_commands(args):
    assert not maybe_submit_deferred_npz(args)


def test_selection_replay():
    assert _replace_task_structure(
        ["xtb", "--filename=old", "--index=2", "opt"], "new", "frame"
    ) == ["--batch-label", "frame", "xtb", "--filename=new", "opt"]


@pytest.mark.parametrize(
    "content,exception",
    [
        ("0\n", ValueError),
        ("1\n", ValueError),
        ("2\ntitle\nH 0 0 0\n", ValueError),
        ("", IndexError),
    ],
)
def test_broken_xyz(tmp_path, content, exception):
    path = tmp_path / "bad.xyz"
    path.write_text(content)
    with pytest.raises(exception):
        list(XYZFile(str(path)).iter_molecule_results())


@pytest.mark.parametrize("capacity", [1, 100])
def test_streaming_failure_and_resume(tmp_path, mocker, capacity):
    source = tmp_path / "frames.xyz"
    source.write_text("1\n-1.2345\nHe 0 0 0\n" * 3)
    path = tmp_path / "batch.json"
    data = dict(
        filename=str(source),
        format=".xyz",
        index=":",
        base_label="job",
        num_nodes=1,
        cores_per_node=2,
        memory_per_node_gb=4,
        gpus_per_node=1,
        task_gpus=1,
        task_cores=1,
        task_memory_gb=1,
        task_arguments=["xtb", "-f", str(source), "sp"],
        queue_capacity=capacity,
    )
    path.write_text(json.dumps(data))
    journal = tmp_path / "batch.status.jsonl"
    journal.write_text('broken\n{"index":1,"status":"successful"}\n')
    launch = mocker.patch(
        "chemsmart.jobs.batch.subprocess.run",
        return_value=SimpleNamespace(returncode=1),
    )
    assert run_streaming_npz_batch(path) == 1
    assert "--gres=gpu:1" in launch.call_args.args[0]
    report = json.loads((tmp_path / "batch.report.json").read_text())
    assert (
        report["successful"] == 0
        and report["unfinished"] > 0
        and report["stopped"]
    )
    prepared = tmp_path / "prepared.xyz"
    prepared.touch()
    result = tmp_path / "result.json"
    launch.side_effect = OSError("step unavailable")
    run_streaming_chunk(path, json.dumps([[2, str(prepared)]]), result)
    assert json.loads(result.read_text())[0]["status"] == "failed"
    assert not prepared.exists()
    path.write_text(json.dumps(dict(data, queue_capacity=0)))
    with pytest.raises(ValueError, match="capacity"):
        run_streaming_npz_batch(path)
    path.write_text('{"tasks":[]}')
    assert run_slurm_batch(path) == 0


def test_deferred_validation_and_scheduler_rejection(
    tmp_path, monkeypatch, mocker
):
    from chemsmart.cli.main import _option_value
    from tests.helpers import fake_executable_configuration

    monkeypatch.chdir(tmp_path)
    assert _option_value(["-N"], "-N") is None
    assert not maybe_submit_deferred_npz(["sub", "xtb", "-f", "x.xyz"])
    args = ["sub", "-N", "1", "-q", "compute", "xtb", "-f", "x.xyz"]
    current = mocker.patch.object(
        Server, "current", return_value=Server("test", SCHEDULER="PBS")
    )
    with pytest.raises(click.UsageError, match="SLURM"):
        maybe_submit_deferred_npz(args + ["sp"])
    current.return_value = Server(
        "test",
        SCHEDULER="SLURM",
        NUM_CORES=4,
        MEM_GB=8,
        NUM_GPUS=0,
        SUBMIT_COMMAND="sbatch",
    )
    with pytest.raises(click.UsageError, match="label"):
        maybe_submit_deferred_npz(args + ["-l", "one", "-a", "two", "sp"])
    mocker.patch.object(Server, "ensure_batch_name_available")
    mocker.patch(
        "chemsmart.settings.executable.XTBExecutable.from_servername",
        return_value=fake_executable_configuration(),
    )
    mocker.patch(
        "chemsmart.settings.server.subprocess.run",
        return_value=SimpleNamespace(returncode=7),
    )
    with pytest.raises(click.ClickException, match="status 7"):
        maybe_submit_deferred_npz(args + ["sp"])
    assert (
        "--partition=compute"
        in (tmp_path / "x_sp_deferred_npz.sh").read_text()
    )


def test_xyz_selection_and_frame_errors(tmp_path):
    path = tmp_path / "frames.xyz"
    path.write_text(
        "1\none energy=-1.25\nHe 0 0 0\n"
        "1\ntwo\nHe bad 0 0\n"
        "1\nthree\nH 2 0 0\n\n"
    )
    source = XYZFile(str(path))
    selected = list(source.iter_molecule_results("1,3"))
    assert [i for i, _, _ in selected] == [1, 3]
    assert selected[0][1].energy == pytest.approx(-1.25)
    assert selected[1][1].energy is None
    assert sorted(i for i, _, _ in source.iter_molecule_results("::-1")) == [
        1,
        2,
        3,
    ]
    assert [i for i, _, _ in source.iter_molecule_results("-2:")] == [2, 3]
    assert [i for i, _, _ in source.iter_molecule_results("::2")] == [1, 3]
    assert list(source.iter_molecule_results("2"))[0][2] is not None
    with pytest.raises(IndexError, match="out of range"):
        list(source.iter_molecule_results("1,99"))


def test_large_gpu_batch_recovers_journal_and_dispatches_next_chunk(
    tmp_path, mocker
):
    from chemsmart.jobs.batch import run_batch_chunk

    jobs = [dict(label=f"j{i}", runscript="missing.py") for i in range(129)]
    path = tmp_path / "gpu.json"
    path.write_text(
        json.dumps(
            dict(
                num_nodes=1,
                cores_per_node=1,
                memory_per_node_gb=4,
                gpus_per_node=1,
                task_cores=1,
                task_memory_gb=1,
                task_gpus=1,
                tasks=jobs,
            )
        )
    )
    (tmp_path / "gpu.status.jsonl").write_text("invalid\n")

    def dispatch(command, **kwargs):
        if command[0] != "srun":
            raise OSError("cannot launch")
        assert "--gres=gpu:1" in command
        return SimpleNamespace(returncode=run_batch_chunk(*command[-3:]))

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=dispatch)
    assert run_slurm_batch(path) == 1
    report = json.loads((tmp_path / "gpu.report.json").read_text())
    assert report["failed"] == 129 and report["unfinished"] == 0
    assert report["tasks"][-1]["error"] == "cannot launch"


def test_streaming_invalid_frame_is_reported(tmp_path):
    source = tmp_path / "bad.xyz"
    source.write_text("1\nbroken\nH bad 0 0\n")
    path = tmp_path / "job.json"
    path.write_text(
        json.dumps(
            dict(
                filename=str(source),
                format=".xyz",
                index=":",
                base_label="job",
                num_nodes=1,
                cores_per_node=2,
                memory_per_node_gb=4,
                task_cores=1,
                task_memory_gb=1,
            )
        )
    )
    assert run_streaming_npz_batch(path) == 1
    assert (
        json.loads((tmp_path / "job.report.json").read_text())["failed"] == 1
    )


@pytest.mark.parametrize(
    "option", ["-i", "--index", "--si", "--structure-index"]
)
def test_replay_removes_original_selection(option):
    args = ["xtb", "-f", "old", option, "2", "sp"]
    assert _replace_task_structure(args, "selected.xyz", "sample") == [
        "--batch-label",
        "sample",
        "xtb",
        "-f",
        "selected.xyz",
        "sp",
    ]


def test_missing_and_redirected_scheduler_commands(mocker):
    writer = SimpleNamespace(batch_submit_script="batch.sh")
    server = Server("test", SCHEDULER="unknown")
    with pytest.raises(ValueError, match="submission command"):
        server._submit_batch_job(None, writer)
    server = Server("test", SCHEDULER="SLURM", SUBMIT_COMMAND="sbatch <")
    command = mocker.patch("chemsmart.settings.server.subprocess.Popen")
    server._submit_batch_job(None, writer)
    command.assert_called_once_with("sbatch < batch.sh", shell=True)


def test_unsupported_writer():
    from chemsmart.settings.submitters import Submitter

    with pytest.raises(NotImplementedError, match="node-limited"):
        Submitter.write_batch_job(SimpleNamespace(NAME="custom"), [], 1)


@pytest.mark.parametrize("program", ["xtb", "gaussian", "orca"])
def test_default_npz_selection(
    tmp_path, monkeypatch, mocker, program, multi_structure_project
):
    from pathlib import Path

    from click.testing import CliRunner

    from chemsmart.cli.sub import sub
    from chemsmart.io.npz import NPZFile

    source = Path(__file__).parent / "data/IOTests/revQM9_subset.npz"
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=4, MEM_GB=8, NUM_GPUS=0
    )
    monkeypatch.chdir(tmp_path)
    mocker.patch.object(Server, "current", return_value=server)
    submit = mocker.patch.object(server, "submit_batch_job")
    result = CliRunner().invoke(
        sub,
        [
            "-N",
            "1",
            "-g",
            "0",
            "-m",
            "2",
            "--test",
            program,
            "-p",
            multi_structure_project,
            "-f",
            str(source),
            "-c",
            "0",
            "-m",
            "1",
            "sp",
        ],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    assert len(submit.call_args.kwargs["jobs"]) == len(
        NPZFile(str(source)).get_molecules(return_list=True)
    )


def test_unlabelled_dry_run_does_not_submit(mocker):
    server = Server("test", SCHEDULER="SLURM")
    writer = mocker.Mock(batch_prefix=None)
    mocker.patch.object(server, "get_submitter", return_value=writer)
    submit = mocker.patch.object(server, "_submit_batch_job")
    server.submit_batch_job([SimpleNamespace(label=None)], 1, test=True)
    writer.write_batch_job.assert_called_once()
    submit.assert_not_called()


def test_batch_without_engine_uses_sanitized_label():
    server = Server("test", SCHEDULER="SLURM")
    writer = SLURMSubmitter(
        server=server,
        job=SimpleNamespace(PROGRAM=None),
        batch_label="two tasks",
    )
    assert writer.batch_prefix == "two_tasks"


@pytest.mark.parametrize(
    "bad_flags,expected",
    [
        (["-N", "0"], "at least 1"),
        (["-N", "abc"], "Invalid -N/--num-nodes"),
        (["-N", "1", "-n", "0"], "at least 1"),
        (["-N", "1", "-n", "9"], "more cores than one node"),
        (["-N", "1", "-m", "0"], "at least 1"),
        (["-N", "1", "-m", "32"], "more memory than one node"),
        (["-N", "1", "-g", "-1"], "at least 0"),
        (["-N", "1", "-g", "2"], "more GPUs than one node"),
        (["-N", "1", "-t", "0"], "must be positive"),
        (["-N", "1", "-t", "bad"], "Invalid -t/--time-hours"),
    ],
)
def test_deferred_npz_validates_resource_options_at_submit_time(
    tmp_path, monkeypatch, mocker, bad_flags, expected
):
    xyz = tmp_path / "sample.xyz"
    xyz.write_text("1\na\nH 0 0 0\n")
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=16, NUM_GPUS=1
    )
    monkeypatch.chdir(tmp_path)
    mocker.patch(
        "chemsmart.settings.server.Server.current", return_value=server
    )
    with pytest.raises(click.UsageError, match=expected):
        maybe_submit_deferred_npz(
            ["sub", *bad_flags, "--test", "xtb", "-f", str(xyz), "sp"]
        )


def test_deferred_npz_formats_float_hours_gpu_zero_and_named_server(
    tmp_path, monkeypatch, mocker
):
    from tests.helpers import fake_executable_configuration

    xyz = tmp_path / "sample.xyz"
    xyz.write_text("1\na\nH 0 0 0\n")
    server = Server(
        "mycluster", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=16, NUM_GPUS=2
    )
    monkeypatch.chdir(tmp_path)
    from_name = mocker.patch(
        "chemsmart.settings.server.Server.from_servername",
        return_value=server,
    )
    mocker.patch(
        "chemsmart.settings.executable.XTBExecutable.from_servername",
        return_value=fake_executable_configuration(),
    )
    assert maybe_submit_deferred_npz(
        [
            "sub",
            "-s",
            "mycluster",
            "-N",
            "2",
            "-n",
            "2",
            "-m",
            "4",
            "-g",
            "0",
            "-t",
            "48.0",
            "--test",
            "xtb",
            "-f",
            str(xyz),
            "sp",
        ]
    )
    from_name.assert_called_once_with("mycluster")
    manifest = json.loads(
        (tmp_path / "sample_sp_deferred_npz.json").read_text()
    )
    assert manifest["task_cores"] == 2
    assert manifest["task_memory_gb"] == 4
    assert manifest["task_gpus"] == 0
    script = (tmp_path / "sample_sp_deferred_npz.sh").read_text()
    assert "#SBATCH --time=48:00:00" in script


@pytest.mark.parametrize("program", ["xtb", "gaussian", "orca"])
def test_deferred_manifest_task_arguments_replay_through_run(
    tmp_path, monkeypatch, mocker, program, multi_structure_project
):
    from click.testing import CliRunner

    from chemsmart.cli.run import run
    from tests.helpers import fake_executable_configuration

    xyz = tmp_path / "pair.xyz"
    xyz.write_text("1\na\nHe 0 0 0\n1\nb\nHe 1 0 0\n")
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=16, NUM_GPUS=0
    )
    monkeypatch.chdir(tmp_path)
    mocker.patch(
        "chemsmart.settings.server.Server.current", return_value=server
    )
    mocker.patch(
        "chemsmart.settings.executable."
        + {
            "xtb": "XTBExecutable",
            "gaussian": "GaussianExecutable",
            "orca": "ORCAExecutable",
        }[program]
        + ".from_servername",
        return_value=fake_executable_configuration(),
    )
    assert maybe_submit_deferred_npz(
        [
            "sub",
            "-N",
            "1",
            "-n",
            "1",
            "-t",
            "12",
            "-q",
            "compute",
            "-v",
            "--print-command",
            "--test",
            program,
            "-p",
            multi_structure_project,
            "-f",
            str(xyz),
            "-c",
            "0",
            "-m",
            "1",
            "sp",
        ]
    )
    manifest = json.loads((tmp_path / "pair_sp_deferred_npz.json").read_text())
    single_xyz = tmp_path / "frame1.xyz"
    single_xyz.write_text("1\na\nHe 0 0 0\n")
    replay_args = [
        "--batch-source",
        str(xyz),
        "--batch-index",
        "1",
        *_replace_task_structure(
            manifest["task_arguments"], str(single_xyz), "pair_idx1_sp"
        ),
    ]
    executed = []
    mocker.patch(
        "chemsmart.cli.run._run_single_job",
        side_effect=lambda job, *args, **kw: executed.append(job),
    )
    mocker.patch("chemsmart.jobs.job.Job.is_complete", return_value=True)
    result = CliRunner().invoke(run, replay_args)
    assert result.exit_code == 0, (result.output, result.exception)
    assert len(executed) == 1
    assert executed[0].label.startswith("pair_idx1_sp")


def test_directory_streaming_empty_mixed_npz_and_ignores_subdirs(tmp_path):
    import numpy as np

    from chemsmart.jobs.batch import iter_batch_structures

    empty_dir = tmp_path / "empty"
    empty_dir.mkdir()
    with pytest.raises(ValueError, match="No XYZ or NPZ files"):
        list(
            iter_batch_structures(
                {
                    "filename": str(empty_dir),
                    "format": "directory",
                    "index": ":",
                }
            )
        )

    mixed = tmp_path / "mixed"
    mixed.mkdir()
    (mixed / "01.xyz").write_text("1\na\nH 0 0 0\n")
    np.savez(
        mixed / "02.npz",
        coords=np.array([[[0.0, 0.0, 2.0]]]),
        charges=np.array([[1]]),
    )
    nested = mixed / "nested"
    nested.mkdir()
    (nested / "ignored.xyz").write_text("1\nb\nH 0 0 9\n")

    results = list(
        iter_batch_structures(
            {"filename": str(mixed), "format": "directory", "index": ":"}
        )
    )
    assert [idx for idx, _, _ in results] == [1, 2]
    assert all(err is None for _, _, err in results)
    assert [float(mol.positions[0, 2]) for _, mol, _ in results] == [0.0, 2.0]


def test_deferred_npz_fractional_hours_and_sanitized_label(
    tmp_path, monkeypatch, mocker
):
    from tests.helpers import fake_executable_configuration

    xyz = tmp_path / "my dataset.xyz"
    xyz.write_text("1\na\nH 0 0 0\n")
    server = Server(
        "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=16, NUM_GPUS=0
    )
    monkeypatch.chdir(tmp_path)
    mocker.patch(
        "chemsmart.settings.server.Server.current", return_value=server
    )
    mocker.patch(
        "chemsmart.settings.executable.XTBExecutable.from_servername",
        return_value=fake_executable_configuration(),
    )
    assert maybe_submit_deferred_npz(
        [
            "sub",
            "-N",
            "1",
            "-t",
            "1.5",
            "--test",
            "xtb",
            "-f",
            str(xyz),
            "-l",
            "dir/my job",
            "sp",
        ]
    )
    script = tmp_path / "dir_my_job_sp_deferred_npz.sh"
    assert script.is_file()
    text = script.read_text()
    assert "#SBATCH --job-name=dir_my_job_sp" in text
    assert "#SBATCH --time=1:30:00" in text


def test_main_handles_deferred_click_exception_cleanly(monkeypatch, capsys):
    import sys

    from chemsmart.cli.main import main

    monkeypatch.setattr(
        sys,
        "argv",
        ["chemsmart", "sub", "-N", "0", "xtb", "-f", "a.xyz", "sp"],
    )
    monkeypatch.setattr(
        "chemsmart.settings.server.Server.current",
        lambda: Server("test", SCHEDULER="SLURM", NUM_CORES=4, MEM_GB=8),
    )
    with pytest.raises(SystemExit) as exc_info:
        main()
    assert exc_info.value.code == 2
    assert "at least 1" in capsys.readouterr().err


def test_unsafe_filename_chars_pattern():
    import re

    from chemsmart.utils.repattern import unsafe_filename_chars_pattern

    assert re.sub(unsafe_filename_chars_pattern, "_", "a/b c:d") == "a_b_c_d"
    assert re.sub(unsafe_filename_chars_pattern, "_", "safe_Name-1.2") == (
        "safe_Name-1.2"
    )
