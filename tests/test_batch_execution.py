import json
from types import SimpleNamespace

from chemsmart.jobs.batch import (
    _batch_capacity,
    run_batch_chunk,
    run_slurm_batch,
)


def test_batch_capacity_respects_core_and_memory_limits():
    manifest = {
        "num_nodes": 5,
        "cores_per_node": 64,
        "memory_per_node_gb": 375,
        "gpus_per_node": 0,
        "task_cores": 1,
        "task_memory_gb": 10,
        "task_gpus": 0,
    }

    assert _batch_capacity(manifest) == 185


def test_batch_runner_continues_after_task_failure(tmp_path, mocker, capsys):
    manifest_path = tmp_path / "batch.json"
    manifest_path.write_text(
        json.dumps(
            {
                "num_nodes": 2,
                "cores_per_node": 4,
                "memory_per_node_gb": 8,
                "gpus_per_node": 0,
                "task_cores": 1,
                "task_memory_gb": 2,
                "task_gpus": 0,
                "tasks": [
                    {"label": f"structure_{i}", "runscript": f"run_{i}.py"}
                    for i in range(3)
                ],
            }
        )
    )
    commands = []

    def run_task(command, check, stderr, stdout=None):
        commands.append(command)
        if command[0] == "srun":
            run_batch_chunk(*command[-3:])
            return SimpleNamespace(returncode=0)
        return SimpleNamespace(
            returncode=1 if command[-1] == "run_1.py" else 0
        )

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=run_task)

    assert run_slurm_batch(manifest_path) == 1
    assert len(commands) == 4
    assert sum(command[0] == "srun" for command in commands) == 1
    assert "--cpus-per-task=4" in commands[0]

    report = json.loads((tmp_path / "batch.report.json").read_text())
    assert report["successful"] == 2
    assert report["failed"] == 1
    assert report["unfinished"] == 0
    assert [task["status"] for task in report["tasks"]] == [
        "successful",
        "failed",
        "successful",
    ]
    assert "successful=2, failed=1, unfinished=0" in capsys.readouterr().out


def test_batch_resume_skips_successful_tasks(tmp_path, mocker):
    manifest_path = tmp_path / "batch.json"
    manifest_path.write_text(
        json.dumps(
            {
                "num_nodes": 1,
                "cores_per_node": 2,
                "memory_per_node_gb": 4,
                "gpus_per_node": 0,
                "task_cores": 1,
                "task_memory_gb": 1,
                "task_gpus": 0,
                "tasks": [
                    {"label": f"structure_{i}", "runscript": f"run_{i}.py"}
                    for i in range(3)
                ],
            }
        )
    )
    (tmp_path / "batch.status.jsonl").write_text(
        json.dumps(
            {"index": 1, "label": "structure_0", "status": "successful"}
        )
        + "\n"
    )
    commands = []

    def run_task(command, check, stderr, stdout=None):
        commands.append(command)
        if command[0] == "srun":
            run_batch_chunk(*command[-3:])
        return SimpleNamespace(returncode=0)

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=run_task)
    assert run_slurm_batch(manifest_path) == 0
    assert sorted(
        command[-1] for command in commands if command[0] != "srun"
    ) == [
        "run_1.py",
        "run_2.py",
    ]


def test_step_launch_failure_leaves_tasks_unfinished(tmp_path, mocker):
    manifest_path = tmp_path / "batch.json"
    manifest_path.write_text(
        json.dumps(
            {
                "num_nodes": 1,
                "cores_per_node": 2,
                "memory_per_node_gb": 4,
                "gpus_per_node": 0,
                "task_cores": 1,
                "task_memory_gb": 1,
                "task_gpus": 0,
                "tasks": [
                    {"label": "structure_1", "runscript": "run_1.py"},
                    {"label": "structure_2", "runscript": "run_2.py"},
                ],
            }
        )
    )
    mocker.patch(
        "chemsmart.jobs.batch.subprocess.run",
        return_value=SimpleNamespace(returncode=1),
    )
    assert run_slurm_batch(manifest_path) == 1
    report = json.loads((tmp_path / "batch.report.json").read_text())
    assert report["successful"] == 0
    assert report["failed"] == 0
    assert report["unfinished"] == 2


def test_batch_capacity_rejects_invalid_and_over_limit_values():
    import pytest

    base = {
        "num_nodes": 2,
        "cores_per_node": 4,
        "memory_per_node_gb": 8,
        "gpus_per_node": 1,
        "task_cores": 1,
        "task_memory_gb": 2,
        "task_gpus": 0,
    }
    for overrides in (
        {"cores_per_node": 0},
        {"memory_per_node_gb": 0},
        {"task_cores": 0},
        {"task_memory_gb": 0},
        {"task_cores": 5},
        {"task_memory_gb": 9},
        {"task_gpus": 2},
    ):
        with pytest.raises(ValueError):
            _batch_capacity({**base, **overrides})


def test_batch_multi_node_multi_chunk_partial_stop(tmp_path, mocker):
    manifest_path = tmp_path / "multi.json"
    manifest_path.write_text(
        json.dumps(
            {
                "num_nodes": 2,
                "cores_per_node": 2,
                "memory_per_node_gb": 4,
                "gpus_per_node": 0,
                "task_cores": 1,
                "task_memory_gb": 1,
                "task_gpus": 0,
                "tasks": [
                    {"label": f"structure_{i}", "runscript": f"run_{i}.py"}
                    for i in range(260)
                ],
            }
        )
    )
    srun_chunks = []

    def run_task(command, check, stderr, stdout=None):
        if command[0] == "srun":
            result_file = command[-1]
            srun_chunks.append(result_file)
            if "chunk_00002" in result_file:
                return SimpleNamespace(returncode=1)
            run_batch_chunk(*command[-3:])
            return SimpleNamespace(returncode=0)
        return SimpleNamespace(returncode=0)

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=run_task)

    assert run_slurm_batch(manifest_path) == 1
    assert len(srun_chunks) == 2
    report = json.loads((tmp_path / "multi.report.json").read_text())
    assert report["successful"] == 128
    assert report["failed"] == 0
    assert report["unfinished"] == 132


def test_streaming_batch_mixed_failure_resume_retry_and_force_rerun(
    tmp_path, mocker
):
    from chemsmart.jobs.batch import (
        run_streaming_chunk,
        run_streaming_npz_batch,
    )

    xyz = tmp_path / "frames.xyz"
    xyz.write_text("1\na\nH 0 0 0\n1\nb\nH 0 0 1\n1\nc\nH 0 0 2\n")
    manifest_path = tmp_path / "stream.json"
    manifest_data = {
        "filename": str(xyz),
        "format": ".xyz",
        "index": ":",
        "base_label": "stream",
        "queue_capacity": 4,
        "num_nodes": 1,
        "cores_per_node": 2,
        "memory_per_node_gb": 4,
        "gpus_per_node": 0,
        "task_cores": 1,
        "task_memory_gb": 1,
        "task_gpus": 0,
        "task_arguments": ["xtb", "-f", str(xyz), "sp"],
    }
    manifest_path.write_text(json.dumps(manifest_data))

    fail_second = {"active": True}
    calls = []

    def fake_run(command, check=False, stdout=None, stderr=None, env=None):
        if command[0] == "srun":
            run_streaming_chunk(*command[-3:])
            return SimpleNamespace(returncode=0)
        label = command[command.index("--batch-label") + 1]
        calls.append((label, (env or {}).get("CHEMSMART_BATCH_RETRY")))
        if fail_second["active"] and label.endswith("_idx2"):
            return SimpleNamespace(returncode=1)
        return SimpleNamespace(returncode=0)

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=fake_run)

    # First run: idx2 fails, idx1 & idx3 succeed
    assert run_streaming_npz_batch(manifest_path) == 1
    report = json.loads((tmp_path / "stream.report.json").read_text())
    assert report["successful"] == 2
    assert report["failed"] == 1
    assert report["unfinished"] == 0
    assert len(calls) == 3

    # Second run (resume): only idx2 reruns, with CHEMSMART_BATCH_RETRY=1
    calls.clear()
    fail_second["active"] = False
    assert run_streaming_npz_batch(manifest_path) == 0
    assert calls == [("stream_idx2", "1")]
    report = json.loads((tmp_path / "stream.report.json").read_text())
    assert report["successful"] == 3
    assert report["failed"] == 0

    # Third run with -R / --no-skip-completed: forces all 3 to rerun
    calls.clear()
    manifest_data["task_arguments"] = ["-R", "xtb", "-f", str(xyz), "sp"]
    manifest_path.write_text(json.dumps(manifest_data))
    assert run_streaming_npz_batch(manifest_path) == 0
    assert len(calls) == 3


def test_streaming_batch_geometry_change_invalidates_fingerprint(
    tmp_path, mocker
):
    from chemsmart.jobs.batch import (
        run_streaming_chunk,
        run_streaming_npz_batch,
    )

    xyz = tmp_path / "geom.xyz"
    xyz.write_text("1\na\nH 0 0 0\n1\nb\nH 0 0 1\n")
    manifest_path = tmp_path / "geom.json"
    manifest_path.write_text(
        json.dumps(
            {
                "filename": str(xyz),
                "format": ".xyz",
                "index": ":",
                "base_label": "geom",
                "queue_capacity": 4,
                "num_nodes": 1,
                "cores_per_node": 2,
                "memory_per_node_gb": 4,
                "gpus_per_node": 0,
                "task_cores": 1,
                "task_memory_gb": 1,
                "task_gpus": 0,
                "task_arguments": ["xtb", "-f", str(xyz), "sp"],
            }
        )
    )
    ran = []

    def fake_run(command, check=False, stdout=None, stderr=None, env=None):
        if command[0] == "srun":
            run_streaming_chunk(*command[-3:])
            return SimpleNamespace(returncode=0)
        ran.append(command[command.index("--batch-label") + 1])
        return SimpleNamespace(returncode=0)

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=fake_run)
    assert run_streaming_npz_batch(manifest_path) == 0
    assert sorted(ran) == ["geom_idx1", "geom_idx2"]

    # Mutate only frame 1's coordinates; frame 2 stays identical
    ran.clear()
    xyz.write_text("1\na\nH 0 0 5\n1\nb\nH 0 0 1\n")
    assert run_streaming_npz_batch(manifest_path) == 0
    assert ran == ["geom_idx1"]


def test_streaming_batch_multi_node_and_job_label_handoff(tmp_path, mocker):
    from pathlib import Path

    from chemsmart.jobs.batch import (
        run_streaming_chunk,
        run_streaming_npz_batch,
    )
    from chemsmart.utils.labels import JobLabel

    xyz = tmp_path / "six.xyz"
    xyz.write_text("".join(f"1\nm{i}\nH 0 0 {i}\n" for i in range(6)))
    manifest_path = tmp_path / "mn.json"
    manifest_path.write_text(
        json.dumps(
            {
                "filename": str(xyz),
                "format": ".xyz",
                "index": ":",
                "base_label": "mn_sp",
                "job_label": vars(
                    JobLabel.from_cli(
                        label=None,
                        append_label=None,
                        source="mn",
                        subcommand="sp",
                    )
                ),
                "queue_capacity": 4,
                "num_nodes": 2,
                "cores_per_node": 2,
                "memory_per_node_gb": 4,
                "gpus_per_node": 0,
                "task_cores": 1,
                "task_memory_gb": 1,
                "task_gpus": 0,
                "task_arguments": ["xtb", "-f", str(xyz), "sp"],
            }
        )
    )
    srun_count = 0
    seen_batch_sources = []

    def fake_run(command, check=False, stdout=None, stderr=None, env=None):
        nonlocal srun_count
        if command[0] == "srun":
            srun_count += 1
            run_streaming_chunk(*command[-3:])
            return SimpleNamespace(returncode=0)
        assert "--batch-source" in command
        assert "--batch-index" in command
        idx = command[command.index("--batch-index") + 1]
        seen_batch_sources.append(idx)
        label_file = (env or {}).get("CHEMSMART_BATCH_LABEL_FILE")
        assert label_file
        Path(label_file).write_text(f"resolved_mn_idx{idx}_sp")
        return SimpleNamespace(returncode=0)

    mocker.patch("chemsmart.jobs.batch.subprocess.run", side_effect=fake_run)
    assert run_streaming_npz_batch(manifest_path) == 0
    assert (
        srun_count == 3
    )  # 6 tasks / (queue_capacity 4 // 2 nodes = 2 per chunk)
    assert sorted(seen_batch_sources) == ["1", "2", "3", "4", "5", "6"]
    report = json.loads((tmp_path / "mn.report.json").read_text())
    assert report["successful"] == 6
    status_lines = [
        json.loads(line)
        for line in (tmp_path / "mn.status.jsonl").read_text().splitlines()
        if line.strip()
    ]
    labels = {
        row["index"]: row["label"]
        for row in status_lines
        if row.get("status") == "successful"
    }
    assert labels[1] == "resolved_mn_idx1_sp"
