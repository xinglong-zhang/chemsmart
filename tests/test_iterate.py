"""Focused integration tests for the Iterate v2 generation workflow.

The suite deliberately tests public behavior with small molecules.  Geometry
tests run the complete YAML -> CLI -> runner -> analyzer -> XYZ path and
compare against manually generated golden files.  Combination tests stop
before optimization so traversal rules can be checked exactly and quickly.
"""

from __future__ import annotations

import importlib
import logging
import os
import sys
from collections import Counter
from datetime import datetime
from itertools import product
from pathlib import Path

import click
import numpy as np
import pytest
import yaml
from click.testing import CliRunner

from chemsmart.cli.iterate.direct_cmd import build_iterate_direct_config
from chemsmart.cli.main import entry_point
from chemsmart.cli.run import run
from chemsmart.jobs.iterate.job import IterateExecutionError, IterateJob
from chemsmart.jobs.iterate.output import IterateOutputWriter
from chemsmart.jobs.iterate.report import (
    ERROR_CODE_INPUT,
    ERROR_CODE_INTERNAL,
    ERROR_CODE_TIMEOUT,
    IterateReport,
)
from chemsmart.jobs.iterate.runner import (
    IterateAssignment,
    IterateCombination,
    IterateJobRunner,
)
from chemsmart.jobs.iterate.settings import (
    IterateJobSettings,
    resolve_algorithm_config,
)
from chemsmart.utils.iterate import (
    generate_yaml_template,
    validate_iterate_config,
    validate_yaml_config,
)
from tests.helpers import (
    assert_uses_submitting_python,
    extract_run_script_cli_args,
)

pytestmark = pytest.mark.usefixtures("chemsmart_templates_config")

TESTS_DIR = Path(__file__).resolve().parent
DATA_DIR = TESTS_DIR / "data" / "IterateTests"
CONFIG_DIR = DATA_DIR / "configs"
INPUT_DIR = DATA_DIR / "input"
EXPECTED_DIR = DATA_DIR / "expected_output"
TEMPLATE_GOLDEN = CONFIG_DIR / "iterate_template.yaml"

GENERATION_LABELS = {
    "benzene_1Me",
    "benzene_1OH",
    "benzene_3Me",
    "benzene_3OH",
    "benzene_1Me_3Me",
    "benzene_1Me_3OH",
    "benzene_1OH_3Me",
    "benzene_1OH_3OH",
}


def _read_xyz(path: Path) -> dict[str, tuple[list[str], np.ndarray]]:
    """Parse a merged or single-structure XYZ file by comment label."""
    lines = path.read_text().splitlines()
    structures = {}
    cursor = 0

    while cursor < len(lines):
        if not lines[cursor].strip():
            cursor += 1
            continue

        atom_count = int(lines[cursor].strip())
        cursor += 1
        label = lines[cursor].strip()
        cursor += 1

        symbols = []
        coordinates = []
        for line in lines[cursor : cursor + atom_count]:
            fields = line.split()
            assert (
                len(fields) >= 4
            ), f"Malformed XYZ atom line in {path}: {line}"
            symbols.append(fields[0])
            coordinates.append([float(value) for value in fields[1:4]])
        cursor += atom_count

        assert label, f"Missing XYZ comment label in {path}"
        assert label not in structures, f"Duplicate XYZ label: {label}"
        structures[label] = (symbols, np.asarray(coordinates, dtype=float))

    return structures


def _assert_structure_maps_equal(
    actual: dict[str, tuple[list[str], np.ndarray]],
    expected: dict[str, tuple[list[str], np.ndarray]],
) -> None:
    """Compare labels, atom order, and coordinates for two structure maps."""
    assert set(actual) == set(expected)
    for label in sorted(expected):
        actual_symbols, actual_positions = actual[label]
        expected_symbols, expected_positions = expected[label]
        assert actual_symbols == expected_symbols, label
        np.testing.assert_allclose(
            actual_positions,
            expected_positions,
            rtol=0,
            atol=5e-5,
            err_msg=label,
        )


def _build_job_from_config_path(
    config_path: Path,
    jobrunner,
    tmp_path: Path,
    *,
    combination_mode: str = "independent",
    timeout: float = 120,
    min_substituted_sites: int | None = None,
    max_substituted_sites: int | None = None,
    exact_substituted_sites: int | None = None,
) -> IterateJob:
    raw_config = yaml.safe_load(config_path.read_text())
    config = validate_yaml_config(raw_config, str(config_path))
    algorithm_config = resolve_algorithm_config(
        yaml_algorithm=config.get("algorithm")
    )
    settings = IterateJobSettings(
        config_file=str(config_path),
        algorithm_config=algorithm_config,
        combination_mode=combination_mode,
        min_substituted_sites=min_substituted_sites,
        max_substituted_sites=max_substituted_sites,
        exact_substituted_sites=exact_substituted_sites,
    )
    settings.skeleton_list = config["skeletons"]
    settings.substituent_list = config["substituents"]
    return IterateJob(
        settings=settings,
        jobrunner=jobrunner,
        nprocs=1,
        timeout=timeout,
        outputfile=str(tmp_path / config_path.stem),
    )


def _build_job_from_standard_config(
    config: dict,
    jobrunner,
    tmp_path: Path,
    *,
    combination_mode: str = "independent",
    algorithm_config=None,
) -> IterateJob:
    settings = IterateJobSettings(
        algorithm_config=algorithm_config or resolve_algorithm_config(),
        combination_mode=combination_mode,
    )
    settings.skeleton_list = config["skeletons"]
    settings.substituent_list = config["substituents"]
    return IterateJob(
        settings=settings,
        jobrunner=jobrunner,
        nprocs=1,
        outputfile=str(tmp_path / "standard_iterate"),
    )


def _build_job(
    config_name: str,
    jobrunner,
    tmp_path: Path,
    *,
    combination_mode: str = "independent",
    timeout: float = 120,
    min_substituted_sites: int | None = None,
    max_substituted_sites: int | None = None,
    exact_substituted_sites: int | None = None,
) -> IterateJob:
    """Build a real IterateJob from one of the small v2 YAML fixtures."""
    return _build_job_from_config_path(
        CONFIG_DIR / config_name,
        jobrunner,
        tmp_path,
        combination_mode=combination_mode,
        timeout=timeout,
        min_substituted_sites=min_substituted_sites,
        max_substituted_sites=max_substituted_sites,
        exact_substituted_sites=exact_substituted_sites,
    )


def _write_iterate_config(tmp_path: Path, name: str, content: str) -> Path:
    config_path = tmp_path / name
    config_path.write_text(content)
    return config_path


def _build_direct_config(tmp_path: Path, **overrides) -> dict:
    kwargs = {
        "skeleton_files": ("a.gjf",),
        "skeleton_groups": ("[1]",),
        "skeleton_indices": (),
        "skeleton_labels": (),
        "substituent_files": ("Me.gjf",),
        "substituent_indices": (1,),
        "substituent_groups": ("[1]",),
        "substituent_labels": (),
        "path_base_dir": str(tmp_path),
    }
    kwargs.update(overrides)
    return build_iterate_direct_config(**kwargs)


def _write_overlapping_slot_config(
    tmp_path: Path,
    name: str = "overlapping_slots.yaml",
    *,
    shared_substituent: bool = False,
) -> Path:
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    water = INPUT_DIR / "water.xyz"
    if shared_substituent:
        substituents = f"""\
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [1, 2]
"""
    else:
        substituents = f"""\
  - file_path: "{water}"
    label: OH
    link_index: 1
    groups: [1]
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [2]
"""

    return _write_iterate_config(
        tmp_path,
        name,
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: overlap
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: [1, 2]
      - group: 2
        link_indices: [2, 3]
substituents:
{substituents}""",
    )


def _assignment_signature(combo) -> tuple[tuple[int, int, int], ...]:
    return tuple(
        sorted(
            (
                assignment.skeleton_link_index,
                assignment.substituent_idx,
                assignment.substituent_link_index,
            )
            for assignment in combo.assignments
        )
    )


def _capture_iterate_jobs(monkeypatch) -> list[IterateJob]:
    captured_jobs = []

    def fake_run(self, *args, **kwargs):
        captured_jobs.append(self)

    monkeypatch.setattr(IterateJob, "run", fake_run)
    return captured_jobs


def _minimal_iterate_report(
    max_substituted_sites: int | None,
    *,
    min_substituted_sites: int = 1,
    error: bool = False,
) -> IterateReport:
    return IterateReport(
        run_id="test",
        chemsmart_version="test",
        rdkit_version="test",
        started_at=datetime(2026, 1, 1, 0, 0, 0),
        finished_at=datetime(2026, 1, 1, 0, 0, 1),
        duration_seconds=1.0,
        working_directory=".",
        command_line="chemsmart run iterate yaml -f config.yaml",
        config_file="config.yaml",
        algorithm_name="etkdg",
        algorithm_options={},
        combination_mode="independent",
        min_substituted_sites=min_substituted_sites,
        max_substituted_sites=max_substituted_sites,
        extra_error_codes=[ERROR_CODE_INTERNAL] if error else [],
        exit_code_override=1 if error else None,
    )


def test_iterate_job_names_follow_config_stem(tmp_path: Path):
    """Config stem drives default Iterate job, output, and report names."""
    # [sterp 1] : Build settings from a config path whose stem contains a space.
    settings = IterateJobSettings(config_file=str(tmp_path / "my config.yaml"))

    # [sterp 2] : Instantiate the job and bind its report directory to tmp_path.
    job = IterateJob(settings=settings)
    job.folder = str(tmp_path)

    # [sterp 3] : Confirm default names use the sanitized configuration stem.
    assert job.label == "my_config_iterate"
    assert job.outputfile == "my_config_iterate.xyz"
    assert job.reportfile == str(tmp_path / "my_config_iterate.out")

    # [sterp 4] : Build a second job with an explicit output base path.
    custom_output = tmp_path / "custom"
    custom_job = IterateJob(settings=settings, outputfile=str(custom_output))

    # [sterp 5] : Confirm custom output naming does not change job/report stems.
    assert custom_job.label == "my_config_iterate"
    assert custom_job.outputfile == str(custom_output.with_suffix(".xyz"))
    assert custom_job.reportfile == str(tmp_path / "my_config_iterate.out")


def test_iterate_job_skips_complete_output_unless_rerun_requested(
    tmp_path: Path,
):
    """Complete output/report files skip the runner until rerun is forced."""
    # [sterp 1] : Create a job with an existing XYZ output and normal report marker.
    settings = IterateJobSettings(config_file=str(tmp_path / "complete.yaml"))
    job = IterateJob(settings=settings)
    job.folder = str(tmp_path)
    (tmp_path / job.outputfile).write_text("1\ncomplete\nH 0 0 0\n")
    Path(job.reportfile).write_text(
        "Structures written: 1\n"
        "Normal termination of CHEMSMART Iterate at 2026-01-01 00:00:00.\n"
    )

    class RecordingRunner:
        def __init__(self):
            self.calls = 0

        def run(self, iterate_job, progress_callback=None):
            self.calls += 1

            class Summary:
                exit_code = 0

            return Summary()

    runner = RecordingRunner()
    job.jobrunner = runner

    # [sterp 2] : Evaluate completion detection and run with skip_completed enabled.
    is_complete = job.is_complete()
    skipped_result = job.run()

    # [sterp 3] : Confirm the complete job is skipped without calling the runner.
    assert is_complete
    assert job.skip_completed
    assert skipped_result is None
    assert runner.calls == 0

    # [sterp 4] : Disable skip_completed and run the same job again.
    job.skip_completed = False
    summary = job.run()

    # [sterp 5] : Confirm forced rerun succeeds and invokes the runner once.
    assert summary.exit_code == 0
    assert runner.calls == 1


@pytest.mark.parametrize(
    ("config_name", "expected_name", "algorithm_args"),
    [
        pytest.param(
            "jlgo_generation.yaml",
            "jlgo_generation.xyz",
            ["jlgo"],
            id="jlgo",
        ),
        pytest.param(
            "etkdg_generation.yaml",
            "etkdg_generation.xyz",
            ["etkdg"],
            id="etkdg",
        ),
    ],
)
def test_iterate_cli_generation_matches_golden(
    config_name: str,
    expected_name: str,
    algorithm_args: list[str],
    tmp_path: Path,
):
    """Both algorithms reproduce their manually generated eight structures."""
    # [sterp 1] : Select the output stem for the parameterized algorithm fixture.
    output_base = tmp_path / Path(config_name).stem

    # [sterp 2] : Run the iterate YAML CLI in global mode with algorithm_args.
    result = CliRunner().invoke(
        run,
        [
            "--num-cores",
            "1",
            "iterate",
            "yaml",
            "-f",
            str(CONFIG_DIR / config_name),
            "-cm",
            "global",
            "-o",
            str(output_base),
            *algorithm_args,
        ],
        obj={},
    )

    # [sterp 3] : Require a clean CLI exit before reading generated XYZ output.
    assert result.exit_code == 0, result.output

    # [sterp 4] : Compare generated labels, atom order, and coordinates to golden XYZ.
    output_path = output_base.with_suffix(".xyz")
    actual = _read_xyz(output_path)
    expected = _read_xyz(EXPECTED_DIR / expected_name)
    assert set(actual) == GENERATION_LABELS
    _assert_structure_maps_equal(actual, expected)

    # [sterp 5] : Confirm the run report records eight successful combinations.
    report_path = tmp_path / f"{Path(config_name).stem}_iterate.out"
    report_text = report_path.read_text()
    assert "CHEMSMART ITERATE JOB REPORT" in report_text
    assert "Total combinations:      8" in report_text
    assert "Generated successfully:      8" in report_text
    assert "Number of processes:     1" in report_text
    assert "Normal termination of CHEMSMART Iterate" in report_text
    assert "Configuration SHA256" not in report_text


def test_iterate_direct_adapter_parses_flat_skeleton_group(tmp_path: Path):
    """Direct ``-skg [1,2,3]`` remains a link_index shorthand."""
    # [sterp 1] : Convert a single flat skeleton group through the direct adapter.
    config = _build_direct_config(
        tmp_path,
        skeleton_groups=("[1,2,3]",),
    )

    # [sterp 2] : Confirm the standard config stores link_index and raw/resolved paths.
    skeleton = config["skeletons"][0]
    assert skeleton["file_path_raw"] == "a.gjf"
    assert skeleton["file_path"] == str(tmp_path / "a.gjf")
    assert skeleton["link_index"] == [1, 2, 3]
    assert skeleton["slots"] is None


def test_iterate_direct_adapter_parses_nested_skeleton_groups(tmp_path: Path):
    """Direct ``-skg [[1,2],[3,4]]`` becomes explicit numbered slots."""
    # [sterp 1] : Convert two explicit skeleton slots through the direct adapter.
    config = _build_direct_config(
        tmp_path,
        skeleton_groups=("[[1,2],[3,4]]",),
        substituent_groups=("[1,2]",),
    )

    # [sterp 2] : Confirm groups are assigned globally and the shorthand is not used.
    skeleton = config["skeletons"][0]
    assert skeleton["link_index"] is None
    assert skeleton["slots"] == [
        {"group": 1, "link_indices": [1, 2]},
        {"group": 2, "link_indices": [3, 4]},
    ]


def test_iterate_direct_adapter_preserves_single_explicit_slot(tmp_path: Path):
    """Direct ``-skg [[1,2]]`` is one explicit slot, not link_index."""
    # [sterp 1] : Convert one nested skeleton group through the direct adapter.
    config = _build_direct_config(
        tmp_path,
        skeleton_groups=("[[1,2]]",),
    )

    # [sterp 2] : Confirm the explicit slot structure is retained.
    skeleton = config["skeletons"][0]
    assert skeleton["link_index"] is None
    assert skeleton["slots"] == [
        {"group": 1, "link_indices": [1, 2]},
    ]


def test_iterate_direct_adapter_assigns_global_groups_and_routes_substituents(
    tmp_path: Path,
):
    """Skeleton groups are global, contiguous, and substituents route by group."""
    # [sterp 1] : Mix explicit-slot and shorthand skeletons in one direct config.
    config = _build_direct_config(
        tmp_path,
        skeleton_files=("a.gjf", "b.gjf", "c.gjf"),
        skeleton_groups=("[[1,3],[5,7]]", "[2,4]", "[[6],[8]]"),
        substituent_files=("Me.gjf", "OH.gjf"),
        substituent_indices=(1, 1),
        substituent_groups=("[1,3]", "[4,5]"),
    )

    # [sterp 2] : Confirm global numbering spans all skeleton entries in order.
    skeletons = config["skeletons"]
    assert [slot["group"] for slot in skeletons[0]["slots"]] == [1, 2]
    assert skeletons[1]["link_index"] == [2, 4]
    assert [slot["group"] for slot in skeletons[2]["slots"]] == [4, 5]
    assert [sub["groups"] for sub in config["substituents"]] == [
        [1, 3],
        [4, 5],
    ]


def test_iterate_direct_adapter_optional_labels_and_indices(tmp_path: Path):
    """Optional labels/indices require full pairing and support none placeholders."""
    # [sterp 1] : Provide optional skeleton indices and labels for every entry.
    config = _build_direct_config(
        tmp_path,
        skeleton_files=("a.gjf", "b.gjf"),
        skeleton_groups=("[1]", "[2]"),
        skeleton_indices=("[1,2]", "none"),
        skeleton_labels=("core", "none"),
        substituent_files=("Me.gjf", "OH.gjf"),
        substituent_indices=(1, 1),
        substituent_groups=("[1]", "[2]"),
        substituent_labels=("Me", "none"),
    )

    # [sterp 2] : Confirm explicit values and default placeholders survive.
    assert [skel["skeleton_indices"] for skel in config["skeletons"]] == [
        [1, 2],
        None,
    ]
    assert [skel["label"] for skel in config["skeletons"]] == [
        "core",
        None,
    ]
    assert [sub["label"] for sub in config["substituents"]] == [
        "Me",
        None,
    ]


def test_iterate_direct_default_labels_match_yaml_runner_behavior(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Unset direct-input labels defer to runner defaults."""
    # [sterp 1] : Build a label-free direct config using real molecule files.
    config = _build_direct_config(
        tmp_path,
        skeleton_files=(str(INPUT_DIR / "benzene.xyz"),),
        skeleton_groups=("[1]",),
        substituent_files=(str(INPUT_DIR / "methane.xyz"),),
        substituent_indices=(1,),
        substituent_groups=("[1]",),
    )
    job = _build_job_from_standard_config(config, iterate_jobrunner, tmp_path)

    # [sterp 2] : Generate combinations and inspect the labels emitted by runner.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm default skeleton/substituent labels match YAML behavior.
    assert input_errors == []
    assert {combo.label for combo in combinations} == {
        "skeleton1_1substituent1"
    }


@pytest.mark.parametrize(
    "overrides",
    [
        pytest.param({"skeleton_files": ()}, id="missing-skeleton-file"),
        pytest.param({"skeleton_groups": ()}, id="missing-skeleton-group"),
        pytest.param({"substituent_files": ()}, id="missing-sub-file"),
        pytest.param(
            {"substituent_remove_branch_start": ("none", "2")},
            id="sub-branch-count",
        ),
        pytest.param(
            {"substituent_skip_cleanup": ("false", "true")},
            id="sub-cleanup-count",
        ),
        pytest.param({"substituent_indices": ()}, id="missing-sub-index"),
        pytest.param({"substituent_groups": ()}, id="missing-sub-group"),
        pytest.param(
            {"skeleton_files": ("a.gjf", "b.gjf")},
            id="skeleton-group-count",
        ),
        pytest.param(
            {
                "skeleton_files": ("a.gjf", "b.gjf"),
                "skeleton_groups": ("[1]", "[2]"),
                "skeleton_indices": ("[1]",),
            },
            id="skeleton-indices-count",
        ),
        pytest.param(
            {
                "skeleton_files": ("a.gjf", "b.gjf"),
                "skeleton_groups": ("[1]", "[2]"),
                "skeleton_labels": ("A",),
            },
            id="skeleton-label-count",
        ),
        pytest.param(
            {
                "substituent_files": ("Me.gjf", "OH.gjf"),
                "substituent_indices": (1, 1),
                "substituent_groups": ("[1]", "[1]"),
                "substituent_labels": ("Me",),
            },
            id="sub-label-count",
        ),
    ],
)
def test_iterate_direct_adapter_rejects_count_mismatches(
    overrides: dict,
    tmp_path: Path,
):
    """Multiple Click options are strictly paired and never silently zipped."""
    # [sterp 1] : Apply the count mismatch to the default direct config.
    with pytest.raises(click.UsageError):
        # [sterp 2] : Require a UsageError before any truncating zip can occur.
        _build_direct_config(tmp_path, **overrides)


@pytest.mark.parametrize(
    ("skeleton_groups", "message"),
    [
        pytest.param("not-a-list", "Python list literal", id="bad-literal"),
        pytest.param("1", "list literal", id="non-list"),
        pytest.param("[]", "empty list", id="empty-list"),
        pytest.param("[1,[2,3]]", "cannot mix", id="mixed-nesting"),
        pytest.param("[[1,[2]]]", "more than two levels", id="too-deep"),
        pytest.param("[True]", "positive integers", id="bool"),
        pytest.param("[0]", "invalid index <= 0", id="zero"),
        pytest.param("[-1]", "invalid index <= 0", id="negative"),
        pytest.param("[1.5]", "positive integers", id="float"),
        pytest.param("[1,1]", "Duplicate", id="duplicate-flat"),
        pytest.param("[[1,1]]", "duplicate", id="duplicate-slot"),
    ],
)
def test_iterate_direct_adapter_rejects_invalid_skeleton_groups(
    skeleton_groups: str,
    message: str,
    tmp_path: Path,
):
    """Direct list parsing rejects malformed or invalid sites."""
    # [sterp 1] : Feed the parameterized invalid -skg literal.
    with pytest.raises(click.BadParameter) as exc_info:
        _build_direct_config(tmp_path, skeleton_groups=(skeleton_groups,))

    # [sterp 2] : Confirm the parser reports the expected validation class.
    assert message in str(exc_info.value)


@pytest.mark.parametrize(
    ("substituent_groups", "message"),
    [
        pytest.param("[[1]]", "flat list", id="nested"),
        pytest.param("[True]", "positive integers", id="bool"),
        pytest.param("[0]", "positive integers", id="zero"),
        pytest.param("[-1]", "positive integers", id="negative"),
        pytest.param("[1.5]", "positive integers", id="float"),
        pytest.param("[2]", "does not reference", id="missing-group"),
    ],
)
def test_iterate_direct_adapter_rejects_invalid_substituent_groups(
    substituent_groups: str,
    message: str,
    tmp_path: Path,
):
    """Direct ``-subg`` accepts only existing positive-integer flat groups."""
    # [sterp 1] : Feed the parameterized invalid -subg literal.
    with pytest.raises(click.BadParameter) as exc_info:
        _build_direct_config(
            tmp_path, substituent_groups=(substituent_groups,)
        )

    # [sterp 2] : Confirm the substituent group rule is reported.
    assert message in str(exc_info.value)


def test_iterate_direct_multiple_options_preserve_order(monkeypatch):
    """Click multiple tuples are paired by their own preserved order."""
    # [sterp 1] : Capture the job created from interleaved direct options.
    captured_jobs = _capture_iterate_jobs(monkeypatch)

    # [sterp 2] : Invoke iterate direct with two skeletons and two substituents.
    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "direct",
            "--substituent-remove-branch-start",
            "2",
            "--substituent-remove-branch-start",
            "none",
            "--substituent-skip-cleanup",
            "false",
            "--substituent-skip-cleanup",
            "true",
            "-skf",
            "first.gjf",
            "-skg",
            "[1]",
            "-skf",
            "second.gjf",
            "-skg",
            "[2]",
            "-subf",
            "Me.gjf",
            "-subi",
            "1",
            "-subg",
            "[1]",
            "-subf",
            "OH.gjf",
            "-subi",
            "1",
            "-subg",
            "[2]",
        ],
        obj={},
    )

    # [sterp 3] : Confirm standard config order matches the CLI occurrence order.
    assert result.exit_code == 0, result.output
    assert len(captured_jobs) == 1
    settings = captured_jobs[0].settings
    assert [entry["file_path_raw"] for entry in settings.skeleton_list] == [
        "first.gjf",
        "second.gjf",
    ]
    assert [entry["file_path_raw"] for entry in settings.substituent_list] == [
        "Me.gjf",
        "OH.gjf",
    ]

    assert [e["remove_branch_start"] for e in settings.substituent_list] == [
        2,
        None,
    ]
    assert [e["skip_cleanup"] for e in settings.substituent_list] == [
        False,
        True,
    ]


@pytest.mark.parametrize(
    ("algorithm_args", "expected_name", "expected_options"),
    [
        pytest.param([], "etkdg", {"num_conformers": 10}, id="default-etkdg"),
        pytest.param(
            ["etkdg", "--num-conformers", "20", "--global"],
            "etkdg",
            {"num_conformers": 20, "use_global_optimization": True},
            id="explicit-etkdg",
        ),
        pytest.param(
            ["jlgo", "--max-starts", "3", "--slsqp-maxiter", "4"],
            "jlgo",
            {"max_starts": 3, "slsqp_maxiter": 4},
            id="explicit-jlgo",
        ),
        pytest.param(
            ["jlgo", "--quality-mode", "warn"],
            "jlgo",
            {"quality_mode": "warn"},
            id="jlgo-warn",
        ),
        pytest.param(
            ["jlgo", "--quality-mode", "off"],
            "jlgo",
            {"quality_mode": "off"},
            id="jlgo-off",
        ),
    ],
)
def test_iterate_direct_algorithm_selection_and_options(
    algorithm_args: list[str],
    expected_name: str,
    expected_options: dict,
    monkeypatch,
):
    """Direct input uses the same algorithm resolver as YAML input."""
    # [sterp 1] : Capture jobs for default, explicit ETKDG, and explicit JLGO.
    captured_jobs = _capture_iterate_jobs(monkeypatch)

    # [sterp 2] : Invoke iterate direct with the parameterized algorithm args.
    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "direct",
            "-skf",
            "core.gjf",
            "-skg",
            "[1]",
            "-subf",
            "Me.gjf",
            "-subi",
            "1",
            "-subg",
            "[1]",
            *algorithm_args,
        ],
        obj={},
    )

    # [sterp 3] : Confirm the resolved algorithm name and explicit overrides.
    assert result.exit_code == 0, result.output
    algorithm_config = captured_jobs[0].settings.algorithm_config
    assert algorithm_config.name == expected_name
    for key, value in expected_options.items():
        assert algorithm_config.options[key] == value


@pytest.mark.parametrize(
    ("help_args", "snippets"),
    [
        pytest.param(
            ["iterate", "--help"],
            ["yaml", "direct"],
            id="iterate",
        ),
        pytest.param(
            ["iterate", "direct", "--help"],
            ["--skeleton-groups", "--substituent-groups"],
            id="direct",
        ),
        pytest.param(
            ["iterate", "yaml", "etkdg", "--help"],
            [
                "RDKit ETKDGv3",
                "selects the final algorithm",
                "same algorithm",
                "other algorithm are discarded",
                "highest priority",
                "chemsmart run iterate yaml -f config.yaml etkdg --num-conformers 50",
                "chemsmart run iterate direct -skf core.gjf -skg '[1]' -subf Me.gjf -subi 1 -subg '[1]' etkdg --num-conformers 50",
                "--global",
            ],
            id="yaml-etkdg",
        ),
        pytest.param(
            ["iterate", "yaml", "jlgo", "--help"],
            [
                "Joint Lagrange",
                "selects the final algorithm",
                "same algorithm",
                "other algorithm are discarded",
                "highest priority",
                "chemsmart run iterate yaml -f config.yaml jlgo --max-starts 16",
                "chemsmart run iterate direct -skf core.gjf -skg '[1]' -subf Me.gjf -subi 1 -subg '[1]' jlgo --max-starts 16",
                "--max-starts",
            ],
            id="yaml-jlgo",
        ),
        pytest.param(
            ["iterate", "direct", "etkdg", "--help"],
            [
                "RDKit ETKDGv3",
                "selects the final algorithm",
                "same algorithm",
                "other algorithm are discarded",
                "highest priority",
                "chemsmart run iterate yaml -f config.yaml etkdg --num-conformers 50",
                "chemsmart run iterate direct -skf core.gjf -skg '[1]' -subf Me.gjf -subi 1 -subg '[1]' etkdg --num-conformers 50",
                "--global",
            ],
            id="direct-etkdg",
        ),
        pytest.param(
            ["iterate", "direct", "jlgo", "--help"],
            [
                "Joint Lagrange",
                "selects the final algorithm",
                "same algorithm",
                "other algorithm are discarded",
                "highest priority",
                "chemsmart run iterate yaml -f config.yaml jlgo --max-starts 16",
                "chemsmart run iterate direct -skf core.gjf -skg '[1]' -subf Me.gjf -subi 1 -subg '[1]' jlgo --max-starts 16",
                "--max-starts",
            ],
            id="direct-jlgo",
        ),
    ],
)
def test_iterate_help_paths(help_args: list[str], snippets: list[str]):
    """The input layer and shared algorithm subcommands expose useful help."""
    # [sterp 1] : Invoke the parameterized help path without molecule args.
    result = CliRunner().invoke(run, help_args, obj={})

    # [sterp 2] : Confirm help succeeds and keeps stable semantic snippets.
    assert result.exit_code == 0, result.output
    assert "Options:" in result.output
    for snippet in snippets:
        assert snippet in result.output
    assert "cdxml" not in result.output.lower()
    assert "{override_help}" not in result.output
    assert "chemsmart run iterate <input> [INPUT_OPTIONS]" not in result.output


def test_iterate_legacy_input_command_is_not_registered():
    """The renamed input layer no longer exposes the old command name."""
    result = CliRunner().invoke(run, ["iterate", "cli"], obj={})

    assert result.exit_code == 2
    assert "No such command 'cli'" in result.output


def test_iterate_cdxml_command_is_not_registered():
    """Iterate no longer exposes the removed CDXML input placeholder."""
    # [sterp 1] : Invoke the removed input command through the real run hierarchy.
    result = CliRunner().invoke(run, ["iterate", "cdxml"], obj={})

    # [sterp 2] : Confirm Click reports an unknown command, not the old placeholder.
    assert result.exit_code == 2
    assert "No such command 'cdxml'" in result.output
    assert "not implemented" not in result.output


@pytest.mark.parametrize("cleanup", [False, True])
def test_iterate_direct_and_equivalent_yaml_generate_same_combinations(
    iterate_jobrunner,
    monkeypatch,
    cleanup,
    tmp_path: Path,
):
    """Equivalent direct and YAML configs produce identical combinations."""
    # [sterp 1] : Build equivalent direct and YAML configs with real files.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    water = INPUT_DIR / "water.xyz"
    direct_config = _build_direct_config(
        tmp_path,
        skeleton_files=(str(benzene),),
        skeleton_groups=("[1,3]",),
        skeleton_labels=("benzene",),
        substituent_files=(str(methane), str(water)),
        substituent_indices=(1, 1),
        substituent_groups=("[1]", "[1]"),
        substituent_labels=("Me", "OH"),
        substituent_remove_branch_start=("2", "none") if cleanup else (),
        substituent_skip_cleanup=("false", "true") if cleanup else (),
    )
    yaml_path = _write_iterate_config(
        tmp_path,
        "equivalent.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: benzene
    link_index: [1, 3]
substituents:
  - file_path: "{methane}"
    label: Me
    remove_branch_start: {2 if cleanup else "null"}
    link_index: 1
    groups: [1]
  - file_path: "{water}"
    label: OH
    skip_cleanup: {str(cleanup).lower()}
    link_index: 1
    groups: [1]
""",
    )

    # [sterp 2] : Generate combinations through the same runner path.
    direct_job = _build_job_from_standard_config(
        direct_config, iterate_jobrunner, tmp_path, combination_mode="global"
    )
    yaml_job = _build_job_from_config_path(
        yaml_path, iterate_jobrunner, tmp_path, combination_mode="global"
    )
    direct_pool, direct_combinations, direct_errors, _ = (
        iterate_jobrunner._generate_combinations(direct_job)
    )
    yaml_pool, yaml_combinations, yaml_errors, _ = (
        iterate_jobrunner._generate_combinations(yaml_job)
    )

    # [sterp 3] : Confirm standard data and combination identities are identical.
    assert direct_errors == []
    assert yaml_errors == []
    assert direct_job.settings.skeleton_list == yaml_job.settings.skeleton_list
    assert (
        direct_job.settings.substituent_list
        == yaml_job.settings.substituent_list
    )
    assert {_assignment_signature(combo) for combo in direct_combinations} == {
        _assignment_signature(combo) for combo in yaml_combinations
    }
    assert {combo.label for combo in direct_combinations} == {
        combo.label for combo in yaml_combinations
    }

    def check_analyzer(config, skeleton, substituents):
        from types import SimpleNamespace

        sub, _, sub_link = substituents[0]
        assert sub_link == 1
        expected = (
            4 if sub.chemical_symbols[0] == "C" else (3 if cleanup else 2)
        )
        assert len(sub) == expected
        assert len(skeleton) == 11
        return SimpleNamespace(run=lambda: skeleton)

    runner_module = importlib.import_module("chemsmart.jobs.iterate.runner")
    monkeypatch.setattr(runner_module, "build_analyzer", check_analyzer)
    for pool, combinations in [
        (direct_pool, direct_combinations),
        (yaml_pool, yaml_combinations),
    ]:
        for combo in combinations:
            if len(combo.assignments) == 1:
                result = runner_module._run_combination_task(combo, pool, 1)
                assert (
                    result.execution_status == "SUCCESS"
                ), result.error_message


@pytest.mark.parametrize(
    ("combination_mode", "expected_labels"),
    [
        pytest.param(
            "global",
            {
                "overlap_1Me",
                "overlap_2Me",
                "overlap_3Me",
                "overlap_1Me_2Me",
                "overlap_1Me_3Me",
                "overlap_2Me_3Me",
                "overlap_1Me_2Me_3Me",
            },
            id="global",
        ),
        pytest.param(
            "independent",
            {
                "overlap_1Me",
                "overlap_2Me",
                "overlap_1Me_2Me",
                "overlap_3Me",
                "overlap_2Me_3Me",
            },
            id="independent",
        ),
    ],
)
def test_iterate_direct_yaml_overlapping_slots_parity(
    combination_mode: str,
    expected_labels: set[str],
    iterate_jobrunner,
    tmp_path: Path,
):
    """Direct overlapping slots match YAML config and combinations."""
    # [sterp 1] : Build equivalent overlapping-slot inputs with one shared substituent.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    direct_config = _build_direct_config(
        tmp_path,
        skeleton_files=(str(benzene),),
        skeleton_groups=("[[1,2],[2,3]]",),
        skeleton_labels=("overlap",),
        substituent_files=(str(methane),),
        substituent_indices=(1,),
        substituent_groups=("[1,2]",),
        substituent_labels=("Me",),
    )
    yaml_path = _write_iterate_config(
        tmp_path,
        "overlap_equivalent.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: overlap
    slots:
      - group: 1
        link_indices: [1, 2]
      - group: 2
        link_indices: [2, 3]
substituents:
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [1, 2]
""",
    )
    yaml_config = validate_yaml_config(
        yaml.safe_load(yaml_path.read_text()), str(yaml_path)
    )

    # [sterp 2] : Confirm direct and YAML normalize to the same standard data.
    assert direct_config["skeletons"] == yaml_config["skeletons"]
    assert direct_config["substituents"] == yaml_config["substituents"]

    # [sterp 3] : Generate combinations in the parameterized mode for both inputs.
    direct_job = _build_job_from_standard_config(
        direct_config,
        iterate_jobrunner,
        tmp_path,
        combination_mode=combination_mode,
    )
    yaml_job = _build_job_from_standard_config(
        yaml_config,
        iterate_jobrunner,
        tmp_path,
        combination_mode=combination_mode,
    )
    _, direct_combinations, direct_errors, _ = (
        iterate_jobrunner._generate_combinations(direct_job)
    )
    _, yaml_combinations, yaml_errors, _ = (
        iterate_jobrunner._generate_combinations(yaml_job)
    )

    # [sterp 4] : Confirm overlap behavior and same-substituent dedup match YAML.
    assert direct_errors == []
    assert yaml_errors == []
    assert {combo.label for combo in direct_combinations} == expected_labels
    assert {combo.label for combo in yaml_combinations} == expected_labels
    assert {_assignment_signature(combo) for combo in direct_combinations} == {
        _assignment_signature(combo) for combo in yaml_combinations
    }


def test_iterate_validator_normalizes_absent_algorithm(tmp_path: Path):
    """The shared validator accepts missing algorithm blocks as None."""
    # [sterp 1] : Validate a minimal standard config without an algorithm block.
    config = validate_iterate_config(
        {
            "skeletons": [{"file_path": "core.xyz", "link_index": [1]}],
            "substituents": [
                {"file_path": "Me.xyz", "link_index": [1], "groups": [1]}
            ],
        },
        param_hint="config",
        path_base_dir=str(tmp_path),
    )

    # [sterp 2] : Confirm the normalized algorithm entry is explicitly absent.
    assert config["algorithm"] is None


def test_iterate_validator_normalizes_algorithm_block(tmp_path: Path):
    """The shared validator keeps YAML/CLI algorithm block validation common."""
    # [sterp 1] : Validate a config with a legal ETKDG algorithm block.
    config = validate_iterate_config(
        {
            "algorithm": {
                "name": "etkdg",
                "options": {"num_conformers": 5},
            },
            "skeletons": [{"file_path": "core.xyz", "link_index": [1]}],
            "substituents": [
                {"file_path": "Me.xyz", "link_index": [1], "groups": [1]}
            ],
        },
        param_hint="config",
        path_base_dir=str(tmp_path),
    )

    # [sterp 2] : Confirm algorithm name aliases/options are validated and retained.
    assert config["algorithm"] == {
        "name": "etkdg",
        "options": {"num_conformers": 5},
    }


@pytest.mark.parametrize(
    ("algorithm", "message"),
    [
        pytest.param({"name": "missing"}, "Unknown algorithm", id="name"),
        pytest.param(
            {"name": "etkdg", "options": {"num_conformers": True}},
            "Invalid value",
            id="option-bool",
        ),
    ],
)
def test_iterate_validator_rejects_invalid_algorithm_block(
    algorithm: dict,
    message: str,
    tmp_path: Path,
):
    """Invalid algorithm blocks are rejected by the shared validator."""
    # [sterp 1] : Validate a minimal config with the parameterized bad algorithm.
    with pytest.raises(click.BadParameter) as exc_info:
        validate_iterate_config(
            {
                "algorithm": algorithm,
                "skeletons": [{"file_path": "core.xyz", "link_index": [1]}],
                "substituents": [
                    {
                        "file_path": "Me.xyz",
                        "link_index": [1],
                        "groups": [1],
                    }
                ],
            },
            param_hint="config",
            path_base_dir=str(tmp_path),
        )

    # [sterp 2] : Confirm the shared algorithm validator reports the bad block.
    assert message in str(exc_info.value)


def test_iterate_sub_reconstructs_direct_multiple_options(
    tmp_path: Path,
    monkeypatch,
):
    """``sub --test`` reconstructs repeated iterate direct options rerunnably."""
    # [sterp 1] : Generate a scheduler run script from repeated direct options.
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(
        entry_point,
        [
            "sub",
            "--server",
            "PBS",
            "--num-cores",
            "4",
            "--test",
            "iterate",
            "direct",
            "-skf",
            "a.gjf",
            "-skg",
            "[1]",
            "-skf",
            "b.gjf",
            "-skg",
            "[[2]]",
            "-subf",
            "Me.gjf",
            "-subi",
            "1",
            "-subg",
            "[1]",
            "-subf",
            "OH.gjf",
            "-subi",
            "1",
            "-subg",
            "[2]",
            "etkdg",
            "--num-conformers",
            "3",
        ],
        obj={},
    )

    # [sterp 2] : Parse the generated Python run script's reconstructed CLI args.
    assert result.exit_code == 0, result.output
    run_script = tmp_path / "chemsmart_run_iterate_iterate_iterate.py"
    assert run_script.exists()
    reconstructed_args = extract_run_script_cli_args(run_script)

    # [sterp 3] : Confirm repeated values and algorithm args survive reconstruction.
    iterate_index = reconstructed_args.index("iterate")
    assert reconstructed_args[iterate_index + 1] == "direct"
    assert "cli" not in reconstructed_args
    assert [
        reconstructed_args[idx + 1]
        for idx, value in enumerate(reconstructed_args)
        if value == "--skeleton-file"
    ] == ["a.gjf", "b.gjf"]
    assert [
        reconstructed_args[idx + 1]
        for idx, value in enumerate(reconstructed_args)
        if value == "--skeleton-groups"
    ] == ["[1]", "[[2]]"]
    assert [
        reconstructed_args[idx + 1]
        for idx, value in enumerate(reconstructed_args)
        if value == "--substituent-file"
    ] == ["Me.gjf", "OH.gjf"]
    assert [
        reconstructed_args[idx + 1]
        for idx, value in enumerate(reconstructed_args)
        if value == "--substituent-groups"
    ] == ["[1]", "[2]"]
    assert (
        reconstructed_args[reconstructed_args.index("--num-conformers") + 1]
        == "3"
    )

    # [sterp 4] : Reparse the reconstructed run args to prove they build the same pairs.
    captured_jobs = _capture_iterate_jobs(monkeypatch)
    rerun = CliRunner().invoke(run, reconstructed_args, obj={})
    assert rerun.exit_code == 0, rerun.output
    settings = captured_jobs[0].settings
    assert [entry["file_path_raw"] for entry in settings.skeleton_list] == [
        "a.gjf",
        "b.gjf",
    ]
    assert settings.skeleton_list[1]["slots"] == [
        {"group": 2, "link_indices": [2]}
    ]


def test_iterate_timeout_is_reported(iterate_jobrunner, tmp_path: Path):
    """A worker exceeding its limit becomes a timed-out combination."""
    # [sterp 1] : Build a one-combination job with a near-zero worker timeout.
    job = _build_job(
        "single_generation.yaml",
        iterate_jobrunner,
        tmp_path,
        timeout=1e-9,
    )

    # [sterp 2] : Run the job and capture the IterateExecutionError summary.
    with pytest.raises(IterateExecutionError) as exc_info:
        job.run()
    summary = exc_info.value.summary

    # [sterp 3] : Confirm the only combination timed out and no structure was written.
    assert summary.total == 1
    assert summary.succeeded == 0
    assert summary.failed == 0
    assert summary.timed_out == 1
    assert summary.structures_written == 0
    assert summary.output_paths == []
    assert summary.error_codes == [ERROR_CODE_TIMEOUT]
    assert summary.exit_code == 1
    assert summary.summary_path is not None
    assert Path(summary.summary_path).exists()


def test_iterate_template_matches_golden(tmp_path: Path):
    """The generated YAML template remains identical to its golden copy."""
    # [sterp 1] : Generate the Iterate YAML template into a temporary path.
    generated_path = Path(generate_yaml_template(str(tmp_path / "template")))
    generated_text = generated_path.read_text()

    # [sterp 2] : Compare the emitted template text and parse key defaults.
    assert generated_text.strip() == TEMPLATE_GOLDEN.read_text().strip()
    parsed = yaml.safe_load(generated_text)
    assert parsed["algorithm"]["name"] == "etkdg"
    assert len(parsed["skeletons"]) == 1
    assert len(parsed["substituents"]) == 1


def test_iterate_template_generation_is_rejected_under_sub(tmp_path: Path):
    """The real CLI hierarchy must not run template utilities under ``sub``."""
    # [sterp 1] : Choose an output path that must not be created by sub mode.
    output_path = tmp_path / "should_not_be_written.yaml"

    # [sterp 2] : Invoke template generation through the scheduler-facing command.
    result = CliRunner().invoke(
        entry_point,
        [
            "sub",
            "iterate",
            "yaml",
            "--generate-template",
            str(output_path),
        ],
        obj={},
    )

    # [sterp 3] : Confirm Click rejects the local utility and leaves no file behind.
    assert result.exit_code == 2
    assert "local utility" in result.output
    assert not output_path.exists()


@pytest.mark.parametrize(
    ("server_name", "resource_directive"),
    [
        (
            "PBS",
            "#PBS -l select=1:ncpus=4:mpiprocs=4:mem=375G",
        ),
        (
            "SLURM",
            "#SBATCH --nodes=1 --ntasks-per-node=4 --mem=375G",
        ),
    ],
)
def test_iterate_sub_test_writes_rerunnable_python_native_scripts(
    tmp_path: Path,
    monkeypatch,
    server_name: str,
    resource_directive: str,
):
    """``sub --test`` reconstructs Iterate and writes rerunnable scripts."""
    # [sterp 1] : Set the temporary working directory and select the Iterate config.
    monkeypatch.chdir(tmp_path)
    config_path = CONFIG_DIR / "etkdg_generation.yaml"

    # [sterp 2] : Generate scripts for iterate YAML with CLI max-site options.
    result = CliRunner().invoke(
        entry_point,
        [
            "sub",
            "--server",
            server_name,
            "--num-cores",
            "4",
            "--test",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
            "-maxs",
            "2",
            "etkdg",
            "--num-conformers",
            "3",
        ],
        obj={},
    )

    # [sterp 3] : Confirm script generation succeeded for the selected scheduler.
    assert result.exit_code == 0, result.output

    execution_name = "iterate_etkdg_generation_iterate"
    run_script = tmp_path / f"chemsmart_run_{execution_name}.py"
    submit_script = tmp_path / f"chemsmart_sub_{execution_name}.sh"
    assert run_script.exists()
    assert submit_script.exists()

    # [sterp 4] : Parse the generated Python run script's reconstructed CLI args.
    run_contents = run_script.read_text(encoding="utf-8")
    reconstructed_args = extract_run_script_cli_args(run_script)

    # [sterp 5] : Verify scheduler, resource, max-site, and algorithm arguments.
    assert reconstructed_args[reconstructed_args.index("--server") + 1] == (
        server_name
    )
    assert (
        reconstructed_args[reconstructed_args.index("--num-cores") + 1] == "4"
    )
    assert "--skip-completed" in reconstructed_args
    max_sites_index = reconstructed_args.index("--max-substituted-sites")
    assert reconstructed_args[max_sites_index + 1] == "2"
    assert "--min-substituted-sites" not in reconstructed_args
    assert "--exact-substituted-sites" not in reconstructed_args
    assert (
        reconstructed_args[reconstructed_args.index("--num-conformers") + 1]
        == "3"
    )
    assert "sub" not in reconstructed_args
    assert (
        reconstructed_args.index("iterate")
        < reconstructed_args.index("yaml")
        < max_sites_index
        < reconstructed_args.index("etkdg")
    )
    assert "os.environ['OMP_NUM_THREADS'] = '1'" in run_contents

    # [sterp 6] : Verify the submit script matches main's submitter contract.
    submit_contents = submit_script.read_text(encoding="utf-8")
    assert resource_directive in submit_contents
    assert "conda activate" not in submit_contents
    assert_uses_submitting_python(submit_script)
    assert f"./{run_script.name} &" in submit_contents
    assert 'wait "$!"' in submit_contents

    # [sterp 7] : Invoke ``run`` directly without ``prog_name`` (as RunScript
    # does when executed via ``python ./chemsmart_run_*.py``) so Click sets
    # ``info_name`` from ``sys.argv[0]``, and confirm the ``.out`` report
    # still records ``chemsmart run`` with all run-level and iterate args.
    monkeypatch.setattr(sys, "argv", [str(run_script)])
    run(reconstructed_args, standalone_mode=False)

    report_path = tmp_path / "etkdg_generation_iterate.out"
    assert report_path.exists()
    command_line = next(
        line
        for line in report_path.read_text(encoding="utf-8").splitlines()
        if line.strip().startswith("Command:")
    )
    assert "chemsmart run" in command_line
    assert f"--server {server_name}" in command_line
    assert "--num-cores 4" in command_line
    assert "iterate yaml" in command_line
    assert "--max-substituted-sites 2" in command_line
    assert "etkdg --num-conformers 3" in command_line
    assert run_script.name not in command_line


def test_iterate_run_command_line_preserves_max_tasks_flag(monkeypatch):
    """``run -M 2`` reconstructs ``--max-tasks 2`` cleanly."""
    config_path = CONFIG_DIR / "etkdg_generation.yaml"
    captured_jobs = _capture_iterate_jobs(monkeypatch)
    result = CliRunner().invoke(
        run,
        [
            "-M",
            "2",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
        ],
        obj={},
    )
    assert result.exit_code == 0, result.output
    assert len(captured_jobs) == 1
    cmd = captured_jobs[0].command_line
    assert "chemsmart run" in cmd
    assert "--max-tasks 2" in cmd
    assert "--array-concurrency" not in cmd


def test_iterate_sub_test_exact_omits_unset_min_and_max(
    tmp_path: Path,
    monkeypatch,
):
    """``sub --test`` with ``-es 3`` does not emit unset min/max options."""
    monkeypatch.chdir(tmp_path)
    config_path = CONFIG_DIR / "etkdg_generation.yaml"

    result = CliRunner().invoke(
        entry_point,
        [
            "sub",
            "--server",
            "SLURM",
            "--num-cores",
            "2",
            "--test",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
            "-es",
            "3",
        ],
        obj={},
    )
    assert result.exit_code == 0, result.output

    run_script = tmp_path / "chemsmart_run_iterate_etkdg_generation_iterate.py"
    reconstructed_args = extract_run_script_cli_args(run_script)

    exact_idx = reconstructed_args.index("--exact-substituted-sites")
    assert reconstructed_args[exact_idx + 1] == "3"
    assert "--min-substituted-sites" not in reconstructed_args
    assert "--max-substituted-sites" not in reconstructed_args

    # Re-invoking `chemsmart run` with reconstructed args must succeed.
    captured_jobs = _capture_iterate_jobs(monkeypatch)
    rerun = CliRunner().invoke(run, reconstructed_args, obj={})
    assert rerun.exit_code == 0, rerun.output
    assert len(captured_jobs) == 1
    assert captured_jobs[0].settings.min_substituted_sites == 3
    assert captured_jobs[0].settings.max_substituted_sites == 3


def test_iterate_sub_test_min_and_zero_max_reconstructs_cleanly(
    tmp_path: Path,
    monkeypatch,
):
    """``sub --test`` with ``-mins 2 -maxs 0`` preserves both options."""
    monkeypatch.chdir(tmp_path)
    config_path = CONFIG_DIR / "etkdg_generation.yaml"

    result = CliRunner().invoke(
        entry_point,
        [
            "sub",
            "--server",
            "SLURM",
            "--num-cores",
            "2",
            "--test",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
            "-mins",
            "2",
            "-maxs",
            "0",
        ],
        obj={},
    )
    assert result.exit_code == 0, result.output

    run_script = tmp_path / "chemsmart_run_iterate_etkdg_generation_iterate.py"
    reconstructed_args = extract_run_script_cli_args(run_script)

    min_idx = reconstructed_args.index("--min-substituted-sites")
    max_idx = reconstructed_args.index("--max-substituted-sites")
    assert reconstructed_args[min_idx + 1] == "2"
    assert reconstructed_args[max_idx + 1] == "0"
    assert "--exact-substituted-sites" not in reconstructed_args

    captured_jobs = _capture_iterate_jobs(monkeypatch)
    rerun = CliRunner().invoke(run, reconstructed_args, obj={})
    assert rerun.exit_code == 0, rerun.output
    assert len(captured_jobs) == 1
    assert captured_jobs[0].settings.min_substituted_sites == 2
    assert captured_jobs[0].settings.max_substituted_sites is None


def test_iterate_cli_rejects_link_outside_skeleton_indices(tmp_path: Path):
    """A declared link atom must belong to the retained skeleton atoms."""
    # [sterp 1] : Write YAML where link_index 7 is outside skeleton_indices 1-6.
    config_path = tmp_path / "invalid_link.yaml"
    config_text = """\
skeletons:
  - file_path: skeleton.xyz
    label: skeleton
    link_index: 7
    skeleton_indices: 1-6
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1]
"""
    config_path.write_text(config_text)

    # [sterp 2] : Invoke iterate YAML validation through the CLI entrypoint.
    result = CliRunner().invoke(
        run, ["iterate", "yaml", "-f", str(config_path)], obj={}
    )

    # [sterp 3] : Confirm Click reports the missing skeleton_indices membership.
    assert result.exit_code == 2
    assert "Invalid value" in result.output
    assert (
        "link_index [7] is not included in 'skeleton_indices'" in result.output
    )


@pytest.mark.parametrize(
    ("content", "message"),
    [
        pytest.param(
            """\
skeletons:
  - label: skeleton
    link_index: 1
substituents: []
""",
            "Missing required field 'file_path'",
            id="missing-file-path",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: unsafe/label
    link_index: 1
substituents: []
""",
            "Contains invalid characters",
            id="unsafe-label",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: skeleton
    link_index: 1
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1,2
    groups: [1]
""",
            "Multiple values found in 'link_index'",
            id="multiple-substituent-links",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: duplicate
    link_index: 1
  - file_path: skeleton2.xyz
    label: duplicate
    link_index: 1
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1,2]
""",
            "duplicate label 'duplicate'",
            id="duplicate-label",
        ),
    ],
)
def test_iterate_cli_rejects_invalid_config(
    content: str,
    message: str,
    tmp_path: Path,
):
    """Malformed YAML configs fail validation before molecule loading."""
    # [sterp 1] : Write the parameterized malformed YAML configuration.
    config_path = tmp_path / "invalid.yaml"
    config_path.write_text(content)

    # [sterp 2] : Invoke iterate YAML with the invalid config path.
    result = CliRunner().invoke(
        run, ["iterate", "yaml", "-f", str(config_path)], obj={}
    )

    # [sterp 3] : Confirm Click reports the expected validation message.
    assert result.exit_code == 2
    assert "Invalid value" in result.output
    assert message in result.output


@pytest.mark.parametrize("field", ["link_index", "skeleton_indices"])
def test_iterate_runner_rejects_out_of_bounds_indices(
    field: str,
    iterate_jobrunner,
):
    """Runtime validation rejects indices beyond the loaded molecule size."""
    # [sterp 1] : Replace the parameterized atom-index field with out-of-bounds 99.
    config = {
        "file_path": str(INPUT_DIR / "benzene.xyz"),
        "file_path_raw": "benzene.xyz",
        "label": "benzene",
        "link_index": [1],
        "skeleton_indices": [1, 2, 3, 4, 5, 6],
    }
    config[field] = [99]
    errors = []

    # [sterp 2] : Load the skeleton through runner-side atom-count validation.
    molecule, label = iterate_jobrunner._load_molecule(
        config, "skeleton", 0, errors
    )

    # [sterp 3] : Confirm the molecule is skipped and the field is reported.
    assert molecule is None
    assert label == "benzene"
    assert len(errors) == 1
    assert errors[0]["error_type"] == "IndexError"
    assert field in errors[0]["error_message"]


def test_iterate_cli_rejects_missing_config_file(tmp_path: Path):
    """A missing YAML file is a CLI usage/configuration error."""
    # [sterp 1] : Point the CLI at a YAML path that does not exist.
    missing_path = tmp_path / "missing.yaml"

    # [sterp 2] : Invoke iterate YAML with the missing -f path.
    result = CliRunner().invoke(
        run, ["iterate", "yaml", "-f", str(missing_path)], obj={}
    )

    # [sterp 3] : Confirm Click returns a usage error mentioning the missing file.
    assert result.exit_code == 2
    assert "does not exist" in result.output


@pytest.mark.parametrize(
    ("option_args", "expected_min", "expected_max"),
    [
        pytest.param(["-maxs", "2"], 1, 2, id="max-short"),
        pytest.param(
            ["--max-substituted-sites", "2"],
            1,
            2,
            id="max-long",
        ),
        pytest.param([], 1, None, id="unset"),
        pytest.param(["-maxs", "0"], 1, None, id="max-zero"),
        pytest.param(["-maxs", "2", "jlgo"], 1, 2, id="max-before-algorithm"),
        pytest.param(["-mins", "2"], 2, None, id="min-short"),
        pytest.param(
            ["--min-substituted-sites", "3"],
            3,
            None,
            id="min-long",
        ),
        pytest.param(["-mins", "2", "-maxs", "3"], 2, 3, id="min-and-max"),
        pytest.param(["-mins", "2", "-maxs", "2"], 2, 2, id="min-eq-max"),
        pytest.param(["-mins", "2", "-maxs", "0"], 2, None, id="min-max-zero"),
        pytest.param(["-es", "3"], 3, 3, id="exact-short"),
        pytest.param(
            ["--exact-substituted-sites", "2"],
            2,
            2,
            id="exact-long",
        ),
        pytest.param(["-es", "2", "jlgo"], 2, 2, id="exact-before-algorithm"),
    ],
)
def test_iterate_cli_max_substituted_sites_option(
    option_args: list[str],
    expected_min: int,
    expected_max: int | None,
    monkeypatch,
):
    """The YAML input command forwards substituted-site bound options."""
    captured_jobs = _capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "yaml",
            "-f",
            str(CONFIG_DIR / "combination_traversal.yaml"),
            *option_args,
        ],
        obj={},
    )

    assert result.exit_code == 0, result.output
    assert len(captured_jobs) == 1
    assert captured_jobs[0].settings.min_substituted_sites == expected_min
    assert captured_jobs[0].settings.max_substituted_sites == expected_max


@pytest.mark.parametrize(
    ("option_args", "expected_min", "expected_max"),
    [
        pytest.param(["-mins", "2"], 2, None, id="min-only"),
        pytest.param(["-maxs", "2"], 1, 2, id="max-only"),
        pytest.param(["-mins", "2", "-maxs", "0"], 2, None, id="min-max-zero"),
        pytest.param(["-mins", "2", "-maxs", "3"], 2, 3, id="min-max-range"),
        pytest.param(["-es", "3"], 3, 3, id="exact"),
        pytest.param(["-es", "2", "jlgo"], 2, 2, id="exact-before-algorithm"),
    ],
)
def test_iterate_direct_cli_substituted_sites_options(
    option_args: list[str],
    expected_min: int,
    expected_max: int | None,
    monkeypatch,
):
    """The direct input command forwards min/max/exact site options."""
    captured_jobs = _capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "direct",
            "-skf",
            str(INPUT_DIR / "benzene.xyz"),
            "-skg",
            "[1,3,5]",
            "-subf",
            str(INPUT_DIR / "methane.xyz"),
            "-subi",
            "1",
            "-subg",
            "[1]",
            *option_args,
        ],
        obj={},
    )

    assert result.exit_code == 0, result.output
    assert len(captured_jobs) == 1
    assert captured_jobs[0].settings.min_substituted_sites == expected_min
    assert captured_jobs[0].settings.max_substituted_sites == expected_max


@pytest.mark.parametrize(
    "option_args",
    [
        pytest.param(["-ms", "2"], id="legacy-ms-removed"),
        pytest.param(["-maxs", "-1"], id="max-negative"),
        pytest.param(["-maxs", "1.5"], id="max-float"),
        pytest.param(["-maxs", "abc"], id="max-nonnumeric"),
        pytest.param(["-maxs"], id="max-missing-short-value"),
        pytest.param(["-mins", "0"], id="min-zero"),
        pytest.param(["-mins", "-1"], id="min-negative"),
        pytest.param(["-mins", "1.5"], id="min-float"),
        pytest.param(["-mins", "abc"], id="min-nonnumeric"),
        pytest.param(["-es", "0"], id="exact-zero"),
        pytest.param(["-es", "-1"], id="exact-negative"),
        pytest.param(["-es", "1.5"], id="exact-float"),
        pytest.param(["-es", "abc"], id="exact-nonnumeric"),
        pytest.param(["-es", "3", "-mins", "1"], id="exact-with-min"),
        pytest.param(["-es", "3", "-maxs", "0"], id="exact-with-max-zero"),
        pytest.param(["-es", "3", "-maxs", "3"], id="exact-with-max"),
        pytest.param(
            ["-es", "2", "-mins", "2", "-maxs", "2"],
            id="exact-with-both",
        ),
        pytest.param(["-mins", "3", "-maxs", "2"], id="min-gt-max"),
    ],
)
def test_iterate_cli_rejects_invalid_max_substituted_sites(
    option_args: list[str],
    monkeypatch,
):
    """Invalid substituted-site bounds fail as Click usage errors."""
    captured_jobs = _capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "yaml",
            "-f",
            str(CONFIG_DIR / "combination_traversal.yaml"),
            *option_args,
        ],
        obj={},
    )

    assert result.exit_code == 2
    assert "Error:" in result.output
    assert captured_jobs == []


@pytest.mark.parametrize(
    "option_args",
    [
        pytest.param(["-mins", "0"], id="min-zero"),
        pytest.param(["-es", "0"], id="exact-zero"),
        pytest.param(["-es", "3", "-maxs", "0"], id="exact-with-max-zero"),
        pytest.param(["-es", "3", "-mins", "1"], id="exact-with-min"),
        pytest.param(["-mins", "3", "-maxs", "2"], id="min-gt-max"),
    ],
)
def test_iterate_direct_cli_rejects_invalid_substituted_sites(
    option_args: list[str],
    monkeypatch,
):
    """Direct CLI enforces the same substituted-site usage validation."""
    captured_jobs = _capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "direct",
            "-skf",
            str(INPUT_DIR / "benzene.xyz"),
            "-skg",
            "[1,3,5]",
            "-subf",
            str(INPUT_DIR / "methane.xyz"),
            "-subi",
            "1",
            "-subg",
            "[1]",
            *option_args,
        ],
        obj={},
    )

    assert result.exit_code == 2
    assert "Error:" in result.output
    assert captured_jobs == []


def test_iterate_cli_missing_molecule_file_is_input_error(tmp_path: Path):
    """Absent molecule files are recorded as an input error.

    The config is structurally valid, so validation passes, but every declared
    molecule file is missing.  No structure can be produced, so the run is an
    error termination recorded with ``ITR-INPUT-001`` in the run report.
    Iterate propagates its internal completion status to the CLI process so a
    scheduler can distinguish this failure from a successful calculation.
    """
    # [sterp 1] : Write a structurally valid config whose molecule files are absent.
    config_path = tmp_path / "missing_molecule.yaml"
    config_text = """\
skeletons:
  - file_path: does_not_exist.xyz
    label: skeleton
    link_index: 1
substituents:
  - file_path: also_missing.xyz
    label: Me
    link_index: 1
    groups: [1]
"""
    config_path.write_text(config_text)
    output_base = tmp_path / "missing_out"

    # [sterp 2] : Run iterate YAML with a merged-output base path.
    result = CliRunner().invoke(
        run,
        [
            "--num-cores",
            "1",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
            "-o",
            str(output_base),
        ],
        obj={},
    )

    # [sterp 3] : Confirm the run fails as an Iterate input error.
    assert result.exit_code == 1
    assert isinstance(result.exception, IterateExecutionError)
    # Nothing was generated, so the merged output file is never created.
    assert not output_base.with_suffix(".xyz").exists()
    # The best-effort report records the input error and error termination.
    report_path = tmp_path / "missing_molecule_iterate.out"
    assert report_path.exists()
    report_text = report_path.read_text()

    # [sterp 4] : Confirm the report carries the input-error code and termination.
    assert ERROR_CODE_INPUT in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text


def test_iterate_cli_partial_failure_retains_successes(tmp_path: Path):
    """A partial input failure keeps the successful structure and report.

    One substituent loads and is placed while a second substituent's file is
    missing. The report records an error termination with ``ITR-INPUT-001``,
    while the structure that did generate is retained in the merged output.
    """
    # [sterp 1] : Write YAML with one loadable substituent and one missing file.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    missing = tmp_path / "missing.xyz"
    config_path = tmp_path / "partial_failure.yaml"
    config_path.write_text(
        "skeletons:\n"
        f'  - file_path: "{benzene}"\n'
        "    label: benzene\n"
        '    skeleton_indices: "1-6"\n'
        "    slots:\n"
        "      - group: 1\n"
        "        link_indices: 1\n"
        "substituents:\n"
        f'  - file_path: "{methane}"\n'
        "    label: Me\n"
        "    link_index: 1\n"
        "    groups: [1]\n"
        f'  - file_path: "{missing}"\n'
        "    label: Bad\n"
        "    link_index: 1\n"
        "    groups: [1]\n"
    )
    output_base = tmp_path / "partial_out"

    # [sterp 2] : Run iterate YAML so the good substituent can still generate output.
    result = CliRunner().invoke(
        run,
        [
            "--num-cores",
            "1",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
            "-o",
            str(output_base),
        ],
        obj={},
    )

    # [sterp 3] : Confirm the CLI reports an input-error termination.
    assert result.exit_code == 1
    assert isinstance(result.exception, IterateExecutionError)
    # The single loadable substituent still produced and retained its output.
    output_path = output_base.with_suffix(".xyz")
    assert output_path.exists()
    assert set(_read_xyz(output_path)) == {"benzene_1Me"}
    report_text = (tmp_path / "partial_failure_iterate.out").read_text()

    # [sterp 4] : Confirm the report preserves the partial success error code.
    assert ERROR_CODE_INPUT in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text


def test_iterate_three_site_combination_traversal(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Global mode expands two substituents across three sites as 6/12/8 combos."""
    # [sterp 1] : Build the three-site traversal fixture in global mode.
    job = _build_job(
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )

    # [sterp 2] : Generate all global combinations without running geometry.
    _, combinations, input_errors, attachment_sites = (
        iterate_jobrunner._generate_combinations(job)
    )
    labels = [combination.label for combination in combinations]

    # [sterp 3] : Build the expected non-empty Cartesian-product label set.
    expected_labels = set()
    for choices in product((None, "Me", "OH"), repeat=3):
        assignments = [
            f"{site}{choice}"
            for site, choice in zip((1, 3, 5), choices)
            if choice is not None
        ]
        if assignments:
            expected_labels.add("_".join(["benzene", *assignments]))

    # [sterp 4] : Confirm counts, unique labels, and assignment-depth distribution.
    assert input_errors == []
    assert attachment_sites == 3
    assert len(combinations) == 26
    assert len(labels) == len(set(labels))
    assert set(labels) == expected_labels
    assert Counter(len(combo.assignments) for combo in combinations) == {
        1: 6,
        2: 12,
        3: 8,
    }


@pytest.mark.parametrize(
    ("kwargs", "expected_min", "expected_max"),
    [
        pytest.param({}, 1, None, id="defaults"),
        pytest.param({"max_substituted_sites": None}, 1, None, id="max-none"),
        pytest.param({"max_substituted_sites": 0}, 1, None, id="max-zero"),
        pytest.param({"max_substituted_sites": 2}, 1, 2, id="max-positive"),
        pytest.param({"min_substituted_sites": 2}, 2, None, id="min-only"),
        pytest.param(
            {"min_substituted_sites": 2, "max_substituted_sites": 0},
            2,
            None,
            id="min-with-zero-max",
        ),
        pytest.param(
            {"min_substituted_sites": 2, "max_substituted_sites": 3},
            2,
            3,
            id="min-and-max",
        ),
        pytest.param(
            {"min_substituted_sites": 2, "max_substituted_sites": 2},
            2,
            2,
            id="min-equals-max",
        ),
        pytest.param(
            {"exact_substituted_sites": 3},
            3,
            3,
            id="exact-resolves-canonically",
        ),
    ],
)
def test_iterate_settings_normalizes_max_substituted_sites(
    kwargs: dict,
    expected_min: int,
    expected_max: int | None,
):
    """Substituted-site bounds normalize to canonical (min, max) values."""
    settings = IterateJobSettings(**kwargs)

    assert settings.min_substituted_sites == expected_min
    assert settings.max_substituted_sites == expected_max


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        pytest.param(
            {"max_substituted_sites": -1},
            "max_substituted_sites",
            id="max-negative",
        ),
        pytest.param(
            {"max_substituted_sites": 1.0},
            "max_substituted_sites",
            id="max-float",
        ),
        pytest.param(
            {"max_substituted_sites": "1"},
            "max_substituted_sites",
            id="max-string",
        ),
        pytest.param(
            {"max_substituted_sites": True},
            "max_substituted_sites",
            id="max-true-bool",
        ),
        pytest.param(
            {"max_substituted_sites": False},
            "max_substituted_sites",
            id="max-false-bool",
        ),
        pytest.param(
            {"min_substituted_sites": 0},
            "min_substituted_sites",
            id="min-zero",
        ),
        pytest.param(
            {"min_substituted_sites": -1},
            "min_substituted_sites",
            id="min-negative",
        ),
        pytest.param(
            {"min_substituted_sites": 1.0},
            "min_substituted_sites",
            id="min-float",
        ),
        pytest.param(
            {"min_substituted_sites": "2"},
            "min_substituted_sites",
            id="min-string",
        ),
        pytest.param(
            {"min_substituted_sites": True},
            "min_substituted_sites",
            id="min-true-bool",
        ),
        pytest.param(
            {"min_substituted_sites": False},
            "min_substituted_sites",
            id="min-false-bool",
        ),
        pytest.param(
            {"exact_substituted_sites": 0},
            "exact_substituted_sites",
            id="exact-zero",
        ),
        pytest.param(
            {"exact_substituted_sites": -1},
            "exact_substituted_sites",
            id="exact-negative",
        ),
        pytest.param(
            {"exact_substituted_sites": 1.5},
            "exact_substituted_sites",
            id="exact-float",
        ),
        pytest.param(
            {"exact_substituted_sites": "2"},
            "exact_substituted_sites",
            id="exact-string",
        ),
        pytest.param(
            {"exact_substituted_sites": True},
            "exact_substituted_sites",
            id="exact-true-bool",
        ),
        pytest.param(
            {"exact_substituted_sites": False},
            "exact_substituted_sites",
            id="exact-false-bool",
        ),
        pytest.param(
            {"exact_substituted_sites": 3, "min_substituted_sites": 1},
            "exact_substituted_sites",
            id="exact-with-min",
        ),
        pytest.param(
            {"exact_substituted_sites": 3, "max_substituted_sites": 0},
            "exact_substituted_sites",
            id="exact-with-max-zero",
        ),
        pytest.param(
            {"exact_substituted_sites": 3, "max_substituted_sites": 3},
            "exact_substituted_sites",
            id="exact-with-max",
        ),
        pytest.param(
            {"min_substituted_sites": 3, "max_substituted_sites": 2},
            "min_substituted_sites",
            id="min-gt-max",
        ),
    ],
)
def test_iterate_settings_rejects_invalid_max_substituted_sites(
    kwargs: dict,
    match: str,
):
    """Invalid min/max/exact settings and conflicting combinations fail."""
    with pytest.raises(ValueError, match=match):
        IterateJobSettings(**kwargs)


def test_iterate_settings_copy_preserves_max_substituted_sites():
    """Copying settings preserves resolved min and max substituted sites."""
    limited = IterateJobSettings(
        min_substituted_sites=2, max_substituted_sites=3
    )
    unlimited = IterateJobSettings(
        min_substituted_sites=2, max_substituted_sites=0
    )
    exact = IterateJobSettings(exact_substituted_sites=3)

    limited_copy = limited.copy()
    unlimited_copy = unlimited.copy()
    exact_copy = exact.copy()

    assert limited_copy.min_substituted_sites == 2
    assert limited_copy.max_substituted_sites == 3
    assert unlimited_copy.min_substituted_sites == 2
    assert unlimited_copy.max_substituted_sites is None
    assert exact_copy.min_substituted_sites == 3
    assert exact_copy.max_substituted_sites == 3


def test_iterate_independent_max_substituted_sites_limits_current_group(
    iterate_jobrunner,
    tmp_path: Path,
):
    """A three-position slot is pruned to singles and doubles at K=2."""
    # [sterp 1] : Build independent-mode jobs with unlimited and K=2 traversal.
    unlimited_job = _build_job(
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
    )
    limited_job = _build_job(
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
        max_substituted_sites=2,
    )

    # [sterp 2] : Generate the three-position group combinations for both limits.
    _, unlimited, unlimited_errors, _ = (
        iterate_jobrunner._generate_combinations(unlimited_job)
    )
    _, limited, limited_errors, _ = iterate_jobrunner._generate_combinations(
        limited_job
    )

    # [sterp 3] : Confirm K=2 removes triples while preserving singles and doubles.
    assert unlimited_errors == []
    assert limited_errors == []
    assert len(unlimited) == 26
    assert len(limited) == 18
    assert Counter(len(combo.assignments) for combo in limited) == {
        1: 6,
        2: 12,
    }
    assert {_assignment_signature(combo) for combo in limited} == {
        _assignment_signature(combo)
        for combo in unlimited
        if len(combo.assignments) <= 2
    }


def test_iterate_global_max_substituted_sites_spans_groups(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Global max-site limit counts assignments across separate slot groups."""
    # [sterp 1] : Write a three-group skeleton where each group has one site.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "three_group_global.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: tri
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: 1
      - group: 2
        link_indices: 3
      - group: 3
        link_indices: 5
substituents:
  - file_path: "{methane}"
    label: Me1
    link_index: 1
    groups: [1]
  - file_path: "{methane}"
    label: Me2
    link_index: 1
    groups: [2]
  - file_path: "{methane}"
    label: Me3
    link_index: 1
    groups: [3]
""",
    )
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
        max_substituted_sites=2,
    )

    # [sterp 2] : Generate global combinations with max_substituted_sites=2.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm no combination exceeds two assignments across groups.
    assert input_errors == []
    assert len(combinations) == 6
    assert all(len(combo.assignments) <= 2 for combo in combinations)
    assert any(
        {assignment.skeleton_link_index for assignment in combo.assignments}
        == {1, 3}
        for combo in combinations
    )


def test_iterate_max_substituted_sites_is_per_skeleton(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Max-site pruning is evaluated separately for each skeleton entry."""
    # [sterp 1] : Write a two-site skeleton and a three-site skeleton in one config.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    water = INPUT_DIR / "water.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "multi_skeleton_limit.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: two_sites
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: "1,3"
  - file_path: "{benzene}"
    label: three_sites
    skeleton_indices: "1-6"
    slots:
      - group: 2
        link_indices: "1,3,5"
substituents:
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [1]
  - file_path: "{water}"
    label: OH
    link_index: 1
    groups: [2]
""",
    )
    unlimited_job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )
    limited_job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
        max_substituted_sites=2,
    )

    # [sterp 2] : Generate unlimited and K=2 global combinations for both skeletons.
    _, unlimited, unlimited_errors, _ = (
        iterate_jobrunner._generate_combinations(unlimited_job)
    )
    _, limited, limited_errors, _ = iterate_jobrunner._generate_combinations(
        limited_job
    )

    # [sterp 3] : Confirm only the three-site skeleton loses its triple assignment.
    assert unlimited_errors == []
    assert limited_errors == []
    assert Counter(combo.skeleton_label for combo in unlimited) == {
        "two_sites": 3,
        "three_sites": 7,
    }
    assert Counter(combo.skeleton_label for combo in limited) == {
        "two_sites": 3,
        "three_sites": 6,
    }
    assert all(len(combo.assignments) <= 2 for combo in limited)


def test_iterate_multi_link_index_forms_one_implicit_group(
    iterate_jobrunner,
    tmp_path: Path,
):
    """A multi-value link_index acts as one implicit group in both modes."""
    # [sterp 1] : Write a shorthand three-site skeleton with Me/OH in group 1.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    water = INPUT_DIR / "water.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "link_index_implicit_group.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: shorthand
    skeleton_indices: "1-6"
    link_index: "1,3,5"
substituents:
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [1]
  - file_path: "{water}"
    label: OH
    link_index: 1
    groups: [1]
""",
    )
    combinations_by_case = {}

    # [sterp 2] : Generate unlimited, independent-limited, and global-limited sets.
    for case, mode, limit in (
        ("unlimited", "independent", None),
        ("independent-limited", "independent", 2),
        ("global-limited", "global", 2),
    ):
        job = _build_job_from_config_path(
            config_path,
            iterate_jobrunner,
            tmp_path,
            combination_mode=mode,
            max_substituted_sites=limit,
        )
        _, combinations, input_errors, _ = (
            iterate_jobrunner._generate_combinations(job)
        )
        # [sterp 3] : Confirm each traversal variant loads without input errors.
        assert input_errors == []
        combinations_by_case[case] = combinations

    # [sterp 4] : Confirm unlimited traversal covers singles, doubles, and triples.
    unlimited = combinations_by_case["unlimited"]
    assert len(unlimited) == 26
    assert Counter(len(combo.assignments) for combo in unlimited) == {
        1: 6,
        2: 12,
        3: 8,
    }
    labels = {combo.label for combo in unlimited}
    assert {
        "shorthand_1Me",
        "shorthand_3OH",
        "shorthand_1Me_3OH",
        "shorthand_1OH_5Me",
        "shorthand_1Me_3OH_5Me",
    }.issubset(labels)

    # [sterp 5] : Confirm K=2 gives the same signatures in independent and global modes.
    limited_by_mode = {
        case: combinations_by_case[case]
        for case in ("independent-limited", "global-limited")
    }
    for limited in limited_by_mode.values():
        assert len(limited) == 18
        assert Counter(len(combo.assignments) for combo in limited) == {
            1: 6,
            2: 12,
        }
    assert {
        _assignment_signature(combo)
        for combo in limited_by_mode["independent-limited"]
    } == {
        _assignment_signature(combo)
        for combo in limited_by_mode["global-limited"]
    }


def test_iterate_multi_link_index_uses_one_implicit_group_number(
    iterate_jobrunner,
    tmp_path: Path,
):
    """A multi-link shorthand skeleton consumes one global group number."""
    # [sterp 1] : Write two skeletons where the first has three shorthand sites.
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    water = INPUT_DIR / "water.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "link_index_group_numbering.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: first
    skeleton_indices: "1-6"
    link_index: "1,3,5"
  - file_path: "{benzene}"
    label: second
    skeleton_indices: "1-6"
    link_index: 1
substituents:
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [1]
  - file_path: "{water}"
    label: OH
    link_index: 1
    groups: [2]
""",
    )
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )

    # [sterp 2] : Generate global combinations to observe group assignment.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm group 1 belongs to first and group 2 to second skeleton.
    assert input_errors == []
    assert {combo.label for combo in combinations} == {
        "first_1Me",
        "first_3Me",
        "first_5Me",
        "first_1Me_3Me",
        "first_1Me_5Me",
        "first_3Me_5Me",
        "first_1Me_3Me_5Me",
        "second_1OH",
    }


@pytest.mark.parametrize(
    "key_name",
    [
        "min_substituted_sites",
        "max_substituted_sites",
        "exact_substituted_sites",
    ],
)
@pytest.mark.parametrize(
    ("template", "message"),
    [
        pytest.param(
            """\
{key}: 2
skeletons: []
substituents: []
""",
            "Unknown top-level key",
            id="top-level",
        ),
        pytest.param(
            """\
algorithm:
  name: etkdg
  {key}: 2
skeletons: []
substituents: []
""",
            "Unknown key(s) in 'algorithm' block",
            id="algorithm",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: skel
    link_index: 1
    {key}: 2
substituents: []
""",
            "Unknown key(s) in skeleton entry",
            id="skeleton",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: skel
    link_index: 1
substituents:
  - file_path: sub.xyz
    label: sub
    link_index: 1
    groups: [1]
    {key}: 2
""",
            "Unknown key(s) in substituent entry",
            id="substituent",
        ),
    ],
)
def test_iterate_yaml_rejects_max_substituted_sites_key(
    key_name: str,
    template: str,
    message: str,
    tmp_path: Path,
):
    """YAML rejects min/max/exact substituted-site keys at every level."""
    config_path = tmp_path / "bad.yaml"
    content = template.format(key=key_name)

    with pytest.raises(click.BadParameter) as exc_info:
        validate_yaml_config(yaml.safe_load(content), str(config_path))

    assert message in str(exc_info.value)
    assert key_name in str(exc_info.value)


def test_bounded_assignment_products_pruning_and_deterministic_order():
    """Bounded product matches filtered product order and prunes dead paths."""

    class _CountingChoices(list):
        def __init__(self, items):
            super().__init__(items)
            self.visits = 0

        def __iter__(self):
            self.visits += 1
            return super().__iter__()

    choices = [
        [
            None,
            IterateAssignment(0, "A", 1, pos),
            IterateAssignment(1, "B", 1, pos),
        ]
        for pos in (1, 3, 5, 7)
    ]

    for min_s in (1, 2, 3, 4, 5):
        for max_s in (None, 1, 2, 3, 4):
            if max_s is not None and min_s > max_s:
                expected = []
            else:
                expected = [
                    [a for a in combo if a is not None]
                    for combo in product(*choices)
                    if min_s <= sum(1 for a in combo if a is not None)
                    and (
                        max_s is None
                        or sum(1 for a in combo if a is not None) <= max_s
                    )
                ]
            actual = list(
                IterateJobRunner._bounded_assignment_products(
                    choices,
                    min_substituted_sites=min_s,
                    max_substituted_sites=max_s,
                )
            )
            assert actual == expected

    # Verify zero unreachable branches are visited for (n=4, min=3, max=3).
    # Each choice list is scanned once to precompute fillable positions, then
    # visited once per reachable prefix:
    # pos 0: 1, pos 1: 2, pos 2: 3, pos 3: 4 (vs 1, 2, 4, 8 unpruned).
    counting = [
        _CountingChoices([None, IterateAssignment(0, "A", 1, pos)])
        for pos in (1, 2, 3, 4)
    ]
    exact_3 = list(
        IterateJobRunner._bounded_assignment_products(
            counting,
            min_substituted_sites=3,
            max_substituted_sites=3,
        )
    )
    assert len(exact_3) == 4
    assert [c.visits - 1 for c in counting] == [1, 2, 3, 4]

    # Same check for (n=4, min=1, max=1): over-limit fills pruned.
    counting_max1 = [
        _CountingChoices([None, IterateAssignment(0, "A", 1, pos)])
        for pos in (1, 2, 3, 4)
    ]
    exact_1 = list(
        IterateJobRunner._bounded_assignment_products(
            counting_max1,
            min_substituted_sites=1,
            max_substituted_sites=1,
        )
    )
    assert len(exact_1) == 4
    assert [c.visits - 1 for c in counting_max1] == [1, 2, 3, 4]

    # Large site count with tight lower/upper bounds prunes exponentially.
    big_choices = [
        [None, IterateAssignment(0, "A", 1, i)] for i in range(1, 31)
    ]
    exact_29 = list(
        IterateJobRunner._bounded_assignment_products(
            big_choices,
            min_substituted_sites=29,
            max_substituted_sites=29,
        )
    )
    assert len(exact_29) == 30
    assert all(len(item) == 29 for item in exact_29)


def test_iterate_skips_skeleton_and_slot_below_min_while_continuing(
    iterate_jobrunner,
    tmp_path: Path,
    caplog,
):
    """Skeletons and slots with fewer sites than min are skipped cleanly."""
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    water = INPUT_DIR / "water.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "partial_skip.yaml",
        f"""\
skeletons:
  - file_path: "{benzene}"
    label: too_small_skel
    skeleton_indices: "1-6"
    link_index: "1"
  - file_path: "{benzene}"
    label: mixed_slots
    skeleton_indices: "1-6"
    slots:
      - group: 2
        link_indices: "1"
      - group: 3
        link_indices: "1,3,5"
substituents:
  - file_path: "{methane}"
    label: Me
    link_index: 1
    groups: [1, 2, 3]
  - file_path: "{water}"
    label: OH
    link_index: 1
    groups: [3]
""",
    )
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
        min_substituted_sites=2,
        max_substituted_sites=2,
    )

    with caplog.at_level(logging.WARNING):
        _, combinations, input_errors, _ = (
            iterate_jobrunner._generate_combinations(job)
        )

    assert input_errors == []
    assert len(combinations) == 12
    assert all(combo.skeleton_label == "mixed_slots" for combo in combinations)
    assert all(len(combo.assignments) == 2 for combo in combinations)
    warning_text = "\n".join(caplog.messages)
    assert "too_small_skel" in warning_text
    assert "mixed_slots" in warning_text
    assert "group 2" in warning_text


def test_iterate_zero_combinations_writes_normal_report(
    iterate_jobrunner,
    tmp_path: Path,
    caplog,
):
    """0 remaining combinations logs a warning and writes a normal report."""
    job = _build_job(
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=4,
    )
    job.folder = str(tmp_path)

    with caplog.at_level(logging.WARNING):
        summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 0
    assert summary.total == 0
    assert summary.structures_written == 0
    assert summary.error_codes == []
    assert summary.output_paths == []
    assert not Path(job.outputfile).exists()
    assert summary.summary_path is not None
    report_text = Path(summary.summary_path).read_text()
    assert "Minimum substituted sites: 4" in report_text
    assert "Maximum substituted sites: unlimited" in report_text
    assert "Total combinations:      0" in report_text
    assert "Structures written:      0" in report_text
    assert "Normal termination of CHEMSMART Iterate" in report_text
    assert any(
        "No valid combinations" in message for message in caplog.messages
    )
    assert job.is_complete() is True


def test_iterate_zero_combinations_rerun_removes_stale_merged_xyz(
    iterate_jobrunner,
    tmp_path: Path,
    caplog,
):
    """Clean 0-combination merged rerun removes stale XYZ and logs warning."""
    benzene = INPUT_DIR / "benzene.xyz"
    methane = INPUT_DIR / "methane.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "stale_cleanup.yaml",
        f"""\
algorithm:
  name: etkdg
  options:
    use_global_optimization: false
    num_conformers: 1
    random_seed: 42
    max_iterations: 2000
    use_random_coordinates: true
    enforce_chirality: false
    force_field: none

skeletons:
  - file_path: "{benzene}"
    label: "benzene"
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: "1"

substituents:
  - file_path: "{methane}"
    label: "Me"
    link_index: 1
    groups: [1]
""",
    )

    first_job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=1,
    )
    first_job.folder = str(tmp_path)
    first_summary = first_job.run()
    assert first_summary is not None
    assert first_summary.exit_code == 0
    assert first_summary.structures_written == 1
    assert Path(first_job.outputfile).exists()
    assert first_job.is_complete() is True

    rerun_job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=4,
    )
    rerun_job.folder = str(tmp_path)
    assert rerun_job.outputfile == first_job.outputfile
    assert rerun_job.reportfile == first_job.reportfile
    assert rerun_job.is_complete() is False

    with caplog.at_level(logging.WARNING):
        rerun_summary = rerun_job.run()

    assert rerun_summary is not None
    assert rerun_summary.exit_code == 0
    assert rerun_summary.total == 0
    assert rerun_summary.structures_written == 0
    assert rerun_summary.error_codes == []
    assert rerun_summary.output_paths == []
    assert not Path(rerun_job.outputfile).exists()
    assert any(
        "Removed stale merged output file" in message
        for message in caplog.messages
    )
    assert rerun_summary.summary_path is not None
    report_text = Path(rerun_summary.summary_path).read_text()
    assert "Minimum substituted sites: 4" in report_text
    assert "Total combinations:      0" in report_text
    assert "Structures written:      0" in report_text
    assert "Normal termination of CHEMSMART Iterate" in report_text
    assert rerun_job.is_complete() is True


def test_iterate_zero_combinations_input_error_preserves_stale_merged_xyz(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Input-error 0-combination runs preserve pre-existing merged XYZ."""
    missing = tmp_path / "missing.xyz"
    methane = INPUT_DIR / "methane.xyz"
    config_path = _write_iterate_config(
        tmp_path,
        "missing_skeleton_rerun.yaml",
        f"""\
skeletons:
  - file_path: "{missing}"
    label: "missing_skel"
    slots:
      - group: 1
        link_indices: "1"

substituents:
  - file_path: "{methane}"
    label: "Me"
    link_index: 1
    groups: [1]
""",
    )
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
    )
    job.folder = str(tmp_path)
    stale_xyz = Path(job.outputfile)
    stale_content = "stale merged xyz content\n"
    stale_xyz.write_text(stale_content)

    summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 1
    assert summary.total == 0
    assert summary.input_error_count > 0
    assert ERROR_CODE_INPUT in summary.error_codes
    assert stale_xyz.exists()
    assert stale_xyz.read_text() == stale_content
    assert job.is_complete() is False


def test_iterate_zero_combinations_separate_outputs_preserves_existing_xyz(
    iterate_jobrunner,
    tmp_path: Path,
    caplog,
):
    """Separate-output 0-combination runs do not delete existing XYZ files."""
    output_dir = tmp_path / "separate_outputs"
    output_dir.mkdir()
    existing_xyz = output_dir / "benzene_1Me.xyz"
    existing_content = "existing separate xyz content\n"
    existing_xyz.write_text(existing_content)

    job = _build_job(
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=4,
    )
    job.folder = str(tmp_path)
    job.separate_outputs = True
    job.output_directory = str(output_dir)

    with caplog.at_level(logging.WARNING):
        summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 0
    assert summary.total == 0
    assert summary.structures_written == 0
    assert existing_xyz.exists()
    assert existing_xyz.read_text() == existing_content
    assert not any(
        "Removed stale merged output file" in message
        for message in caplog.messages
    )
    assert job.is_complete() is True


def test_iterate_zero_combinations_stale_remove_oserror_writes_error_report(
    iterate_jobrunner,
    tmp_path: Path,
    monkeypatch,
):
    """OSError during stale XYZ removal writes an abnormal error report."""
    job = _build_job(
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=4,
    )
    job.folder = str(tmp_path)
    stale_xyz = Path(job.outputfile)
    stale_xyz.write_text("stale merged xyz content\n")

    real_remove = os.remove

    def fail_remove(path):
        if os.path.abspath(path) == os.path.abspath(job.outputfile):
            raise PermissionError("cannot remove stale merged output")
        return real_remove(path)

    monkeypatch.setattr(os, "remove", fail_remove)

    writer = IterateOutputWriter(job)
    with pytest.raises(PermissionError, match="cannot remove stale merged"):
        writer.remove_stale_merged_output()

    summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 1
    assert ERROR_CODE_INTERNAL in summary.error_codes
    assert stale_xyz.exists()
    assert summary.summary_path is not None
    report_text = Path(summary.summary_path).read_text()
    assert "cannot remove stale merged output" in report_text
    assert ERROR_CODE_INTERNAL in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text
    assert job.is_complete() is False


def test_iterate_independent_and_global_combination_modes(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Global mode adds the cross-group structure to independent results."""
    # [sterp 1] : Prepare a label map for independent and global mode outputs.
    labels_by_mode = {}

    # [sterp 2] : Generate combinations for each mode from the two-slot fixture.
    for mode in ("independent", "global"):
        job = _build_job(
            "combination_modes.yaml",
            iterate_jobrunner,
            tmp_path,
            combination_mode=mode,
        )
        _, combinations, input_errors, _ = (
            iterate_jobrunner._generate_combinations(job)
        )
        # [sterp 3] : Confirm each mode loads cleanly before comparing labels.
        assert input_errors == []
        labels_by_mode[mode] = {combo.label for combo in combinations}

    # [sterp 4] : Confirm only global mode includes the cross-slot assignment.
    assert labels_by_mode["independent"] == {
        "benzene_1Me",
        "benzene_3OH",
    }
    assert labels_by_mode["global"] == {
        "benzene_1Me",
        "benzene_3OH",
        "benzene_1Me_3OH",
    }


def test_iterate_yaml_accepts_slot_link_indices_shared_across_groups(
    tmp_path: Path,
):
    """YAML validation accepts slots whose groups share skeleton position 2."""
    # [sterp 1] : Write overlapping slots [1, 2] and [2, 3] for two groups.
    config_path = _write_overlapping_slot_config(tmp_path)

    # [sterp 2] : Validate the YAML without rejecting the shared physical site.
    config = validate_yaml_config(
        yaml.safe_load(config_path.read_text()), str(config_path)
    )

    slots = config["skeletons"][0]["slots"]

    # [sterp 3] : Confirm both slots retain their original link-index lists.
    assert [slot["link_indices"] for slot in slots] == [[1, 2], [2, 3]]


def test_iterate_global_overlapping_slots_use_physical_positions_once(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Global mode merges overlapping slot candidates by physical link index."""
    # [sterp 1] : Build the overlap fixture in global mode with shared site 2.
    config_path = _write_overlapping_slot_config(tmp_path)
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )

    # [sterp 2] : Generate global position choices across both slot groups.
    _, combinations, input_errors, attachment_sites = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Collect candidates per physical site and reject duplicate occupancy.
    candidates_by_site = {}
    for combo in combinations:
        site_indices = [
            assignment.skeleton_link_index for assignment in combo.assignments
        ]
        assert len(site_indices) == len(set(site_indices))
        for assignment in combo.assignments:
            candidates_by_site.setdefault(
                assignment.skeleton_link_index, set()
            ).add(assignment.substituent_label)

    # [sterp 4] : Confirm 11 non-empty combinations and merged site-2 candidates.
    assert input_errors == []
    assert attachment_sites == 3
    assert len(combinations) == 11
    assert candidates_by_site == {
        1: {"OH"},
        2: {"OH", "Me"},
        3: {"Me"},
    }
    assert {combo.label for combo in combinations} == {
        "overlap_1OH",
        "overlap_2OH",
        "overlap_2Me",
        "overlap_3Me",
        "overlap_1OH_2OH",
        "overlap_1OH_2Me",
        "overlap_1OH_3Me",
        "overlap_2OH_3Me",
        "overlap_2Me_3Me",
        "overlap_1OH_2OH_3Me",
        "overlap_1OH_2Me_3Me",
    }


def test_iterate_independent_overlapping_slots_expand_by_group(
    iterate_jobrunner,
    tmp_path: Path,
):
    """Independent mode expands each overlapping slot group separately."""
    # [sterp 1] : Build the overlap fixture in independent combination mode.
    config_path = _write_overlapping_slot_config(tmp_path)
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
    )

    # [sterp 2] : Generate combinations as the union of per-group expansions.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm OH-only and Me-only group products are not cross-combined.
    assert input_errors == []
    assert {combo.label for combo in combinations} == {
        "overlap_1OH",
        "overlap_2OH",
        "overlap_1OH_2OH",
        "overlap_2Me",
        "overlap_3Me",
        "overlap_2Me_3Me",
    }


@pytest.mark.parametrize(
    ("combination_mode", "expected_labels", "expected_signatures"),
    [
        pytest.param(
            "global",
            {
                "overlap_1Me",
                "overlap_2Me",
                "overlap_3Me",
                "overlap_1Me_2Me",
                "overlap_1Me_3Me",
                "overlap_2Me_3Me",
                "overlap_1Me_2Me_3Me",
            },
            {
                ((1, 0, 1),),
                ((2, 0, 1),),
                ((3, 0, 1),),
                ((1, 0, 1), (2, 0, 1)),
                ((1, 0, 1), (3, 0, 1)),
                ((2, 0, 1), (3, 0, 1)),
                ((1, 0, 1), (2, 0, 1), (3, 0, 1)),
            },
            id="global",
        ),
        pytest.param(
            "independent",
            {
                "overlap_1Me",
                "overlap_2Me",
                "overlap_1Me_2Me",
                "overlap_3Me",
                "overlap_2Me_3Me",
            },
            {
                ((1, 0, 1),),
                ((2, 0, 1),),
                ((1, 0, 1), (2, 0, 1)),
                ((3, 0, 1),),
                ((2, 0, 1), (3, 0, 1)),
            },
            id="independent",
        ),
    ],
)
def test_iterate_overlapping_groups_dedupe_same_substituent_at_same_site(
    combination_mode: str,
    expected_labels: set[str],
    expected_signatures: set[tuple[tuple[int, int, int], ...]],
    iterate_jobrunner,
    tmp_path: Path,
):
    """Verify identity-based deduplication across overlapping substituent groups."""
    # [sterp 1] : Build overlap YAML where the same Me substituent belongs to both groups.
    config_path = _write_overlapping_slot_config(
        tmp_path,
        f"same_substituent_{combination_mode}.yaml",
        shared_substituent=True,
    )
    job = _build_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode=combination_mode,
    )

    # [sterp 2] : Generate combinations in the parameterized traversal mode.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )
    labels = [combo.label for combo in combinations]

    # [sterp 3] : Confirm duplicate labels and structured assignments are deduped.
    assert input_errors == []
    assert len(labels) == len(set(labels))
    assert set(labels) == expected_labels
    assert {_assignment_signature(combo) for combo in combinations} == (
        expected_signatures
    )


@pytest.mark.parametrize(
    ("content", "expected_field", "expected_message"),
    [
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: duplicate_slot
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: [1, 1]
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1]
""",
            "link_indices",
            "contains duplicate value(s) [1]",
            id="duplicate-slot-index",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: scalar_bool
    link_index: true
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1]
""",
            "link_index",
            "must contain only positive integers (1-based)",
            id="scalar-bool-index",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: slot_bool
    slots:
      - group: 1
        link_indices: [true, 2]
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1]
""",
            "link_indices",
            "must contain only positive integers (1-based)",
            id="list-bool-index",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: scalar_float
    link_index: 1.5
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1]
""",
            "link_index",
            "must contain only positive integers (1-based)",
            id="scalar-float-index",
        ),
        pytest.param(
            """\
skeletons:
  - file_path: skeleton.xyz
    label: mixed_list
    slots:
      - group: 1
        link_indices: [1, "2"]
substituents:
  - file_path: substituent.xyz
    label: Me
    link_index: 1
    groups: [1]
""",
            "link_indices",
            "must contain only positive integers (1-based)",
            id="mixed-list-index",
        ),
    ],
)
def test_iterate_yaml_rejects_invalid_atom_indices(
    content: str,
    expected_field: str,
    expected_message: str,
    tmp_path: Path,
):
    """YAML atom-index validation rejects duplicate or non-strict-int entries."""
    # [sterp 1] : Use the parameterized duplicate, bool, float, or mixed-list index.
    config_path = tmp_path / "invalid_index.yaml"

    # [sterp 2] : Validate the YAML and capture the BadParameter exception.
    with pytest.raises(click.BadParameter) as exc_info:
        validate_yaml_config(yaml.safe_load(content), str(config_path))

    # [sterp 3] : Confirm the message names the affected field and index rule.
    message = str(exc_info.value)
    assert expected_field in message
    assert expected_message in message


def test_iterate_combination_signature_uses_structured_identity():
    """Runner signatures distinguish physical identity outside YAML validation.

    These objects directly exercise the runner contract and bypass YAML label
    validation.
    """
    # [sterp 1] : Construct combinations with controlled identity-field variations.
    base_assignments = [
        IterateAssignment(
            substituent_idx=0,
            substituent_label="Me",
            substituent_link_index=1,
            skeleton_link_index=1,
        ),
        IterateAssignment(
            substituent_idx=1,
            substituent_label="OH",
            substituent_link_index=1,
            skeleton_link_index=2,
        ),
    ]
    base_combination = IterateCombination(
        skeleton_idx=0,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=base_assignments,
    )
    reversed_order = IterateCombination(
        skeleton_idx=0,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=list(reversed(base_assignments)),
    )
    same_physical_identity = IterateCombination(
        skeleton_idx=0,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=[
            IterateAssignment(
                substituent_idx=0,
                substituent_label="Me",
                substituent_link_index=1,
                skeleton_link_index=1,
            ),
            IterateAssignment(
                substituent_idx=1,
                substituent_label="OH",
                substituent_link_index=1,
                skeleton_link_index=2,
            ),
        ],
    )
    different_skeleton = IterateCombination(
        skeleton_idx=1,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=base_assignments,
    )
    different_skeleton_link = IterateCombination(
        skeleton_idx=0,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=[
            IterateAssignment(
                substituent_idx=0,
                substituent_label="Me",
                substituent_link_index=1,
                skeleton_link_index=3,
            ),
            base_assignments[1],
        ],
    )
    different_substituent = IterateCombination(
        skeleton_idx=0,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=[
            IterateAssignment(
                substituent_idx=2,
                substituent_label="Me",
                substituent_link_index=1,
                skeleton_link_index=1,
            ),
            base_assignments[1],
        ],
    )
    different_substituent_link = IterateCombination(
        skeleton_idx=0,
        skeleton_label="core",
        skeleton_indices=[1, 2, 3],
        assignments=[
            IterateAssignment(
                substituent_idx=0,
                substituent_label="Me",
                substituent_link_index=2,
                skeleton_link_index=1,
            ),
            base_assignments[1],
        ],
    )

    # [sterp 2] : Compute runner signatures for order and identity variants.
    base_signature = IterateJobRunner._combination_signature(base_combination)
    reversed_signature = IterateJobRunner._combination_signature(
        reversed_order
    )
    same_physical_signature = IterateJobRunner._combination_signature(
        same_physical_identity
    )
    different_skeleton_signature = IterateJobRunner._combination_signature(
        different_skeleton
    )
    different_skeleton_link_signature = (
        IterateJobRunner._combination_signature(different_skeleton_link)
    )
    different_substituent_signature = IterateJobRunner._combination_signature(
        different_substituent
    )
    different_substituent_link_signature = (
        IterateJobRunner._combination_signature(different_substituent_link)
    )

    # [sterp 3] : Confirm assignment order does not change the physical signature.
    assert base_combination.label == reversed_order.label
    assert base_signature == reversed_signature

    # [sterp 4] : Confirm identical identity fields describe the same combination.
    assert base_combination.label == same_physical_identity.label
    assert base_signature == same_physical_signature

    # [sterp 5] : Confirm skeleton and assignment identity fields are distinguished.
    assert base_combination.label == different_skeleton.label
    assert base_combination.label == different_substituent.label
    assert base_signature != different_skeleton_signature
    assert base_signature != different_skeleton_link_signature
    assert base_signature != different_substituent_signature
    assert base_signature != different_substituent_link_signature


@pytest.mark.parametrize(
    ("min_value", "max_value", "expected_min_text", "expected_max_text"),
    [
        pytest.param(
            1,
            None,
            "Minimum substituted sites: 1",
            "Maximum substituted sites: unlimited",
            id="default-bounds",
        ),
        pytest.param(
            2,
            3,
            "Minimum substituted sites: 2",
            "Maximum substituted sites: 3",
            id="min-and-max",
        ),
        pytest.param(
            3,
            3,
            "Minimum substituted sites: 3",
            "Maximum substituted sites: 3",
            id="exact-bounds",
        ),
    ],
)
def test_iterate_report_renders_max_substituted_sites(
    min_value: int,
    max_value: int | None,
    expected_min_text: str,
    expected_max_text: str,
):
    """Normal reports render both minimum and maximum substituted sites."""
    text = _minimal_iterate_report(
        max_value, min_substituted_sites=min_value
    ).render()

    assert expected_min_text in text
    assert expected_max_text in text
    assert "Normal termination of CHEMSMART Iterate" in text


def test_iterate_error_report_renders_max_substituted_sites():
    """Error reports keep both min and max substituted-site bounds."""
    text = _minimal_iterate_report(
        3, min_substituted_sites=2, error=True
    ).render()

    assert "Minimum substituted sites: 2" in text
    assert "Maximum substituted sites: 3" in text
    assert ERROR_CODE_INTERNAL in text
    assert "Error termination of CHEMSMART Iterate" in text


@pytest.mark.parametrize(
    (
        "report_min",
        "report_max",
        "settings_kwargs",
        "expected",
    ),
    [
        pytest.param(
            "1",
            "unlimited",
            {},
            True,
            id="default-matches",
        ),
        pytest.param(
            "1",
            "unlimited",
            {"max_substituted_sites": 2},
            False,
            id="unlimited-to-two",
        ),
        pytest.param(
            "1",
            "2",
            {},
            False,
            id="two-to-unlimited",
        ),
        pytest.param(
            "1",
            "2",
            {"max_substituted_sites": 3},
            False,
            id="two-to-three",
        ),
        pytest.param(
            "1",
            "2",
            {"max_substituted_sites": 2},
            True,
            id="two-to-two",
        ),
        pytest.param(
            None,
            None,
            {},
            True,
            id="legacy-no-min-no-max-matches-default",
        ),
        pytest.param(
            None,
            None,
            {"min_substituted_sites": 2},
            False,
            id="legacy-no-min-rejects-min-two",
        ),
        pytest.param(
            None,
            "2",
            {"max_substituted_sites": 2},
            True,
            id="legacy-no-min-treated-as-one",
        ),
        pytest.param(
            None,
            "2",
            {"min_substituted_sites": 1, "max_substituted_sites": 2},
            True,
            id="legacy-no-min-matches-explicit-min-one",
        ),
        pytest.param(
            None,
            "2",
            {"exact_substituted_sites": 2},
            False,
            id="legacy-no-min-rejects-exact-two",
        ),
        pytest.param(
            "3",
            "3",
            {"exact_substituted_sites": 3},
            True,
            id="exact-matches-exact",
        ),
        pytest.param(
            "3",
            "3",
            {"min_substituted_sites": 3, "max_substituted_sites": 3},
            True,
            id="exact-report-matches-min-max-equivalent",
        ),
        pytest.param(
            "2",
            "3",
            {"exact_substituted_sites": 3},
            False,
            id="range-report-rejects-exact",
        ),
        pytest.param(
            "3",
            "unlimited",
            {"min_substituted_sites": 3, "max_substituted_sites": 0},
            True,
            id="min-with-zero-max-matches",
        ),
        pytest.param(
            "0",
            "unlimited",
            {},
            False,
            id="corrupted-min-zero-rejected",
        ),
        pytest.param(
            "1",
            "0",
            {},
            False,
            id="corrupted-max-zero-rejected",
        ),
        pytest.param(
            "1",
            "-2",
            {},
            False,
            id="corrupted-max-negative-rejected",
        ),
    ],
)
def test_iterate_skip_completed_compares_max_substituted_sites(
    report_min: str | None,
    report_max: str | None,
    settings_kwargs: dict,
    expected: bool,
    tmp_path: Path,
):
    """Skip-completed compares both recorded and current min/max bounds."""
    settings = IterateJobSettings(
        config_file=str(tmp_path / "complete.yaml"),
        **settings_kwargs,
    )
    job = IterateJob(settings=settings)
    job.folder = str(tmp_path)

    report_lines = ["CHEMSMART ITERATE JOB REPORT\n"]
    if report_min is not None:
        report_lines.append(f" Minimum substituted sites: {report_min}\n")
    if report_max is not None:
        report_lines.append(f" Maximum substituted sites: {report_max}\n")
    report_lines += [
        " Structures written: 0\n",
        " Normal termination of CHEMSMART Iterate at 2026-01-01 00:00:00.\n",
    ]
    Path(job.reportfile).write_text("".join(report_lines))

    assert job.is_complete() is expected


def test_iterate_cli_separate_outputs(tmp_path: Path):
    """Separate-output mode writes one correctly named XYZ per combination."""
    # [sterp 1] : Choose an output directory for per-combination XYZ files.
    output_directory = tmp_path / "separate"

    # [sterp 2] : Run the CLI in global mode with separate outputs enabled.
    result = CliRunner().invoke(
        run,
        [
            "--num-cores",
            "1",
            "iterate",
            "yaml",
            "-f",
            str(CONFIG_DIR / "etkdg_generation.yaml"),
            "-cm",
            "global",
            "--separate-outputs",
            "-d",
            str(output_directory),
        ],
        obj={},
    )

    # [sterp 3] : Confirm the CLI succeeds and writes one file per generation label.
    assert result.exit_code == 0, result.output
    output_files = sorted(output_directory.glob("*.xyz"))
    assert len(output_files) == 8
    assert {path.stem for path in output_files} == GENERATION_LABELS

    actual = {}
    for output_file in output_files:
        structures = _read_xyz(output_file)
        assert set(structures) == {output_file.stem}
        actual.update(structures)

    # [sterp 4] : Compare separated structures to the merged golden output.
    expected = _read_xyz(EXPECTED_DIR / "etkdg_generation.xyz")
    _assert_structure_maps_equal(actual, expected)
    assert (output_directory / "etkdg_generation_iterate.out").exists()


@pytest.mark.parametrize("hydrogen_index", [1, 4])
def test_iterate_cleanup_prefers_hydrogen(monkeypatch, hydrogen_index):
    """Equal-sized H/F branches are ordered chemically, not by atom index."""
    import networkx as nx

    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.iterate import SubstituentPreprocessor

    symbols = ["C", "F", "F", "F", "F"]
    symbols[hydrogen_index] = "H"
    molecule = Molecule(symbols=symbols, positions=np.zeros((5, 3)))
    monkeypatch.setattr(Molecule, "to_graph", lambda self: nx.star_graph(4))
    processed, mapping = SubstituentPreprocessor(molecule, 1).run()
    assert processed.chemical_symbols == ["C", "F", "F", "F"]
    assert hydrogen_index + 1 not in mapping


@pytest.mark.parametrize(
    "start, skip, ring, removed, error",
    [
        (5, False, False, {5, 6}, None),
        (
            None,
            False,
            False,
            set(),
            None,
        ),  # unsaturated chain: legacy behavior
        (None, True, False, set(), None),
        (2, False, False, set(), "not bonded"),
        (5, False, True, set(), "cannot separate"),
        (4, False, False, set(), "invalid remove_branch_start"),
        (7, False, False, set(), "invalid remove_branch_start"),
        (5, True, False, set(), "conflicts"),
    ],
)
def test_iterate_explicit_cleanup(
    monkeypatch, start, skip, ring, removed, error
):
    import networkx as nx

    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.iterate import SubstituentPreprocessor

    graph = nx.path_graph(6)
    if ring:
        graph.add_edge(5, 0)
    molecule = Molecule(symbols=["C"] * 6, positions=np.zeros((6, 3)))
    monkeypatch.setattr(Molecule, "to_graph", lambda self: graph)
    if error:
        with pytest.raises(ValueError, match=error) as exc:
            SubstituentPreprocessor(
                molecule, 4, start, skip, label="chain"
            ).run()
        assert "chain" in str(exc.value)
        assert "4" in str(exc.value)
        assert str(start) in str(exc.value)
    else:
        processed, mapping = SubstituentPreprocessor(
            molecule, 4, start, skip
        ).run()
        kept = sorted(set(range(1, 7)) - removed)
        assert len(processed) == len(kept)
        assert mapping == {old: new for new, old in enumerate(kept, 1)}


@pytest.mark.parametrize(
    "options, message",
    [
        ({"remove_branch_start": True}, "positive integer"),
        ({"skip_cleanup": "false"}, "boolean"),
        ({"remove_branch_start": 2, "skip_cleanup": True}, "conflicts"),
    ],
)
def test_iterate_cleanup_config_errors(tmp_path, options, message):
    config = _build_direct_config(tmp_path)
    config["substituents"][0].update(options)
    # Normalized configs include path metadata, so validate the input fields only.
    for entry in config["skeletons"] + config["substituents"]:
        entry.pop("file_path_raw", None)
    with pytest.raises(click.BadParameter, match=message):
        validate_iterate_config(
            config, param_hint="test", path_base_dir=str(tmp_path)
        )


@pytest.mark.parametrize("protect_core", [False, True])
def test_iterate_cleanup_uses_bonded_start(monkeypatch, protect_core):
    """Branch minima differ from starts; core and ring atoms stay protected."""
    import networkx as nx

    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.iterate import SkeletonPreprocessor

    # Two size-two branches start at F (index 5) and O (index 6).
    # Their lowest-index atoms are H and C, the reverse chemical ordering.
    graph = nx.Graph([(3, 4), (4, 0), (3, 5), (5, 1), (3, 2), (2, 6), (6, 3)])
    molecule = Molecule(
        symbols=["H", "C", "C", "C", "F", "O", "C"],
        positions=np.zeros((7, 3)),
    )
    monkeypatch.setattr(Molecule, "to_graph", lambda self: graph)
    _, mapping = SkeletonPreprocessor(
        molecule,
        [4],
        skeleton_indices=[3, 4, 7] if protect_core else None,
    ).run()
    assert mapping == {1: 1, 3: 2, 4: 3, 5: 4, 7: 5}


@pytest.mark.parametrize("mode", ["strict", "warn", "off"])
def test_iterate_quality_mode_cli_overrides_yaml(mode, tmp_path, monkeypatch):
    """CLI selection reaches the analyzer; omitted options preserve YAML."""
    captured = _capture_iterate_jobs(monkeypatch)
    config = yaml.safe_load((CONFIG_DIR / "jlgo_generation.yaml").read_text())
    config["algorithm"]["options"] = {"quality_mode": "warn"}
    path = tmp_path / "quality.yaml"
    path.write_text(yaml.safe_dump(config))
    for extra, expected in [([], "warn"), (["--quality-mode", mode], mode)]:
        result = CliRunner().invoke(
            run, ["iterate", "yaml", "-f", str(path), "jlgo", *extra], obj={}
        )
        assert result.exit_code == 0, result.output
        resolved = captured[-1].settings.algorithm_config
        assert resolved.options["quality_mode"] == expected
        from chemsmart.jobs.iterate.jlgo import IterateJointLagrangeAnalyzer

        analyzer = IterateJointLagrangeAnalyzer(None, [], resolved.options)
        assert analyzer._build_config().quality_mode == expected


@pytest.mark.parametrize("value", ["invalid", False, 1, None])
def test_iterate_quality_mode_rejects_bad_yaml(value):
    with pytest.raises((ValueError, click.BadParameter), match="quality_mode"):
        resolve_algorithm_config(
            yaml_algorithm={"name": "jlgo", "options": {"quality_mode": value}}
        )


def test_iterate_quality_default_and_quoted_off():
    assert (
        resolve_algorithm_config(cli_algorithm_name="jlgo").options[
            "quality_mode"
        ]
        == "strict"
    )
    config = yaml.safe_load('name: jlgo\noptions:\n  quality_mode: "off"\n')
    assert (
        resolve_algorithm_config(yaml_algorithm=config).options["quality_mode"]
        == "off"
    )


def test_iterate_quality_warning_survives_worker_report(
    iterate_jobrunner,
    tmp_path,
    monkeypatch,
):
    """Worker diagnostics retain their combination label in the .out report."""
    from types import SimpleNamespace

    runner_module = importlib.import_module("chemsmart.jobs.iterate.runner")
    job = _build_job_from_config_path(
        CONFIG_DIR / "jlgo_generation.yaml", iterate_jobrunner, tmp_path
    )
    pool, combinations, errors, _ = iterate_jobrunner._generate_combinations(
        job
    )
    assert not errors
    details = {
        "quality_mode": "warn",
        "quality_ok": False,
        "quality_metrics": {
            "min_nonbond": 1.8,
            "n_close_20": 2,
            "vdw075_overlap_sum": 0.9,
        },
    }
    monkeypatch.setattr(
        runner_module,
        "build_analyzer",
        lambda config, skeleton, subs: SimpleNamespace(
            run=lambda: skeleton, quality_details=details
        ),
    )
    with runner_module._silence_iterate_worker_logging():
        result = runner_module._run_combination_task(combinations[0], pool, 1)
    assert result.execution_status == "SUCCESS"
    assert result.quality_ok is False
    report = _minimal_iterate_report(None)
    report.results = [result]
    rendered = report.render()
    assert combinations[0].label in rendered
    assert "WARNING: quality checks failed" in rendered
    assert "min_nonbond: 1.8" in rendered
