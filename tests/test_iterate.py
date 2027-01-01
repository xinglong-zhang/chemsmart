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
from itertools import product
from pathlib import Path, PureWindowsPath

import click
import numpy as np
import pytest
import yaml
from click.testing import CliRunner

from chemsmart.cli.main import entry_point
from chemsmart.cli.run import run
from chemsmart.jobs.iterate.job import IterateExecutionError, IterateJob
from chemsmart.jobs.iterate.output import IterateOutputWriter
from chemsmart.jobs.iterate.report import (
    ERROR_CODE_INPUT,
    ERROR_CODE_INTERNAL,
    ERROR_CODE_TIMEOUT,
    IterateReportFile,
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
    CountingChoices,
    RecordingIterateRunner,
    assert_iterate_structures_match,
    assert_uses_submitting_python,
    build_iterate_job,
    build_iterate_job_from_config_path,
    build_iterate_job_from_standard_config,
    capture_iterate_jobs,
    extract_run_script_cli_args,
    iterate_assignment_signature,
    make_iterate_direct_config,
    make_minimal_iterate_report,
    read_iterate_xyz,
    read_iterate_zip,
    write_overlapping_slot_config,
    write_text_file,
)

pytestmark = pytest.mark.usefixtures("chemsmart_templates_config")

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


def test_iterate_job_names_follow_config_stem(tmp_path: Path):
    """Config stem drives default Iterate job, output, and report names."""
    # [sterp 1] : Build settings from a config path whose stem contains a
    # space.
    settings = IterateJobSettings(config_file=str(tmp_path / "my config.yaml"))

    # [sterp 2] : Instantiate the job and bind its report directory to
    # tmp_path.
    job = IterateJob(settings=settings)
    job.folder = str(tmp_path)

    # [sterp 3] : Confirm default names use the sanitized configuration stem.
    assert job.label == "my_config_iterate"
    assert job.outputfile == str(tmp_path / "my_config_iterate.xyz")
    assert job.reportfile == str(tmp_path / "my_config_iterate.out")

    # Relocating job.folder dynamically updates relative outputfile/reportfile.
    relocated_dir = tmp_path / "relocated"
    job.folder = str(relocated_dir)
    assert job.outputfile == str(relocated_dir / "my_config_iterate.xyz")
    assert job.reportfile == str(relocated_dir / "my_config_iterate.out")
    assert os.path.dirname(job.create_backup_folder_name()) == str(
        relocated_dir
    )

    # [sterp 4] : Build a second job with an explicit output base path.
    custom_output = tmp_path / "custom"
    custom_job = IterateJob(settings=settings, outputfile=str(custom_output))

    # [sterp 5] : Confirm custom output naming does not change job/report
    # stems, and absolute output paths ignore later folder changes.
    custom_job.folder = str(relocated_dir)
    assert custom_job.label == "my_config_iterate"
    assert custom_job.outputfile == str(custom_output.with_suffix(".xyz"))
    assert custom_job.reportfile == str(tmp_path / "my_config_iterate.out")


def test_iterate_job_skips_complete_output_unless_rerun_requested(
    tmp_path: Path,
):
    """Complete output/report files skip the runner until rerun is forced."""
    # [sterp 1] : Create a job with an existing XYZ output and normal report
    # marker.
    settings = IterateJobSettings(config_file=str(tmp_path / "complete.yaml"))
    job = IterateJob(settings=settings)
    job.folder = str(tmp_path)
    assert job.outputfile == str(tmp_path / "complete_iterate.xyz")
    xyz_content = "1\ncomplete\nH 0 0 0\n"
    report_content = (
        "Configuration fingerprint: "
        f"{job.settings.configuration_fingerprint}\n"
        "Output mode: merged\n"
        f"Output path: {job.outputfile}\n"
        "Structures written: 1\n"
        "Normal termination of CHEMSMART Iterate at 2026-01-01 00:00:00.\n"
    )
    Path(job.outputfile).write_text(xyz_content, encoding="utf-8")
    Path(job.reportfile).write_text(report_content, encoding="utf-8")

    runner = RecordingIterateRunner()
    job.jobrunner = runner

    # [sterp 2] : Evaluate completion detection and run with skip_completed
    # enabled.
    is_complete = job.is_complete()
    skipped_result = job.run()

    # [sterp 3] : Confirm the complete job is skipped without calling the
    # runner.
    assert is_complete
    assert job.skip_completed
    assert skipped_result is None
    assert job.run_summary is None
    assert runner.calls == 0

    # [sterp 4] : Disable skip_completed and run the same job again.
    job.skip_completed = False
    rerun_return = job.run()
    summary = job.run_summary

    # [sterp 5] : Confirm forced rerun succeeds and invokes the runner once.
    assert rerun_return is None
    assert summary is not None
    assert summary.exit_code == 0
    assert runner.calls == 1


@pytest.mark.parametrize(
    (
        "config_name",
        "expected_name",
        "algorithm_args",
        "atol",
        "core_atom_count",
    ),
    [
        pytest.param(
            "jlgo_generation.yaml",
            "jlgo_generation.xyz",
            ["jlgo"],
            2e-4,
            None,
            id="jlgo",
        ),
        pytest.param(
            "etkdg_generation.yaml",
            "etkdg_generation.xyz",
            ["etkdg"],
            1.5e-2,
            10,
            id="etkdg",
        ),
    ],
)
def test_iterate_cli_generation_matches_golden(
    config_name: str,
    expected_name: str,
    algorithm_args: list[str],
    atol: float,
    core_atom_count: int | None,
    iterate_configs_directory: Path,
    iterate_expected_output_directory: Path,
    tmp_path: Path,
):
    """Both algorithms reproduce their manually generated eight structures."""
    # [sterp 1] : Select the output stem for the parameterized algorithm
    # fixture.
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
            str(iterate_configs_directory / config_name),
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

    # [sterp 4] : Compare generated labels, atom order, and coordinates to
    # golden XYZ.
    output_path = output_base.with_suffix(".xyz")
    actual = read_iterate_xyz(output_path)
    expected = read_iterate_xyz(
        iterate_expected_output_directory / expected_name
    )
    assert set(actual) == GENERATION_LABELS
    assert_iterate_structures_match(
        actual,
        expected,
        atol=atol,
        core_atom_count=core_atom_count,
        core_atol=5e-5,
    )

    # [sterp 5] : Confirm the run report records eight successful combinations.
    report_path = tmp_path / f"{Path(config_name).stem}_iterate.out"
    report_text = report_path.read_text(encoding="utf-8")
    assert "CHEMSMART ITERATE JOB REPORT" in report_text
    assert "Total combinations:      8" in report_text
    assert "Generated successfully:      8" in report_text
    assert "Number of processes:     1" in report_text
    assert "Normal termination of CHEMSMART Iterate" in report_text
    assert "Configuration SHA256" not in report_text


def test_iterate_direct_adapter_parses_flat_skeleton_group(tmp_path: Path):
    """Direct ``-skg [1,2,3]`` remains a link_index shorthand."""
    # [sterp 1] : Convert a single flat skeleton group through the direct
    # adapter.
    config = make_iterate_direct_config(
        tmp_path,
        skeleton_groups=("[1,2,3]",),
    )

    # [sterp 2] : Confirm the standard config stores link_index and
    # raw/resolved paths.
    skeleton = config["skeletons"][0]
    assert skeleton["file_path_raw"] == "a.gjf"
    assert skeleton["file_path"] == str(tmp_path / "a.gjf")
    assert skeleton["link_index"] == [1, 2, 3]
    assert skeleton["slots"] is None


def test_iterate_direct_adapter_parses_nested_skeleton_groups(tmp_path: Path):
    """Direct ``-skg [[1,2],[3,4]]`` becomes explicit numbered slots."""
    # [sterp 1] : Convert two explicit skeleton slots through the direct
    # adapter.
    config = make_iterate_direct_config(
        tmp_path,
        skeleton_groups=("[[1,2],[3,4]]",),
        substituent_groups=("[1,2]",),
    )

    # [sterp 2] : Confirm groups are assigned globally and the shorthand is not
    # used.
    skeleton = config["skeletons"][0]
    assert skeleton["link_index"] is None
    assert skeleton["slots"] == [
        {"group": 1, "link_indices": [1, 2]},
        {"group": 2, "link_indices": [3, 4]},
    ]


def test_iterate_direct_adapter_preserves_single_explicit_slot(tmp_path: Path):
    """Direct ``-skg [[1,2]]`` is one explicit slot, not link_index."""
    # [sterp 1] : Convert one nested skeleton group through the direct adapter.
    config = make_iterate_direct_config(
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
    """Skeleton groups are global/contiguous and route substituents."""
    # [sterp 1] : Mix explicit-slot and shorthand skeletons in one direct
    # config.
    config = make_iterate_direct_config(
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
    """Optional labels/indices require pairing and none placeholders."""
    # [sterp 1] : Provide optional skeleton indices and labels for every entry.
    config = make_iterate_direct_config(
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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Unset direct-input labels defer to runner defaults."""
    # [sterp 1] : Build a label-free direct config using real molecule files.
    config = make_iterate_direct_config(
        tmp_path,
        skeleton_files=(str(iterate_input_directory / "benzene.xyz"),),
        skeleton_groups=("[1]",),
        substituent_files=(str(iterate_input_directory / "methane.xyz"),),
        substituent_indices=(1,),
        substituent_groups=("[1]",),
    )
    job = build_iterate_job_from_standard_config(
        config, iterate_jobrunner, tmp_path
    )

    # [sterp 2] : Generate combinations and inspect the labels emitted by
    # runner.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm default skeleton/substituent labels match YAML
    # behavior.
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
        make_iterate_direct_config(tmp_path, **overrides)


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
        make_iterate_direct_config(
            tmp_path, skeleton_groups=(skeleton_groups,)
        )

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
        make_iterate_direct_config(
            tmp_path, substituent_groups=(substituent_groups,)
        )

    # [sterp 2] : Confirm the substituent group rule is reported.
    assert message in str(exc_info.value)


def test_iterate_direct_multiple_options_preserve_order(monkeypatch):
    """Click multiple tuples are paired by their own preserved order."""
    # [sterp 1] : Capture the job created from interleaved direct options.
    captured_jobs = capture_iterate_jobs(monkeypatch)

    # [sterp 2] : Invoke iterate direct with two skeletons and two
    # substituents.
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

    # [sterp 3] : Confirm standard config order matches the CLI occurrence
    # order.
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
    captured_jobs = capture_iterate_jobs(monkeypatch)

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
                (
                    "chemsmart run iterate yaml -f config.yaml "
                    "etkdg --num-conformers 50"
                ),
                (
                    "chemsmart run iterate direct -skf core.gjf -skg '[1]' "
                    "-subf Me.gjf -subi 1 -subg '[1]' "
                    "etkdg --num-conformers 50"
                ),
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
                (
                    "chemsmart run iterate yaml -f config.yaml "
                    "jlgo --max-starts 16"
                ),
                (
                    "chemsmart run iterate direct -skf core.gjf -skg '[1]' "
                    "-subf Me.gjf -subi 1 -subg '[1]' jlgo --max-starts 16"
                ),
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
                (
                    "chemsmart run iterate yaml -f config.yaml "
                    "etkdg --num-conformers 50"
                ),
                (
                    "chemsmart run iterate direct -skf core.gjf -skg '[1]' "
                    "-subf Me.gjf -subi 1 -subg '[1]' "
                    "etkdg --num-conformers 50"
                ),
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
                (
                    "chemsmart run iterate yaml -f config.yaml "
                    "jlgo --max-starts 16"
                ),
                (
                    "chemsmart run iterate direct -skf core.gjf -skg '[1]' "
                    "-subf Me.gjf -subi 1 -subg '[1]' jlgo --max-starts 16"
                ),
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
    # [sterp 1] : Invoke the removed input command through the real run
    # hierarchy.
    result = CliRunner().invoke(run, ["iterate", "cdxml"], obj={})

    # [sterp 2] : Confirm Click reports an unknown command, not the old
    # placeholder.
    assert result.exit_code == 2
    assert "No such command 'cdxml'" in result.output
    assert "not implemented" not in result.output


@pytest.mark.parametrize("cleanup", [False, True])
def test_iterate_direct_and_equivalent_yaml_generate_same_combinations(
    iterate_jobrunner,
    iterate_input_directory: Path,
    monkeypatch,
    cleanup,
    tmp_path: Path,
):
    """Equivalent direct and YAML configs produce identical combinations."""
    # [sterp 1] : Build equivalent direct and YAML configs with real files.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    water = iterate_input_directory / "water.xyz"
    direct_config = make_iterate_direct_config(
        tmp_path,
        skeleton_files=(benzene.as_posix(),),
        skeleton_groups=("[1,3]",),
        skeleton_labels=("benzene",),
        substituent_files=(methane.as_posix(), water.as_posix()),
        substituent_indices=(1, 1),
        substituent_groups=("[1]", "[1]"),
        substituent_labels=("Me", "OH"),
        substituent_remove_branch_start=("2", "none") if cleanup else (),
        substituent_skip_cleanup=("false", "true") if cleanup else (),
    )
    yaml_path = write_text_file(
        tmp_path / "equivalent.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: benzene
    link_index: [1, 3]
substituents:
  - file_path: "{methane.as_posix()}"
    label: Me
    remove_branch_start: {2 if cleanup else "null"}
    link_index: 1
    groups: [1]
  - file_path: "{water.as_posix()}"
    label: OH
    skip_cleanup: {str(cleanup).lower()}
    link_index: 1
    groups: [1]
""",
    )

    # [sterp 2] : Generate combinations through the same runner path.
    direct_job = build_iterate_job_from_standard_config(
        direct_config, iterate_jobrunner, tmp_path, combination_mode="global"
    )
    yaml_job = build_iterate_job_from_config_path(
        yaml_path, iterate_jobrunner, tmp_path, combination_mode="global"
    )
    direct_pool, direct_combinations, direct_errors, _ = (
        iterate_jobrunner._generate_combinations(direct_job)
    )
    yaml_pool, yaml_combinations, yaml_errors, _ = (
        iterate_jobrunner._generate_combinations(yaml_job)
    )

    # [sterp 3] : Confirm standard data and combination identities are
    # identical.
    assert direct_errors == []
    assert yaml_errors == []
    assert direct_job.settings.skeleton_list == yaml_job.settings.skeleton_list
    assert (
        direct_job.settings.substituent_list
        == yaml_job.settings.substituent_list
    )
    assert {
        iterate_assignment_signature(combo) for combo in direct_combinations
    } == {iterate_assignment_signature(combo) for combo in yaml_combinations}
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
        return SimpleNamespace(run=lambda: skeleton, quality_details={})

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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Direct overlapping slots match YAML config and combinations."""
    # [sterp 1] : Build equivalent overlapping-slot inputs with one shared
    # substituent.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    direct_config = make_iterate_direct_config(
        tmp_path,
        skeleton_files=(benzene.as_posix(),),
        skeleton_groups=("[[1,2],[2,3]]",),
        skeleton_labels=("overlap",),
        substituent_files=(methane.as_posix(),),
        substituent_indices=(1,),
        substituent_groups=("[1,2]",),
        substituent_labels=("Me",),
    )
    yaml_path = write_text_file(
        tmp_path / "overlap_equivalent.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: overlap
    slots:
      - group: 1
        link_indices: [1, 2]
      - group: 2
        link_indices: [2, 3]
substituents:
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [1, 2]
""",
    )
    yaml_config = validate_yaml_config(
        yaml.safe_load(yaml_path.read_text(encoding="utf-8")), str(yaml_path)
    )

    # [sterp 2] : Confirm direct and YAML normalize to the same standard data.
    assert direct_config["skeletons"] == yaml_config["skeletons"]
    assert direct_config["substituents"] == yaml_config["substituents"]

    # [sterp 3] : Generate combinations in the parameterized mode for both
    # inputs.
    direct_job = build_iterate_job_from_standard_config(
        direct_config,
        iterate_jobrunner,
        tmp_path,
        combination_mode=combination_mode,
    )
    yaml_job = build_iterate_job_from_standard_config(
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

    # [sterp 4] : Confirm overlap behavior and same-substituent dedup match
    # YAML.
    assert direct_errors == []
    assert yaml_errors == []
    assert {combo.label for combo in direct_combinations} == expected_labels
    assert {combo.label for combo in yaml_combinations} == expected_labels
    assert {
        iterate_assignment_signature(combo) for combo in direct_combinations
    } == {iterate_assignment_signature(combo) for combo in yaml_combinations}


def test_iterate_validator_normalizes_absent_algorithm(tmp_path: Path):
    """The shared validator accepts missing algorithm blocks as None."""
    # [sterp 1] : Validate a minimal standard config without an algorithm
    # block.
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
    """Shared validator keeps YAML/CLI algorithm validation common."""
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

    # [sterp 2] : Confirm algorithm name aliases/options are validated and
    # retained.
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
    # [sterp 1] : Validate a minimal config with the parameterized bad
    # algorithm.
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
    """``sub --test`` reconstructs repeated direct options rerunnably."""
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

    # [sterp 2] : Parse the generated Python run script's reconstructed CLI
    # args.
    assert result.exit_code == 0, result.output
    run_script = tmp_path / "chemsmart_run_iterate_iterate_iterate.py"
    assert run_script.exists()
    reconstructed_args = extract_run_script_cli_args(run_script)

    # [sterp 3] : Confirm repeated values and algorithm args survive
    # reconstruction.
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

    # [sterp 4] : Reparse the reconstructed run args to prove they build the
    # same pairs.
    captured_jobs = capture_iterate_jobs(monkeypatch)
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


def test_iterate_timeout_is_reported(
    iterate_jobrunner,
    iterate_configs_directory: Path,
    tmp_path: Path,
):
    """A worker exceeding its limit becomes a timed-out combination."""
    # [sterp 1] : Build a one-combination job with a near-zero worker timeout.
    job = build_iterate_job(
        iterate_configs_directory,
        "single_generation.yaml",
        iterate_jobrunner,
        tmp_path,
        timeout=1e-9,
    )

    # [sterp 2] : Run the job and capture the IterateExecutionError summary.
    with pytest.raises(IterateExecutionError) as exc_info:
        job.run()
    summary = exc_info.value.summary

    # [sterp 3] : Confirm the only combination timed out and no structure was
    # written.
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


def test_iterate_template_matches_golden(
    iterate_template_golden: Path,
    tmp_path: Path,
):
    """The generated YAML template remains identical to its golden copy."""
    # [sterp 1] : Generate the Iterate YAML template into a temporary path.
    generated_path = Path(generate_yaml_template(str(tmp_path / "template")))
    generated_text = generated_path.read_text(encoding="utf-8")

    # [sterp 2] : Compare the emitted template text and parse key defaults.
    assert (
        generated_text.strip()
        == iterate_template_golden.read_text(encoding="utf-8").strip()
    )
    parsed = yaml.safe_load(generated_text)
    assert parsed["algorithm"]["name"] == "etkdg"
    assert len(parsed["skeletons"]) == 1
    assert len(parsed["substituents"]) == 1


def test_iterate_template_generation_is_rejected_under_sub(tmp_path: Path):
    """The real CLI hierarchy must not run template utilities under ``sub``."""
    # [sterp 1] : Choose an output path that must not be created by sub mode.
    output_path = tmp_path / "should_not_be_written.yaml"

    # [sterp 2] : Invoke template generation through the scheduler-facing
    # command.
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

    # [sterp 3] : Confirm Click rejects the local utility and leaves no file
    # behind.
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
    iterate_configs_directory: Path,
    server_name: str,
    resource_directive: str,
):
    """``sub --test`` reconstructs Iterate and writes rerunnable scripts."""
    # [sterp 1] : Set the temporary working directory and select the Iterate
    # config.
    monkeypatch.chdir(tmp_path)
    config_path = iterate_configs_directory / "etkdg_generation.yaml"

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
            "-X",
            "2",
            "etkdg",
            "--num-conformers",
            "3",
        ],
        obj={},
    )

    # [sterp 3] : Confirm script generation succeeded for the selected
    # scheduler.
    assert result.exit_code == 0, result.output

    execution_name = "iterate_etkdg_generation_iterate"
    run_script = tmp_path / f"chemsmart_run_{execution_name}.py"
    submit_script = tmp_path / f"chemsmart_sub_{execution_name}.sh"
    assert run_script.exists()
    assert submit_script.exists()

    # [sterp 4] : Parse the generated Python run script's reconstructed CLI
    # args.
    run_contents = run_script.read_text(encoding="utf-8")
    reconstructed_args = extract_run_script_cli_args(run_script)

    # [sterp 5] : Verify scheduler, resource, max-site, and algorithm
    # arguments.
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


def test_iterate_run_command_line_preserves_max_tasks_flag(
    iterate_configs_directory: Path,
    monkeypatch,
):
    """``run -M 2`` reconstructs ``--max-tasks 2`` cleanly."""
    config_path = iterate_configs_directory / "etkdg_generation.yaml"
    captured_jobs = capture_iterate_jobs(monkeypatch)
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
    iterate_configs_directory: Path,
    tmp_path: Path,
    monkeypatch,
):
    """``sub --test`` with ``-E 3`` does not emit unset min/max options."""
    monkeypatch.chdir(tmp_path)
    config_path = iterate_configs_directory / "etkdg_generation.yaml"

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
            "-E",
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
    captured_jobs = capture_iterate_jobs(monkeypatch)
    rerun = CliRunner().invoke(run, reconstructed_args, obj={})
    assert rerun.exit_code == 0, rerun.output
    assert len(captured_jobs) == 1
    assert captured_jobs[0].settings.min_substituted_sites == 3
    assert captured_jobs[0].settings.max_substituted_sites == 3


def test_iterate_sub_test_min_and_zero_max_reconstructs_cleanly(
    iterate_configs_directory: Path,
    tmp_path: Path,
    monkeypatch,
):
    """``sub --test`` with ``-M 2 -X 0`` preserves both options."""
    monkeypatch.chdir(tmp_path)
    config_path = iterate_configs_directory / "etkdg_generation.yaml"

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
            "-M",
            "2",
            "-X",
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

    captured_jobs = capture_iterate_jobs(monkeypatch)
    rerun = CliRunner().invoke(run, reconstructed_args, obj={})
    assert rerun.exit_code == 0, rerun.output
    assert len(captured_jobs) == 1
    assert captured_jobs[0].settings.min_substituted_sites == 2
    assert captured_jobs[0].settings.max_substituted_sites is None


def test_iterate_cli_rejects_link_outside_skeleton_indices(tmp_path: Path):
    """A declared link atom must belong to the retained skeleton atoms."""
    # [sterp 1] : Write YAML where link_index 7 is outside skeleton_indices
    # 1-6.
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
    config_path.write_text(config_text, encoding="utf-8")

    # [sterp 2] : Invoke iterate YAML validation through the CLI entrypoint.
    result = CliRunner().invoke(
        run, ["iterate", "yaml", "-f", str(config_path)], obj={}
    )

    # [sterp 3] : Confirm Click reports the missing skeleton_indices
    # membership.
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
    config_path.write_text(content, encoding="utf-8")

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
    iterate_input_directory: Path,
):
    """Runtime validation rejects indices beyond the loaded molecule size."""
    # [sterp 1] : Replace the parameterized atom-index field with out-of-bounds
    # 99.
    config = {
        "file_path": str(iterate_input_directory / "benzene.xyz"),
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

    # [sterp 3] : Confirm Click returns a usage error mentioning the missing
    # file.
    assert result.exit_code == 2
    assert "does not exist" in result.output


@pytest.mark.parametrize(
    ("option_args", "expected_min", "expected_max"),
    [
        pytest.param(["-X", "2"], 1, 2, id="max-short"),
        pytest.param(
            ["--max-substituted-sites", "2"],
            1,
            2,
            id="max-long",
        ),
        pytest.param([], 1, None, id="unset"),
        pytest.param(["-X", "0"], 1, None, id="max-zero"),
        pytest.param(["-X", "2", "jlgo"], 1, 2, id="max-before-algorithm"),
        pytest.param(["-M", "2"], 2, None, id="min-short"),
        pytest.param(
            ["--min-substituted-sites", "3"],
            3,
            None,
            id="min-long",
        ),
        pytest.param(["-M", "2", "-X", "3"], 2, 3, id="min-and-max"),
        pytest.param(["-M", "2", "-X", "2"], 2, 2, id="min-eq-max"),
        pytest.param(["-M", "2", "-X", "0"], 2, None, id="min-max-zero"),
        pytest.param(["-E", "3"], 3, 3, id="exact-short"),
        pytest.param(
            ["--exact-substituted-sites", "2"],
            2,
            2,
            id="exact-long",
        ),
        pytest.param(["-E", "2", "jlgo"], 2, 2, id="exact-before-algorithm"),
    ],
)
def test_iterate_cli_max_substituted_sites_option(
    option_args: list[str],
    expected_min: int,
    expected_max: int | None,
    iterate_configs_directory: Path,
    monkeypatch,
):
    """The YAML input command forwards substituted-site bound options."""
    captured_jobs = capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "yaml",
            "-f",
            str(iterate_configs_directory / "combination_traversal.yaml"),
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
        pytest.param(["-M", "2"], 2, None, id="min-only"),
        pytest.param(["-X", "2"], 1, 2, id="max-only"),
        pytest.param(["-M", "2", "-X", "0"], 2, None, id="min-max-zero"),
        pytest.param(["-M", "2", "-X", "3"], 2, 3, id="min-max-range"),
        pytest.param(["-E", "3"], 3, 3, id="exact"),
        pytest.param(["-E", "2", "jlgo"], 2, 2, id="exact-before-algorithm"),
    ],
)
def test_iterate_direct_cli_substituted_sites_options(
    option_args: list[str],
    expected_min: int,
    expected_max: int | None,
    iterate_input_directory: Path,
    monkeypatch,
):
    """The direct input command forwards min/max/exact site options."""
    captured_jobs = capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "direct",
            "-skf",
            str(iterate_input_directory / "benzene.xyz"),
            "-skg",
            "[1,3,5]",
            "-subf",
            str(iterate_input_directory / "methane.xyz"),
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
        pytest.param(["-X", "-1"], id="max-negative"),
        pytest.param(["-X", "1.5"], id="max-float"),
        pytest.param(["-X", "abc"], id="max-nonnumeric"),
        pytest.param(["-X"], id="max-missing-short-value"),
        pytest.param(["-M", "0"], id="min-zero"),
        pytest.param(["-M", "-1"], id="min-negative"),
        pytest.param(["-M", "1.5"], id="min-float"),
        pytest.param(["-M", "abc"], id="min-nonnumeric"),
        pytest.param(["-E", "0"], id="exact-zero"),
        pytest.param(["-E", "-1"], id="exact-negative"),
        pytest.param(["-E", "1.5"], id="exact-float"),
        pytest.param(["-E", "abc"], id="exact-nonnumeric"),
        pytest.param(["-E", "3", "-M", "1"], id="exact-with-min"),
        pytest.param(["-E", "3", "-X", "0"], id="exact-with-max-zero"),
        pytest.param(["-E", "3", "-X", "3"], id="exact-with-max"),
        pytest.param(
            ["-E", "2", "-M", "2", "-X", "2"],
            id="exact-with-both",
        ),
        pytest.param(["-M", "3", "-X", "2"], id="min-gt-max"),
    ],
)
def test_iterate_cli_rejects_invalid_max_substituted_sites(
    option_args: list[str],
    iterate_configs_directory: Path,
    monkeypatch,
):
    """Invalid substituted-site bounds fail as Click usage errors."""
    captured_jobs = capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "yaml",
            "-f",
            str(iterate_configs_directory / "combination_traversal.yaml"),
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
        pytest.param(["-M", "0"], id="min-zero"),
        pytest.param(["-E", "0"], id="exact-zero"),
        pytest.param(["-E", "3", "-X", "0"], id="exact-with-max-zero"),
        pytest.param(["-E", "3", "-M", "1"], id="exact-with-min"),
        pytest.param(["-M", "3", "-X", "2"], id="min-gt-max"),
    ],
)
def test_iterate_direct_cli_rejects_invalid_substituted_sites(
    option_args: list[str],
    iterate_input_directory: Path,
    monkeypatch,
):
    """Direct CLI enforces the same substituted-site usage validation."""
    captured_jobs = capture_iterate_jobs(monkeypatch)

    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "direct",
            "-skf",
            str(iterate_input_directory / "benzene.xyz"),
            "-skg",
            "[1,3,5]",
            "-subf",
            str(iterate_input_directory / "methane.xyz"),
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
    # [sterp 1] : Write a structurally valid config whose molecule files are
    # absent.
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
    config_path.write_text(config_text, encoding="utf-8")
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
    assert "Error:" in result.output
    assert ERROR_CODE_INPUT in result.output
    # Nothing was generated, so the merged output file is never created.
    assert not output_base.with_suffix(".xyz").exists()
    # The best-effort report records the input error and error termination.
    report_path = tmp_path / "missing_molecule_iterate.out"
    assert report_path.exists()
    report_text = report_path.read_text(encoding="utf-8")

    # [sterp 4] : Confirm the report carries the input-error code and
    # termination.
    assert ERROR_CODE_INPUT in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text


def test_iterate_cli_partial_failure_retains_successes(
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """A partial input failure keeps the successful structure and report.

    One substituent loads and is placed while a second substituent's file is
    missing. The report records an error termination with ``ITR-INPUT-001``,
    while the structure that did generate is retained in the merged output.
    """
    # [sterp 1] : Write YAML with one loadable substituent and one missing
    # file.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    missing = tmp_path / "missing.xyz"
    config_path = tmp_path / "partial_failure.yaml"
    partial_yaml = (
        "skeletons:\n"
        f'  - file_path: "{benzene.as_posix()}"\n'
        "    label: benzene\n"
        '    skeleton_indices: "1-6"\n'
        "    slots:\n"
        "      - group: 1\n"
        "        link_indices: 1\n"
        "substituents:\n"
        f'  - file_path: "{methane.as_posix()}"\n'
        "    label: Me\n"
        "    link_index: 1\n"
        "    groups: [1]\n"
        f'  - file_path: "{missing.as_posix()}"\n'
        "    label: Bad\n"
        "    link_index: 1\n"
        "    groups: [1]\n"
    )
    config_path.write_text(partial_yaml, encoding="utf-8")
    output_base = tmp_path / "partial_out"

    # [sterp 2] : Run iterate YAML so the good substituent can still generate
    # output.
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
    assert "Error:" in result.output
    assert ERROR_CODE_INPUT in result.output
    # The single loadable substituent still produced and retained its output.
    output_path = output_base.with_suffix(".xyz")
    assert output_path.exists()
    assert set(read_iterate_xyz(output_path)) == {"benzene_1Me"}
    report_path = tmp_path / "partial_failure_iterate.out"
    report_text = report_path.read_text(encoding="utf-8")

    # [sterp 4] : Confirm the report preserves the partial success error code.
    assert ERROR_CODE_INPUT in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text


def test_iterate_three_site_combination_traversal(
    iterate_jobrunner,
    iterate_configs_directory: Path,
    tmp_path: Path,
):
    """Global mode expands two substituents across three sites (6/12/8)."""
    # [sterp 1] : Build the three-site traversal fixture in global mode.
    job = build_iterate_job(
        iterate_configs_directory,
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

    # [sterp 4] : Confirm counts, unique labels, and assignment-depth
    # distribution.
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
    iterate_configs_directory: Path,
    tmp_path: Path,
):
    """A three-position slot is pruned to singles and doubles at K=2."""
    # [sterp 1] : Build independent-mode jobs with unlimited and K=2 traversal.
    unlimited_job = build_iterate_job(
        iterate_configs_directory,
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
    )
    limited_job = build_iterate_job(
        iterate_configs_directory,
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
        max_substituted_sites=2,
    )

    # [sterp 2] : Generate the three-position group combinations for both
    # limits.
    _, unlimited, unlimited_errors, _ = (
        iterate_jobrunner._generate_combinations(unlimited_job)
    )
    _, limited, limited_errors, _ = iterate_jobrunner._generate_combinations(
        limited_job
    )

    # [sterp 3] : Confirm K=2 removes triples while preserving singles and
    # doubles.
    assert unlimited_errors == []
    assert limited_errors == []
    assert len(unlimited) == 26
    assert len(limited) == 18
    assert Counter(len(combo.assignments) for combo in limited) == {
        1: 6,
        2: 12,
    }
    assert {iterate_assignment_signature(combo) for combo in limited} == {
        iterate_assignment_signature(combo)
        for combo in unlimited
        if len(combo.assignments) <= 2
    }


def test_iterate_global_max_substituted_sites_spans_groups(
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Global max-site limit counts assignments across separate slot groups."""
    # [sterp 1] : Write a three-group skeleton where each group has one site.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    config_path = write_text_file(
        tmp_path / "three_group_global.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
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
  - file_path: "{methane.as_posix()}"
    label: Me1
    link_index: 1
    groups: [1]
  - file_path: "{methane.as_posix()}"
    label: Me2
    link_index: 1
    groups: [2]
  - file_path: "{methane.as_posix()}"
    label: Me3
    link_index: 1
    groups: [3]
""",
    )
    job = build_iterate_job_from_config_path(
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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Max-site pruning is evaluated separately for each skeleton entry."""
    # [sterp 1] : Write a two-site skeleton and a three-site skeleton in one
    # config.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    water = iterate_input_directory / "water.xyz"
    config_path = write_text_file(
        tmp_path / "multi_skeleton_limit.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: two_sites
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: "1,3"
  - file_path: "{benzene.as_posix()}"
    label: three_sites
    skeleton_indices: "1-6"
    slots:
      - group: 2
        link_indices: "1,3,5"
substituents:
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [1]
  - file_path: "{water.as_posix()}"
    label: OH
    link_index: 1
    groups: [2]
""",
    )
    unlimited_job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )
    limited_job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
        max_substituted_sites=2,
    )

    # [sterp 2] : Generate unlimited and K=2 global combinations for both
    # skeletons.
    _, unlimited, unlimited_errors, _ = (
        iterate_jobrunner._generate_combinations(unlimited_job)
    )
    _, limited, limited_errors, _ = iterate_jobrunner._generate_combinations(
        limited_job
    )

    # [sterp 3] : Confirm only the three-site skeleton loses its triple
    # assignment.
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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """A multi-value link_index acts as one implicit group in both modes."""
    # [sterp 1] : Write a shorthand three-site skeleton with Me/OH in group 1.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    water = iterate_input_directory / "water.xyz"
    config_path = write_text_file(
        tmp_path / "link_index_implicit_group.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: shorthand
    skeleton_indices: "1-6"
    link_index: "1,3,5"
substituents:
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [1]
  - file_path: "{water.as_posix()}"
    label: OH
    link_index: 1
    groups: [1]
""",
    )
    combinations_by_case = {}

    # [sterp 2] : Generate unlimited, independent-limited, and global-limited
    # sets.
    for case, mode, limit in (
        ("unlimited", "independent", None),
        ("independent-limited", "independent", 2),
        ("global-limited", "global", 2),
    ):
        job = build_iterate_job_from_config_path(
            config_path,
            iterate_jobrunner,
            tmp_path,
            combination_mode=mode,
            max_substituted_sites=limit,
        )
        _, combinations, input_errors, _ = (
            iterate_jobrunner._generate_combinations(job)
        )
        # [sterp 3] : Confirm each traversal variant loads without input
        # errors.
        assert input_errors == []
        combinations_by_case[case] = combinations

    # [sterp 4] : Confirm unlimited traversal covers singles, doubles, and
    # triples.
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

    # [sterp 5] : Confirm K=2 gives the same signatures in independent and
    # global modes.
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
        iterate_assignment_signature(combo)
        for combo in limited_by_mode["independent-limited"]
    } == {
        iterate_assignment_signature(combo)
        for combo in limited_by_mode["global-limited"]
    }


def test_iterate_multi_link_index_uses_one_implicit_group_number(
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """A multi-link shorthand skeleton consumes one global group number."""
    # [sterp 1] : Write two skeletons where the first has three shorthand
    # sites.
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    water = iterate_input_directory / "water.xyz"
    config_path = write_text_file(
        tmp_path / "link_index_group_numbering.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: first
    skeleton_indices: "1-6"
    link_index: "1,3,5"
  - file_path: "{benzene.as_posix()}"
    label: second
    skeleton_indices: "1-6"
    link_index: 1
substituents:
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [1]
  - file_path: "{water.as_posix()}"
    label: OH
    link_index: 1
    groups: [2]
""",
    )
    job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )

    # [sterp 2] : Generate global combinations to observe group assignment.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm group 1 belongs to first and group 2 to second
    # skeleton.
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
        CountingChoices([None, IterateAssignment(0, "A", 1, pos)])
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
        CountingChoices([None, IterateAssignment(0, "A", 1, pos)])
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
    iterate_input_directory: Path,
    tmp_path: Path,
    caplog,
):
    """Skeletons and slots with fewer sites than min are skipped cleanly."""
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    water = iterate_input_directory / "water.xyz"
    config_path = write_text_file(
        tmp_path / "partial_skip.yaml",
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: too_small_skel
    skeleton_indices: "1-6"
    link_index: "1"
  - file_path: "{benzene.as_posix()}"
    label: mixed_slots
    skeleton_indices: "1-6"
    slots:
      - group: 2
        link_indices: "1"
      - group: 3
        link_indices: "1,3,5"
substituents:
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [1, 2, 3]
  - file_path: "{water.as_posix()}"
    label: OH
    link_index: 1
    groups: [3]
""",
    )
    job = build_iterate_job_from_config_path(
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
    iterate_configs_directory: Path,
    tmp_path: Path,
    caplog,
):
    """0 remaining combinations logs a warning and writes a normal report."""
    job = build_iterate_job(
        iterate_configs_directory,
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
    report_text = Path(summary.summary_path).read_text(encoding="utf-8")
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
    iterate_input_directory: Path,
    tmp_path: Path,
    caplog,
):
    """Clean 0-combination merged rerun removes stale XYZ and logs warning."""
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    config_path = write_text_file(
        tmp_path / "stale_cleanup.yaml",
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
  - file_path: "{benzene.as_posix()}"
    label: "benzene"
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: "1"

substituents:
  - file_path: "{methane.as_posix()}"
    label: "Me"
    link_index: 1
    groups: [1]
""",
    )

    first_job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=1,
    )
    first_job.folder = str(tmp_path)
    first_job.run()
    first_summary = first_job.run_summary
    assert first_summary is not None
    assert first_summary.exit_code == 0
    assert first_summary.structures_written == 1
    assert Path(first_job.outputfile).exists()
    assert first_job.is_complete() is True
    assert list(tmp_path.glob("bk.*")) == []

    rerun_job = build_iterate_job_from_config_path(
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
        rerun_job.run()
    rerun_summary = rerun_job.run_summary

    assert rerun_summary is not None
    assert rerun_summary.exit_code == 0
    assert rerun_summary.total == 0
    assert rerun_summary.structures_written == 0
    assert rerun_summary.error_codes == []
    assert rerun_summary.output_paths == []
    assert not Path(rerun_job.outputfile).exists()
    assert any(
        "Backed up stale output file" in message for message in caplog.messages
    )
    backup_dirs = list(tmp_path.glob("bk.*"))
    assert len(backup_dirs) == 1
    assert (backup_dirs[0] / Path(first_job.outputfile).name).is_file()
    assert (backup_dirs[0] / Path(first_job.reportfile).name).is_file()
    assert rerun_summary.summary_path is not None
    report_text = Path(rerun_summary.summary_path).read_text(encoding="utf-8")
    assert "Minimum substituted sites: 4" in report_text
    assert "Total combinations:      0" in report_text
    assert "Structures written:      0" in report_text
    assert "Normal termination of CHEMSMART Iterate" in report_text
    assert rerun_job.is_complete() is True


def test_iterate_zero_combinations_input_error_preserves_stale_merged_xyz(
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Input-error 0-combination runs preserve pre-existing merged XYZ."""
    missing = tmp_path / "missing.xyz"
    methane = iterate_input_directory / "methane.xyz"
    config_path = write_text_file(
        tmp_path / "missing_skeleton_rerun.yaml",
        f"""\
skeletons:
  - file_path: "{missing.as_posix()}"
    label: "missing_skel"
    slots:
      - group: 1
        link_indices: "1"

substituents:
  - file_path: "{methane.as_posix()}"
    label: "Me"
    link_index: 1
    groups: [1]
""",
    )
    job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
    )
    job.folder = str(tmp_path)
    stale_xyz = Path(job.outputfile)
    stale_content = "stale merged xyz content\n"
    stale_xyz.write_text(stale_content, encoding="utf-8")

    summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 1
    assert summary.total == 0
    assert summary.input_error_count > 0
    assert ERROR_CODE_INPUT in summary.error_codes
    assert stale_xyz.exists()
    assert stale_xyz.read_text(encoding="utf-8") == stale_content
    assert job.is_complete() is False


def test_iterate_zero_combinations_zip_rerun_backs_up_stale_zip_only(
    iterate_jobrunner,
    iterate_configs_directory: Path,
    tmp_path: Path,
    caplog,
):
    """ZIP 0-combination rerun backs up stale .zip without touching .xyz."""
    unrelated_xyz = tmp_path / "benzene_1Me.xyz"
    existing_content = "unrelated xyz content\n"
    unrelated_xyz.write_text(existing_content, encoding="utf-8")

    job = build_iterate_job(
        iterate_configs_directory,
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=4,
        output_mode="zip",
    )
    job.folder = str(tmp_path)
    stale_zip = Path(job.outputfile)
    stale_zip.write_bytes(b"stale zip payload")

    with caplog.at_level(logging.WARNING):
        summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 0
    assert summary.total == 0
    assert summary.structures_written == 0
    assert not stale_zip.exists()
    assert unrelated_xyz.exists()
    assert unrelated_xyz.read_text(encoding="utf-8") == existing_content
    backup_dirs = list(tmp_path.glob("bk.*"))
    assert len(backup_dirs) == 1
    assert (backup_dirs[0] / stale_zip.name).read_bytes() == (
        b"stale zip payload"
    )
    assert any(
        "Backed up stale output file" in message for message in caplog.messages
    )
    assert job.is_complete() is True


def test_iterate_zero_combinations_stale_remove_oserror_writes_error_report(
    iterate_jobrunner,
    iterate_configs_directory: Path,
    tmp_path: Path,
    monkeypatch,
):
    """OSError during stale output backup writes an abnormal error report."""
    import shutil

    job = build_iterate_job(
        iterate_configs_directory,
        "combination_traversal.yaml",
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=4,
    )
    job.folder = str(tmp_path)
    stale_xyz = Path(job.outputfile)
    stale_xyz.write_text("stale merged xyz content\n", encoding="utf-8")

    real_move = shutil.move

    def fail_move(src, dst, *args, **kwargs):
        if os.path.abspath(src) == os.path.abspath(job.outputfile):
            raise PermissionError("cannot back up stale merged output")
        return real_move(src, dst, *args, **kwargs)

    monkeypatch.setattr(shutil, "move", fail_move)

    writer = IterateOutputWriter(job)
    with pytest.raises(
        PermissionError, match="cannot back up stale merged output"
    ):
        writer.remove_stale_output()

    summary = iterate_jobrunner.run(job)

    assert summary.exit_code == 1
    assert ERROR_CODE_INTERNAL in summary.error_codes
    assert stale_xyz.exists()
    assert summary.summary_path is not None
    report_text = Path(summary.summary_path).read_text(encoding="utf-8")
    assert "cannot back up stale merged output" in report_text
    assert ERROR_CODE_INTERNAL in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text
    assert job.is_complete() is False


def test_iterate_independent_and_global_combination_modes(
    iterate_jobrunner,
    iterate_configs_directory: Path,
    tmp_path: Path,
):
    """Global mode adds the cross-group structure to independent results."""
    # [sterp 1] : Prepare a label map for independent and global mode outputs.
    labels_by_mode = {}

    # [sterp 2] : Generate combinations for each mode from the two-slot
    # fixture.
    for mode in ("independent", "global"):
        job = build_iterate_job(
            iterate_configs_directory,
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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """YAML validation accepts slots whose groups share skeleton position 2."""
    # [sterp 1] : Write overlapping slots [1, 2] and [2, 3] for two groups.
    config_path = write_overlapping_slot_config(
        tmp_path, iterate_input_directory
    )

    # [sterp 2] : Validate the YAML without rejecting the shared physical site.
    config = validate_yaml_config(
        yaml.safe_load(config_path.read_text(encoding="utf-8")),
        str(config_path),
    )

    slots = config["skeletons"][0]["slots"]

    # [sterp 3] : Confirm both slots retain their original link-index lists.
    assert [slot["link_indices"] for slot in slots] == [[1, 2], [2, 3]]


def test_iterate_global_overlapping_slots_use_physical_positions_once(
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Global mode merges overlapping slot candidates by link index."""
    # [sterp 1] : Build the overlap fixture in global mode with shared site 2.
    config_path = write_overlapping_slot_config(
        tmp_path, iterate_input_directory
    )
    job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="global",
    )

    # [sterp 2] : Generate global position choices across both slot groups.
    _, combinations, input_errors, attachment_sites = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Collect candidates per physical site and reject duplicate
    # occupancy.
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

    # [sterp 4] : Confirm 11 non-empty combinations and merged site-2
    # candidates.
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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Independent mode expands each overlapping slot group separately."""
    # [sterp 1] : Build the overlap fixture in independent combination mode.
    config_path = write_overlapping_slot_config(
        tmp_path, iterate_input_directory
    )
    job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        combination_mode="independent",
    )

    # [sterp 2] : Generate combinations as the union of per-group expansions.
    _, combinations, input_errors, _ = (
        iterate_jobrunner._generate_combinations(job)
    )

    # [sterp 3] : Confirm OH-only and Me-only group products are not
    # cross-combined.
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
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Verify identity deduplication across overlapping substituent groups."""
    # [sterp 1] : Build overlap YAML where the same Me substituent belongs to
    # both groups.
    config_path = write_overlapping_slot_config(
        tmp_path,
        iterate_input_directory,
        f"same_substituent_{combination_mode}.yaml",
        shared_substituent=True,
    )
    job = build_iterate_job_from_config_path(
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

    # [sterp 3] : Confirm duplicate labels and structured assignments are
    # deduped.
    assert input_errors == []
    assert len(labels) == len(set(labels))
    assert set(labels) == expected_labels
    assert {iterate_assignment_signature(combo) for combo in combinations} == (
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
    """YAML index validation rejects duplicate or non-strict-int entries."""
    # [sterp 1] : Use the parameterized duplicate, bool, float, or mixed-list
    # index.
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
    # [sterp 1] : Construct combinations with controlled identity-field
    # variations.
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

    # [sterp 3] : Confirm assignment order does not change the physical
    # signature.
    assert base_combination.label == reversed_order.label
    assert base_signature == reversed_signature

    # [sterp 4] : Confirm identical identity fields describe the same
    # combination.
    assert base_combination.label == same_physical_identity.label
    assert base_signature == same_physical_signature

    # [sterp 5] : Confirm skeleton and assignment identity fields are
    # distinguished.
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
    text = make_minimal_iterate_report(
        max_value, min_substituted_sites=min_value
    ).render()

    assert expected_min_text in text
    assert expected_max_text in text
    assert "Normal termination of CHEMSMART Iterate" in text


def test_iterate_error_report_renders_max_substituted_sites():
    """Error reports keep both min and max substituted-site bounds."""
    text = make_minimal_iterate_report(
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

    report_lines = [
        "CHEMSMART ITERATE JOB REPORT\n",
        (
            " Configuration fingerprint: "
            f"{job.settings.configuration_fingerprint}\n"
        ),
        " Output mode: merged\n",
    ]
    if report_min is not None:
        report_lines.append(f" Minimum substituted sites: {report_min}\n")
    if report_max is not None:
        report_lines.append(f" Maximum substituted sites: {report_max}\n")
    report_lines += [
        " Structures written: 0\n",
        " Normal termination of CHEMSMART Iterate at 2026-01-01 00:00:00.\n",
    ]
    Path(job.reportfile).write_text("".join(report_lines), encoding="utf-8")

    assert job.is_complete() is expected


def test_iterate_cli_zip_output(
    iterate_configs_directory: Path,
    iterate_expected_output_directory: Path,
    tmp_path: Path,
):
    """ZIP output mode writes deflated per-combination XYZ archive entries."""
    archive_dir = tmp_path / "zip_run"
    archive_dir.mkdir()
    archive_stem = archive_dir / "library"

    result = CliRunner().invoke(
        run,
        [
            "--num-cores",
            "1",
            "iterate",
            "yaml",
            "-f",
            str(iterate_configs_directory / "etkdg_generation.yaml"),
            "-cm",
            "global",
            "--output-mode",
            "zip",
            "-o",
            str(archive_stem),
        ],
        obj={},
    )

    assert result.exit_code == 0, result.output
    zip_path = archive_stem.with_suffix(".zip")
    assert zip_path.is_file()
    assert list(archive_dir.glob("*.xyz")) == []

    actual = read_iterate_zip(zip_path)
    expected = read_iterate_xyz(
        iterate_expected_output_directory / "etkdg_generation.xyz"
    )
    assert list(actual) == list(expected)
    assert set(actual) == GENERATION_LABELS
    assert_iterate_structures_match(
        actual,
        expected,
        atol=1.5e-2,
        core_atom_count=10,
        core_atol=5e-5,
    )

    report_path = archive_dir / "etkdg_generation_iterate.out"
    assert report_path.is_file()
    report_text = report_path.read_text(encoding="utf-8")
    assert "Output mode:             zip" in report_text
    assert f"Output path:             {zip_path}" in report_text
    assert "ZIP archive mapping:" in report_text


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
    config = make_iterate_direct_config(tmp_path)
    config["substituents"][0].update(options)
    # Normalized configs include path metadata, so validate the input fields
    # only.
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
def test_iterate_quality_mode_cli_overrides_yaml(
    mode,
    iterate_configs_directory: Path,
    tmp_path,
    monkeypatch,
):
    """CLI selection reaches the analyzer; omitted options preserve YAML."""
    captured = capture_iterate_jobs(monkeypatch)
    jlgo_yaml = iterate_configs_directory / "jlgo_generation.yaml"
    config = yaml.safe_load(jlgo_yaml.read_text(encoding="utf-8"))
    config["algorithm"]["options"] = {"quality_mode": "warn"}
    path = tmp_path / "quality.yaml"
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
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
    iterate_configs_directory: Path,
    tmp_path,
    monkeypatch,
):
    """Worker diagnostics retain their combination label in the .out report."""
    from types import SimpleNamespace

    runner_module = importlib.import_module("chemsmart.jobs.iterate.runner")
    job = build_iterate_job_from_config_path(
        iterate_configs_directory / "jlgo_generation.yaml",
        iterate_jobrunner,
        tmp_path,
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
    report = make_minimal_iterate_report(None)
    report.results = [result]
    rendered = report.render()
    assert combinations[0].label in rendered
    assert "WARNING: quality checks failed" in rendered
    assert "min_nonbond: 1.8" in rendered


def test_iterate_analyzer_base_contract_and_option_normalization(
    iterate_input_directory: Path,
):
    """Analyzers inherit IterateAnalyzer, use 0-based links, reset state."""
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.analyzer import IterateAnalyzer
    from chemsmart.jobs.iterate.etkdg import IterateETKDGAnalyzer
    from chemsmart.jobs.iterate.iterate import (
        SkeletonPreprocessor,
        SubstituentPreprocessor,
    )
    from chemsmart.jobs.iterate.jlgo import IterateJointLagrangeAnalyzer
    from chemsmart.jobs.iterate.settings import (
        ETKDG_FORCE_FIELDS,
        JLGO_QUALITY_MODES,
        validate_algorithm_options,
    )

    assert JLGO_QUALITY_MODES == ("strict", "warn", "off")
    assert ETKDG_FORCE_FIELDS == ("none", "uff", "mmff94", "mmff94s")
    assert validate_algorithm_options("etkdg", {"force_field": "MMFF94S"}) == {
        "force_field": "mmff94s"
    }

    with pytest.raises(TypeError):
        IterateAnalyzer(None, [])

    assert issubclass(IterateETKDGAnalyzer, IterateAnalyzer)
    assert issubclass(IterateJointLagrangeAnalyzer, IterateAnalyzer)

    raw_skeleton = Molecule.from_filepath(
        str(iterate_input_directory / "benzene.xyz")
    )
    raw_sub = Molecule.from_filepath(
        str(iterate_input_directory / "methane.xyz")
    )
    skeleton, skel_map = SkeletonPreprocessor(raw_skeleton, [3]).run()
    sub, sub_map = SubstituentPreprocessor(raw_sub, 1).run()

    for analyzer_cls, options in (
        (IterateETKDGAnalyzer, {"num_conformers": 1}),
        (IterateJointLagrangeAnalyzer, {"max_starts": 2}),
    ):
        empty = analyzer_cls(None, [])
        assert empty.substituents == []
        assert empty.quality_details == {}

        analyzer = analyzer_cls(
            skeleton,
            [(sub, skel_map[3], sub_map[1])],
            options=options,
        )
        assert analyzer.substituents == [
            (sub, skel_map[3] - 1, sub_map[1] - 1)
        ]
        assert analyzer.quality_details == {}
        analyzer.quality_details = {"stale": True}
        product_mol = analyzer.run()
        assert product_mol is not None
        assert "stale" not in analyzer.quality_details


@pytest.mark.parametrize("algorithm_name", ["etkdg", "jlgo"])
def test_iterate_real_gaussian_files_and_electronic_state_resolution(
    algorithm_name: str,
    iterate_input_directory: Path,
    caplog,
):
    """Real .gjf/.log/.com inputs sum charges and enforce spin parity."""
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.iterate import (
        SkeletonPreprocessor,
        SubstituentPreprocessor,
    )
    from chemsmart.jobs.iterate.settings import (
        get_algorithm_spec,
        resolve_algorithm_config,
    )

    spec = get_algorithm_spec(algorithm_name)
    options = resolve_algorithm_config(
        cli_algorithm_name=algorithm_name,
        cli_options=(
            {"num_conformers": 1}
            if algorithm_name == "etkdg"
            else {"max_starts": 2}
        ),
    ).options

    carbene = Molecule.from_filepath(
        str(iterate_input_directory / "carbene2_opt.gjf")
    )
    methanol = Molecule.from_filepath(
        str(iterate_input_directory / "ome_opt.log")
    )
    pyridinium = Molecule.from_filepath(
        str(iterate_input_directory / "pyridinium.com")
    )
    assert (len(carbene), carbene.charge, carbene.multiplicity) == (27, 0, 1)
    assert (len(methanol), methanol.charge, methanol.multiplicity) == (6, 0, 1)
    assert (len(pyridinium), pyridinium.charge, pyridinium.multiplicity) == (
        12,
        1,
        1,
    )

    ome_sub, ome_map = SubstituentPreprocessor(methanol, 1).run()
    pyr_sub, pyr_sub_map = SubstituentPreprocessor(pyridinium, 4).run()

    # 1. Saturated aromatic C4 of carbene (.gjf, 0 1) + cleaved OMe (.log, 0 1)
    skel_c4, map_c4 = SkeletonPreprocessor(carbene, [4]).run()
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        neutral_prod = spec.analyzer_builder(
            options, skel_c4, [(ome_sub, map_c4[4], ome_map[1])]
        ).run()
    assert neutral_prod is not None
    assert len(neutral_prod) == 31
    assert neutral_prod.charge == 0
    assert neutral_prod.multiplicity == 1
    assert not caplog.records

    # 2. +1 charge summation: pyridinium (.com, 1 1) + cleaved OMe (.log, 0 1)
    pyr_skel, pyr_skel_map = SkeletonPreprocessor(
        pyridinium, [4], skeleton_indices=[1, 2, 3, 4, 5, 6]
    ).run()
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        cation_prod = spec.analyzer_builder(
            options, pyr_skel, [(ome_sub, pyr_skel_map[4], ome_map[1])]
        ).run()
    assert cation_prod is not None
    assert len(cation_prod) == 16
    assert cation_prod.charge == 1
    assert cation_prod.multiplicity == 1
    assert not caplog.records

    # 3. +2 charge summation: pyridinium (+1) + pyridinium (+1)
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        dication_prod = spec.analyzer_builder(
            options,
            pyr_skel,
            [(pyr_sub, pyr_skel_map[4], pyr_sub_map[4])],
        ).run()
    assert dication_prod is not None
    assert len(dication_prod) == 22
    assert dication_prod.charge == 2
    assert dication_prod.multiplicity == 1
    assert not caplog.records

    # 4. Unsaturated singlet carbene C21 + cleaved OMe -> odd electron parity
    skel_c21, map_c21 = SkeletonPreprocessor(carbene, [21]).run()
    assert len(skel_c21) == 27
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        parity_prod = spec.analyzer_builder(
            options, skel_c21, [(ome_sub, map_c21[21], ome_map[1])]
        ).run()
    assert parity_prod is not None
    assert len(parity_prod) == 32
    assert parity_prod.charge == 0
    assert parity_prod.multiplicity is None
    assert any(
        "inconsistent with electron count" in rec.message
        for rec in caplog.records
    )


def test_iterate_electronic_state_warnings_and_validation(
    iterate_input_directory: Path,
    caplog,
):
    """Mixed None charges and multiplicity > 1 warn; invalid mult raises."""
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.etkdg import IterateETKDGAnalyzer
    from chemsmart.jobs.iterate.iterate import (
        SkeletonPreprocessor,
        SubstituentPreprocessor,
    )

    pyridinium = Molecule.from_filepath(
        str(iterate_input_directory / "pyridinium.com")
    )
    methane = Molecule.from_filepath(
        str(iterate_input_directory / "methane.xyz")
    )
    pyr_skel, pyr_map = SkeletonPreprocessor(pyridinium, [4]).run()
    me_sub, me_map = SubstituentPreprocessor(methane, 1).run()

    # Mixed known charge (+1) and unknown XYZ charge (None) -> warning + None
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        mixed_prod = IterateETKDGAnalyzer(
            pyr_skel,
            [(me_sub, pyr_map[4], me_map[1])],
            options={"num_conformers": 1},
        ).run()
    assert mixed_prod is not None
    assert mixed_prod.charge is None
    assert mixed_prod.multiplicity is None
    assert any("mixed known and unknown" in msg for msg in caplog.messages)

    # Open-shell fragment (multiplicity > 1) -> warning + None (does not raise)
    doublet_sub = me_sub.copy()
    doublet_sub.charge = 0
    doublet_sub.multiplicity = 2
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        open_shell_prod = IterateETKDGAnalyzer(
            pyr_skel,
            [(doublet_sub, pyr_map[4], me_map[1])],
            options={"num_conformers": 1},
        ).run()
    assert open_shell_prod is not None
    assert open_shell_prod.charge == 1
    assert open_shell_prod.multiplicity is None
    assert any("multiplicity > 1" in msg for msg in caplog.messages)

    # Invalid multiplicity (bool or < 1) -> ValueError
    for bad_mult in (True, False, 0, -1):
        bad_sub = me_sub.copy()
        bad_sub.charge = 0
        bad_sub.multiplicity = bad_mult
        analyzer = IterateETKDGAnalyzer(
            pyr_skel, [(bad_sub, pyr_map[4], me_map[1])]
        )
        with pytest.raises(ValueError, match="multiplicity"):
            analyzer._resolve_electronic_state(
                list(pyr_skel.chemical_symbols)
                + list(bad_sub.chemical_symbols)
            )

    # Invalid fragment charge (float, str, bool) -> ValueError
    for bad_charge in (0.5, "0", True, False):
        bad_sub = me_sub.copy()
        bad_sub.charge = bad_charge
        bad_sub.multiplicity = 1
        analyzer = IterateETKDGAnalyzer(
            pyr_skel, [(bad_sub, pyr_map[4], me_map[1])]
        )
        with pytest.raises(ValueError, match="charge"):
            analyzer._resolve_electronic_state(
                list(pyr_skel.chemical_symbols)
                + list(bad_sub.chemical_symbols)
            )

    # NumPy integer charges sum cleanly to native Python int
    np_skel = pyr_skel.copy()
    np_skel.charge = np.int64(1)
    np_pyr_sub = pyr_skel.copy()
    np_pyr_sub.charge = np.int64(1)
    np_analyzer = IterateETKDGAnalyzer(
        np_skel, [(np_pyr_sub, pyr_map[4], pyr_map[4])]
    )
    resolved_charge, resolved_mult = np_analyzer._resolve_electronic_state(
        list(np_skel.chemical_symbols) + list(np_pyr_sub.chemical_symbols)
    )
    assert resolved_charge == 2
    assert type(resolved_charge) is int
    assert resolved_mult == 1


def test_skeleton_preprocessor_skips_protected_branch_and_preserves_state(
    monkeypatch,
):
    """Protected smaller branches stay intact; frozen/charge/mult survive."""
    import networkx as nx

    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.iterate import SkeletonPreprocessor

    # Atom 1 (C, link) is saturated with 4 single bonds:
    # - atom 2 (H, 1-atom branch)
    # - atom 3-4 (O-H, 2-atom branch)
    # - atom 5 (C) and atom 6 (C) forming a ring 0-4-5-0 (0-based)
    graph = nx.Graph([(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 0)])
    molecule = Molecule(
        symbols=["C", "H", "O", "H", "C", "C"],
        positions=np.arange(18, dtype=float).reshape(6, 3),
        charge=-1,
        multiplicity=2,
        frozen_atoms=[-1, 0, -1, 0, -1, 0],
    )
    monkeypatch.setattr(Molecule, "to_graph", lambda self: graph)

    # Unprotected: smallest branch is atom 2 (1-based H, size 1)
    unprotected, unprotected_map = SkeletonPreprocessor(molecule, [1]).run()
    assert unprotected_map == {1: 1, 3: 2, 4: 3, 5: 4, 6: 5}
    assert unprotected.charge == -1
    assert unprotected.multiplicity == 2
    assert list(unprotected.frozen_atoms) == [-1, -1, 0, -1, 0]

    # Protecting atom 2 via skeleton_indices forces removal of 2-atom O-H (3,4)
    protected, protected_map = SkeletonPreprocessor(
        molecule, [1], skeleton_indices=[1, 2, 5, 6]
    ).run()
    assert protected_map == {1: 1, 2: 2, 5: 3, 6: 4}
    assert protected.chemical_symbols == ["C", "H", "C", "C"]
    assert protected.charge == -1
    assert protected.multiplicity == 2
    assert list(protected.frozen_atoms) == [-1, 0, -1, 0]
    # Original molecule is untouched
    assert len(molecule) == 6
    assert list(molecule.frozen_atoms) == [-1, 0, -1, 0, -1, 0]


@pytest.mark.parametrize(
    "cli_extra_args",
    [
        pytest.param(["--separate-outputs"], id="removed-separate-outputs"),
        pytest.param(
            ["--no-separate-outputs"], id="removed-no-separate-outputs"
        ),
        pytest.param(["-d", "out_dir"], id="removed-short-directory"),
        pytest.param(["--directory", "out_dir"], id="removed-long-directory"),
        pytest.param(
            ["-o", "wrong.zip"], id="default-merged-rejects-zip-suffix"
        ),
        pytest.param(
            ["--output-mode", "merged", "-o", "wrong.zip"],
            id="explicit-merged-rejects-zip-suffix",
        ),
        pytest.param(
            ["--output-mode", "zip", "-o", "wrong.xyz"],
            id="zip-rejects-xyz-suffix",
        ),
        pytest.param(["-o", "   "], id="blank-outputfile"),
        pytest.param(["-o", "nested/"], id="trailing-slash-outputfile"),
        pytest.param(["-o", ".xyz"], id="bare-xyz-suffix"),
        pytest.param(["--output-mode", "zip", "-o", ".zip"], id="bare-zip"),
    ],
)
def test_iterate_cli_rejects_removed_and_conflicting_output_options(
    iterate_configs_directory: Path,
    cli_extra_args: list[str],
):
    """Removed legacy flags and conflicting -o extensions exit with code 2."""
    config_file = str(iterate_configs_directory / "single_generation.yaml")
    result = CliRunner().invoke(
        run,
        ["iterate", "yaml", "-f", config_file, *cli_extra_args],
        obj={},
    )
    assert result.exit_code == 2, result.output


def test_iterate_job_rejects_directory_and_conflicting_output_options(
    iterate_configs_directory: Path,
    tmp_path: Path,
):
    """Existing directories and invalid output modes/extensions fail early."""
    config_file = str(iterate_configs_directory / "single_generation.yaml")
    existing_dir = tmp_path / "existing_dir"
    existing_dir.mkdir()
    dir_result = CliRunner().invoke(
        run,
        ["iterate", "yaml", "-f", config_file, "-o", str(existing_dir)],
        obj={},
    )
    assert dir_result.exit_code == 2, dir_result.output
    with pytest.raises(ValueError, match="not a directory"):
        IterateJob(outputfile=str(existing_dir))
    with pytest.raises(ValueError, match="conflicts with output_mode"):
        IterateJob(output_mode="zip", outputfile="bad.xyz")
    with pytest.raises(ValueError, match="Invalid output_mode"):
        IterateJob(output_mode="folder")


def test_iterate_configuration_fingerprint_invalidation_and_equivalences(
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Fingerprint tracks all generation inputs dynamically without caching."""
    skel_xyz = tmp_path / "benzene.xyz"
    sub_a_xyz = tmp_path / "methane.xyz"
    sub_b_xyz = tmp_path / "water.xyz"
    skel_src = iterate_input_directory / "benzene.xyz"
    sub_a_src = iterate_input_directory / "methane.xyz"
    sub_b_src = iterate_input_directory / "water.xyz"
    skel_xyz.write_text(skel_src.read_text(encoding="utf-8"), encoding="utf-8")
    sub_a_text = sub_a_src.read_text(encoding="utf-8")
    sub_b_text = sub_b_src.read_text(encoding="utf-8")
    sub_a_xyz.write_text(sub_a_text, encoding="utf-8")
    sub_b_xyz.write_text(sub_b_text, encoding="utf-8")

    yaml_path = write_text_file(
        tmp_path / "fp_test.yaml",
        f"""\
algorithm:
  name: etkdg
  options:
    num_conformers: 1
    random_seed: 42
    force_field: uff
skeletons:
  - file_path: "{skel_xyz.as_posix()}"
    label: "benzene"
    skeleton_indices: "1-6"
    link_index: "1,3"
substituents:
  - file_path: "{sub_a_xyz.as_posix()}"
    label: "Me"
    link_index: 1
    groups: [1]
  - file_path: "{sub_b_xyz.as_posix()}"
    label: "OH"
    link_index: 1
    groups: [1]
""",
    )

    base_job = build_iterate_job_from_config_path(
        yaml_path,
        iterate_jobrunner,
        tmp_path,
        min_substituted_sites=2,
        max_substituted_sites=2,
    )
    base_job.folder = str(tmp_path)
    base_fp = base_job.settings.configuration_fingerprint
    assert base_fp is not None and len(base_fp) == 64

    # Equivalent -E 2 vs -M 2 -X 2, explicit slots vs link_index,
    # uppercase force_field, and output_mode/resource changes match base_fp.
    exact_job = build_iterate_job_from_config_path(
        yaml_path,
        iterate_jobrunner,
        tmp_path,
        exact_substituted_sites=2,
        output_mode="zip",
    )
    exact_job.nprocs = 8
    exact_job.timeout = 999
    assert exact_job.settings.configuration_fingerprint == base_fp

    slots_yaml = write_text_file(
        tmp_path / "fp_slots.yaml",
        yaml_path.read_text(encoding="utf-8")
        .replace("force_field: uff", 'force_field: "UFF"')
        .replace(
            '    link_index: "1,3"',
            "    slots:\n      - group: 1\n        link_indices: [1, 3]",
        ),
    )
    slots_job = build_iterate_job_from_config_path(
        slots_yaml,
        iterate_jobrunner,
        tmp_path,
        exact_substituted_sites=2,
    )
    assert slots_job.settings.configuration_fingerprint == base_fp

    # Shuffling link_indices within a single slot preserves the fingerprint,
    # whereas swapping two distinct slots changes combination order and must
    # change the fingerprint.
    shuffled_intra_slot = slots_job.settings.copy()
    shuffled_intra_slot.skeleton_list[0]["slots"] = [
        {"group": 1, "link_indices": [3, 1]}
    ]
    assert shuffled_intra_slot.configuration_fingerprint == base_fp

    two_slots_forward = slots_job.settings.copy()
    two_slots_forward.skeleton_list[0]["slots"] = [
        {"group": 1, "link_indices": [1]},
        {"group": 2, "link_indices": [3]},
    ]
    two_slots_swapped = slots_job.settings.copy()
    two_slots_swapped.skeleton_list[0]["slots"] = [
        {"group": 2, "link_indices": [3]},
        {"group": 1, "link_indices": [1]},
    ]
    assert (
        two_slots_forward.configuration_fingerprint
        != two_slots_swapped.configuration_fingerprint
    )

    # Run base_job (merged) -> complete for merged, incomplete for zip.
    base_job.run()
    assert base_job.is_complete() is True
    assert exact_job.is_complete() is False

    # Stale merged<->zip protection: run zip with modified seed while old .xyz
    # remains on disk; switching back to merged must NOT skip stale .xyz!
    seed_yaml = write_text_file(
        tmp_path / "fp_test.yaml",
        yaml_path.read_text(encoding="utf-8").replace(
            "random_seed: 42", "random_seed: 7"
        ),
    )
    zip_new_seed_job = build_iterate_job_from_config_path(
        seed_yaml,
        iterate_jobrunner,
        tmp_path,
        exact_substituted_sites=2,
        output_mode="zip",
    )
    zip_new_seed_job.folder = str(tmp_path)
    assert zip_new_seed_job.settings.configuration_fingerprint != base_fp
    zip_new_seed_job.run()
    assert zip_new_seed_job.is_complete() is True
    assert Path(base_job.outputfile).is_file()

    merged_check_job = build_iterate_job_from_config_path(
        seed_yaml,
        iterate_jobrunner,
        tmp_path,
        exact_substituted_sites=2,
        output_mode="merged",
    )
    merged_check_job.folder = str(tmp_path)
    assert merged_check_job.is_complete() is False

    # Dynamic in-place input coordinate edit changes fingerprint immediately
    # on the SAME settings object (never cached) and invalidates completion.
    fp_before_xyz_edit = zip_new_seed_job.settings.configuration_fingerprint
    edited_lines = sub_a_xyz.read_text(encoding="utf-8").splitlines()
    edited_lines[-1] = "H 0.123456 0.234567 0.345678"
    sub_a_xyz.write_text("\n".join(edited_lines) + "\n", encoding="utf-8")
    assert (
        zip_new_seed_job.settings.configuration_fingerprint
        != fp_before_xyz_edit
    )
    assert zip_new_seed_job.is_complete() is False

    # Direct -subf swap, etkdg->jlgo switch, and YAML structural fields change
    # fingerprint.
    direct_ab = make_iterate_direct_config(
        tmp_path,
        skeleton_files=(str(skel_xyz),),
        skeleton_groups=("[1,3]",),
        substituent_files=(str(sub_a_xyz), str(sub_b_xyz)),
        substituent_indices=(1, 1),
        substituent_groups=("[1]", "[1]"),
    )
    direct_ba = make_iterate_direct_config(
        tmp_path,
        skeleton_files=(str(skel_xyz),),
        skeleton_groups=("[1,3]",),
        substituent_files=(str(sub_b_xyz), str(sub_a_xyz)),
        substituent_indices=(1, 1),
        substituent_groups=("[1]", "[1]"),
    )
    job_ab = build_iterate_job_from_standard_config(
        direct_ab, iterate_jobrunner, tmp_path
    )
    job_ba = build_iterate_job_from_standard_config(
        direct_ba, iterate_jobrunner, tmp_path
    )
    job_jlgo = build_iterate_job_from_standard_config(
        direct_ab,
        iterate_jobrunner,
        tmp_path,
        algorithm_config=resolve_algorithm_config(cli_algorithm_name="jlgo"),
    )
    assert (
        job_ab.settings.configuration_fingerprint
        != job_ba.settings.configuration_fingerprint
    )
    assert (
        job_ab.settings.configuration_fingerprint
        != job_jlgo.settings.configuration_fingerprint
    )

    # Corrupted bare-string index list or missing file returns None cleanly.
    corrupted = build_iterate_job_from_standard_config(
        direct_ab, iterate_jobrunner, tmp_path
    )
    corrupted.settings.substituent_list = [
        {**corrupted.settings.substituent_list[0], "link_index": "12"}
    ]
    assert corrupted.settings.configuration_fingerprint is None

    sub_b_xyz.unlink()
    assert job_ab.settings.configuration_fingerprint is None


def test_iterate_single_folder_backups_interrupts_disambiguation_and_rollback(
    iterate_jobrunner,
    iterate_configs_directory: Path,
    tmp_path: Path,
    monkeypatch,
):
    """Reruns use one bk.<ts>[_N] folder; interrupts and failures preserve."""
    from datetime import datetime
    from types import SimpleNamespace
    from unittest.mock import Mock

    import chemsmart.jobs.iterate.job as job_mod
    from chemsmart.jobs.iterate.output import (
        commit_output_temporary,
        open_output_temporary,
    )
    from chemsmart.jobs.iterate.report import ERROR_CODE_INTERRUPTED

    monkeypatch.setattr(
        job_mod,
        "datetime",
        SimpleNamespace(now=lambda: datetime(2026, 6, 15, 12, 30, 45)),
    )

    # 1. Fresh run creates zero bk.* directories.
    job1 = build_iterate_job(
        iterate_configs_directory,
        "single_generation.yaml",
        iterate_jobrunner,
        tmp_path,
    )
    job1.folder = str(tmp_path)
    job1.run()
    assert Path(job1.outputfile).is_file()
    assert Path(job1.reportfile).is_file()
    assert list(tmp_path.glob("bk.*")) == []

    # 2. Forced rerun backs up both .xyz and .out into bk.2026-06-15_12-30-45.
    job1.skip_completed = False
    job1.run()
    bk_first = tmp_path / "bk.2026-06-15_12-30-45"
    assert bk_first.is_dir()
    assert (bk_first / Path(job1.outputfile).name).is_file()
    assert (bk_first / Path(job1.reportfile).name).is_file()

    # 3. Same-second rerun disambiguates to bk.2026-06-15_12-30-45_1.
    job1.run()
    bk_second = tmp_path / "bk.2026-06-15_12-30-45_1"
    assert bk_second.is_dir()
    assert (bk_second / Path(job1.outputfile).name).is_file()
    assert (bk_second / Path(job1.reportfile).name).is_file()

    # 4. KeyboardInterrupt during rerun aborts spool, keeps existing .xyz in
    # place, and moves previous .out into bk.2026-06-15_12-30-45_2.
    preserved_xyz = Path(job1.outputfile).read_text(encoding="utf-8")
    monkeypatch.setattr(
        iterate_jobrunner,
        "run_combinations",
        Mock(side_effect=KeyboardInterrupt),
    )
    with pytest.raises(KeyboardInterrupt):
        iterate_jobrunner.run(job1)
    interrupt_report = Path(job1.reportfile).read_text(encoding="utf-8")
    assert ERROR_CODE_INTERRUPTED in interrupt_report
    assert "Exit code:                     130" in interrupt_report
    assert Path(job1.outputfile).read_text(encoding="utf-8") == preserved_xyz
    assert list(tmp_path.glob("*.spool")) == []
    bk_interrupt = tmp_path / "bk.2026-06-15_12-30-45_2"
    assert bk_interrupt.is_dir()
    assert (bk_interrupt / Path(job1.reportfile).name).is_file()
    assert not (bk_interrupt / Path(job1.outputfile).name).exists()

    # 5. commit_output_temporary rolls back backed-up target if os.replace
    # fails.
    rollback_target = tmp_path / "rollback_target.xyz"
    rollback_target.write_text("original content\n", encoding="utf-8")
    rollback_bk = str(tmp_path / "bk.rollback")
    descriptor, temp_path = open_output_temporary(str(rollback_target))
    with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
        handle.write("replacement content\n")

    real_replace = os.replace

    def fail_replace(src, dst):
        if os.path.abspath(src) == os.path.abspath(temp_path):
            raise OSError("simulated replace failure")
        return real_replace(src, dst)

    monkeypatch.setattr(os, "replace", fail_replace)
    with pytest.raises(OSError, match="simulated replace failure"):
        commit_output_temporary(
            temp_path,
            str(rollback_target),
            job=job1,
            backup_folder=rollback_bk,
        )
    assert rollback_target.read_text(encoding="utf-8") == "original content\n"


def test_iterate_zip_duplicate_label_marks_collision_as_write_failed(
    tmp_path: Path,
):
    """Duplicate <label>.xyz entry in zip mode marks second as WRITE FAILED."""
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.report import (
        STAGE_WRITE,
        STATUS_SUCCESS,
        STATUS_WRITE_FAILED,
        CombinationResult,
    )

    job = IterateJob(
        output_mode="zip", outputfile=str(tmp_path / "dup_labels")
    )
    job.folder = str(tmp_path)
    writer = IterateOutputWriter(job)
    mol = Molecule(symbols=["H"], positions=np.zeros((1, 3)))

    r1 = CombinationResult(
        combination_number=1,
        label="dup_combo",
        execution_status=STATUS_SUCCESS,
        molecule=mol,
    )
    r2 = CombinationResult(
        combination_number=2,
        label="dup_combo",
        execution_status=STATUS_SUCCESS,
        molecule=mol,
    )
    writer.consume(r1)
    writer.consume(r2)
    paths = writer.finalize([r1, r2])

    assert r1.execution_status == STATUS_SUCCESS
    assert r2.execution_status == STATUS_WRITE_FAILED
    assert r2.failure_stage == STAGE_WRITE
    assert "Duplicate ZIP archive entry" in (r2.error_message or "")
    assert paths == [str(tmp_path / "dup_labels.zip")]
    assert set(read_iterate_zip(paths[0])) == {"dup_combo"}


def test_iterate_report_file_dynamic_properties(tmp_path: Path):
    """IterateReportFile re-reads disk dynamically without FileMixin cache."""
    report_path = tmp_path / "dynamic_iterate.out"
    reader = IterateReportFile(report_path)

    assert reader.exists is False
    assert reader.normal_termination is False
    assert reader.configuration_fingerprint is None
    assert reader.output_mode is None
    assert reader.output_location is None
    assert reader.min_substituted_sites is None
    assert reader.max_substituted_sites is None
    assert reader.structures_written is None

    error_text = make_minimal_iterate_report(
        2,
        min_substituted_sites=1,
        error=True,
        configuration_fingerprint="abc123",
        output_mode="zip",
    ).render()
    report_path.write_text(error_text, encoding="utf-8")

    assert reader.exists is True
    assert reader.normal_termination is False
    assert reader.configuration_fingerprint == "abc123"
    assert reader.output_mode == "zip"
    assert reader.output_location is None
    assert reader.min_substituted_sites == 1
    assert reader.max_substituted_sites == 2
    assert reader.structures_written == 0

    normal_text = make_minimal_iterate_report(
        None,
        min_substituted_sites=3,
        error=False,
        configuration_fingerprint="def456",
        output_mode="merged",
        output_location=str(tmp_path / "out.xyz"),
    ).render()
    report_path.write_text(normal_text, encoding="utf-8")

    assert reader.normal_termination is True
    assert reader.configuration_fingerprint == "def456"
    assert reader.output_mode == "merged"
    assert reader.output_location == str(tmp_path / "out.xyz")
    assert reader.min_substituted_sites == 3
    assert reader.max_substituted_sites is None


def test_iterate_runner_show_worker_logs_and_job_constructor_strictness():
    """IterateJobRunner owns show_worker_logs; IterateJob rejects legacy kw."""
    runner_logger = logging.getLogger("chemsmart.jobs.iterate.runner")
    original_level = runner_logger.level
    try:
        runner_logger.setLevel(logging.INFO)
        auto_runner = IterateJobRunner()
        assert auto_runner.show_worker_logs is False

        runner_logger.setLevel(logging.DEBUG)
        assert auto_runner.show_worker_logs is True

        auto_runner.show_worker_logs = False
        assert auto_runner.show_worker_logs is False
        copied = auto_runner.copy()
        assert copied.show_worker_logs is False

        auto_runner.show_worker_logs = True
        runner_logger.setLevel(logging.WARNING)
        assert auto_runner.show_worker_logs is True

        auto_runner.show_worker_logs = None
        assert auto_runner.show_worker_logs is False
    finally:
        runner_logger.setLevel(original_level)

    with pytest.raises(TypeError, match="show_worker_logs"):
        IterateJobRunner(show_worker_logs=1)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="show_worker_logs"):
        auto_runner.show_worker_logs = "true"  # type: ignore[assignment]

    with pytest.raises(TypeError):
        IterateJob(**{"show_worker_logs": True})
    with pytest.raises(TypeError):
        IterateJob(**{"separate_outputs": True})


def test_iterate_algorithm_cli_option_maps_sync_and_jlgo_int_ranges(
    iterate_configs_directory: Path,
    monkeypatch,
):
    """CLI option maps match AlgorithmSpec 1-to-1 and JLGO enforces >= 1."""
    from chemsmart.cli.iterate.algorithms import (
        ALGORITHM_CLI_OPTION_MAPS,
        collect_cli_options,
    )
    from chemsmart.cli.iterate.iterate import iterate
    from chemsmart.jobs.iterate.settings import (
        available_algorithm_names,
        get_algorithm_spec,
    )

    assert set(ALGORITHM_CLI_OPTION_MAPS) == set(available_algorithm_names())

    for group_name in ("yaml", "direct"):
        parent_group = iterate.commands[group_name]
        for alg_name, option_map in ALGORITHM_CLI_OPTION_MAPS.items():
            spec = get_algorithm_spec(alg_name)
            assert set(option_map.values()) == set(spec.default_options)

            cmd = parent_group.commands[alg_name]
            click_options = {
                param.name: param
                for param in cmd.params
                if isinstance(param, click.Option)
            }
            assert set(click_options) == set(option_map)
            for param_name, spec_key in option_map.items():
                option = click_options[param_name]
                assert option.default is None
                default_val = spec.default_options[spec_key]
                if not isinstance(default_val, bool):
                    assert f"default: {default_val}" in (option.help or "")
                else:
                    assert "default:" in (option.help or "")

    with pytest.raises(ValueError, match="Unexpected CLI parameter"):
        collect_cli_options("etkdg", {"unexpected": 1})
    with pytest.raises(ValueError, match="Unknown CLI algorithm"):
        collect_cli_options("unknown", {})

    config_file = str(iterate_configs_directory / "single_generation.yaml")
    for flag in (
        "--link-sphere-samples",
        "--orientation-sphere-samples",
        "--axial-samples",
        "--candidate-pool-size",
        "--preselect",
        "--beam-width",
        "--max-starts",
        "--slsqp-maxiter",
    ):
        for bad_val in ("0", "-1"):
            res = CliRunner().invoke(
                run,
                [
                    "iterate",
                    "yaml",
                    "-f",
                    config_file,
                    "jlgo",
                    flag,
                    bad_val,
                ],
                obj={},
            )
            assert res.exit_code == 2, f"{flag}={bad_val}: {res.output}"

    captured = capture_iterate_jobs(monkeypatch)
    ok_res = CliRunner().invoke(
        run,
        [
            "iterate",
            "yaml",
            "-f",
            config_file,
            "etkdg",
            "--random-seed",
            "-1",
            "--max-iterations",
            "0",
        ],
        obj={},
    )
    assert ok_res.exit_code == 0, ok_res.output
    assert captured[-1].settings.algorithm_config.options["random_seed"] == -1
    assert (
        captured[-1].settings.algorithm_config.options["max_iterations"] == 0
    )


def test_iterate_analyzer_import_does_not_load_heavy_dependencies():
    """Subprocess import of analyzer/settings/utils loads no heavy deps."""
    import json
    import subprocess

    probe = (
        "import json, sys, chemsmart.jobs.iterate.analyzer, "
        "chemsmart.jobs.iterate.settings, chemsmart.utils.iterate; "
        "print(json.dumps([m for m in ('rdkit', 'scipy', 'networkx') "
        "if any(k == m or k.startswith(m + '.') for k in sys.modules)]))"
    )
    completed = subprocess.run(
        [sys.executable, "-c", probe],
        check=True,
        capture_output=True,
        text=True,
    )
    assert json.loads(completed.stdout.strip()) == []


def test_normalize_atom_index_and_index_list_contracts():
    """Two-layer index normalizers enforce 1-based bounds and native ints."""
    from chemsmart.utils.iterate import (
        normalize_atom_index,
        normalize_index_list,
    )

    assert normalize_atom_index(1) == 1
    assert type(normalize_atom_index(1)) is int
    np_res = normalize_atom_index(np.int64(4), max_index=4)
    assert np_res == 4 and type(np_res) is int

    for bad_type in (True, False, "1", 1.5, None, [1], (1,), {1}, b"1"):
        with pytest.raises(TypeError):
            normalize_atom_index(bad_type)

    for bad_val, bound in ((0, None), (-1, None), (np.int64(0), 5), (6, 5)):
        with pytest.raises(ValueError):
            normalize_atom_index(bad_val, max_index=bound)

    assert normalize_index_list(None) is None
    scalar_list = normalize_index_list(np.int64(3), max_index=5)
    assert scalar_list == [3] and type(scalar_list[0]) is int

    ordered = normalize_index_list((np.int64(3), 1, 3), max_index=4)
    assert ordered == [3, 1, 3]
    assert all(type(item) is int for item in ordered)

    unique_sorted = normalize_index_list(
        (np.int64(3), 1, 3), max_index=4, sort_unique=True
    )
    assert unique_sorted == [1, 3]
    assert normalize_index_list({3, 1}, sort_unique=True) == [1, 3]

    for bad_container in (True, False, "1,2", b"12", {"a": 1}, 2.5):
        with pytest.raises(TypeError):
            normalize_index_list(bad_container)

    with pytest.raises(TypeError):
        normalize_index_list([1, True])

    for bad_values, bound in (
        ([], None),
        ((), None),
        (set(), None),
        ([0], None),
        ([-2], None),
        ([1, 5], 4),
    ):
        with pytest.raises(ValueError):
            normalize_index_list(bad_values, max_index=bound)


def test_iterate_analyzer_normalizes_indices_and_accepts_numpy_int(
    iterate_input_directory: Path,
):
    """IterateAnalyzer rejects invalid indices and embeds np.int64 cleanly."""
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.etkdg import IterateETKDGAnalyzer
    from chemsmart.jobs.iterate.iterate import (
        SkeletonPreprocessor,
        SubstituentPreprocessor,
    )

    empty_analyzer = IterateETKDGAnalyzer(None, [])
    assert empty_analyzer.skeleton is None
    assert empty_analyzer.substituents == []

    benzene = Molecule.from_filepath(
        str(iterate_input_directory / "benzene.xyz")
    )
    methane = Molecule.from_filepath(
        str(iterate_input_directory / "methane.xyz")
    )
    skel, skel_map = SkeletonPreprocessor(benzene, [1]).run()
    sub, sub_map = SubstituentPreprocessor(methane, 1).run()

    with pytest.raises(ValueError, match="skeleton"):
        IterateETKDGAnalyzer(None, [(sub, 1, 1)])
    with pytest.raises(ValueError, match="substituent"):
        IterateETKDGAnalyzer(skel, [(None, 1, 1)])  # type: ignore[list-item]

    for bad_skel_idx, bad_sub_idx in (
        (0, 1),
        (-1, 1),
        (len(skel) + 1, 1),
        (1, 0),
        (1, -1),
        (1, len(sub) + 1),
    ):
        with pytest.raises(ValueError):
            IterateETKDGAnalyzer(skel, [(sub, bad_skel_idx, bad_sub_idx)])

    for bad_skel_idx, bad_sub_idx in (
        (True, 1),
        (1, False),
        ([1], 1),
        (1, "1"),
    ):
        with pytest.raises(TypeError):
            IterateETKDGAnalyzer(
                skel,
                [(sub, bad_skel_idx, bad_sub_idx)],  # type: ignore[arg-type]
            )

    np_analyzer = IterateETKDGAnalyzer(
        skel,
        [(sub, np.int64(skel_map[1]), np.int64(sub_map[1]))],
        options={"num_conformers": 1, "random_seed": 42},
    )
    _, stored_skel_idx, stored_sub_idx = np_analyzer.substituents[0]
    assert type(stored_skel_idx) is int
    assert type(stored_sub_idx) is int
    product_mol = np_analyzer.run()
    assert product_mol is not None
    assert len(product_mol) == len(skel) + len(sub)


def test_python_api_scalar_tuple_numpy_indices_succeed_without_mutation(
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Python-API scalar, tuple, and np.int64 configs run without mutation."""
    benzene_path = str(iterate_input_directory / "benzene.xyz")
    methane_path = str(iterate_input_directory / "methane.xyz")

    skel_shorthand = {
        "file_path": benzene_path,
        "label": "bz_short",
        "link_index": np.int64(1),
        "skeleton_indices": (
            np.int64(1),
            2,
            3,
            4,
            5,
            np.int64(6),
        ),
    }
    slot_dict = {
        "group": np.int64(2),
        "link_indices": (np.int64(1), np.int64(3)),
    }
    skel_slots = {
        "file_path": benzene_path,
        "label": "bz_slots",
        "skeleton_indices": (1, 2, 3, 4, 5, 6),
        "slots": (slot_dict,),
    }
    sub_entry = {
        "file_path": methane_path,
        "label": "Me",
        "link_index": np.int64(1),
        "groups": (np.int64(1), 2),
        "remove_branch_start": np.int64(2),
    }

    settings = IterateJobSettings(
        algorithm_config=resolve_algorithm_config(
            cli_algorithm_name="etkdg",
            cli_options={"num_conformers": 1, "random_seed": 42},
        ),
        max_substituted_sites=1,
    )
    settings.skeleton_list = [skel_shorthand, skel_slots]
    settings.substituent_list = [sub_entry]

    assert settings.configuration_fingerprint is not None
    job = IterateJob(
        settings=settings,
        jobrunner=iterate_jobrunner,
        nprocs=1,
        outputfile=str(tmp_path / "pyapi_out"),
    )
    job.folder = str(tmp_path)
    job.run()

    assert job.run_summary is not None
    assert job.run_summary.exit_code == 0
    assert job.run_summary.structures_written == 3
    assert set(read_iterate_xyz(Path(job.outputfile))) == {
        "bz_short_1Me",
        "bz_slots_1Me",
        "bz_slots_3Me",
    }
    assert job.is_complete() is True

    # Caller dicts and nested slot dicts must remain completely unmutated.
    assert type(skel_shorthand["link_index"]) is np.int64
    assert isinstance(skel_shorthand["skeleton_indices"], tuple)
    assert isinstance(skel_slots["slots"], tuple)
    assert skel_slots["slots"][0] is slot_dict
    assert type(slot_dict["group"]) is np.int64
    assert isinstance(slot_dict["link_indices"], tuple)
    assert type(sub_entry["link_index"]) is np.int64
    assert isinstance(sub_entry["groups"], tuple)
    assert type(sub_entry["remove_branch_start"]) is np.int64


@pytest.mark.parametrize(
    ("bad_skeleton", "bad_substituent"),
    [
        pytest.param({"link_index": 0}, {}, id="skel-zero-link"),
        pytest.param({"link_index": -1}, {}, id="skel-neg-link"),
        pytest.param({"link_index": True}, {}, id="skel-bool-link"),
        pytest.param({"slots": 123, "link_index": None}, {}, id="slots-int"),
        pytest.param({"slots": [], "link_index": None}, {}, id="slots-empty"),
        pytest.param(
            {"slots": ["bad"], "link_index": None}, {}, id="slots-nondict"
        ),
        pytest.param(
            {"slots": [{"group": 0, "link_indices": [1]}], "link_index": None},
            {},
            id="slot-zero-group",
        ),
        pytest.param(
            {"slots": [{"group": 1}], "link_index": None},
            {},
            id="slot-missing-links",
        ),
        pytest.param("not_a_dict", {}, id="skel-nondict-entry"),
        pytest.param({}, {"link_index": 0}, id="sub-zero-link"),
        pytest.param({}, {"link_index": False}, id="sub-bool-link"),
        pytest.param({}, {"link_index": {1, 2}}, id="sub-multi-set-link"),
        pytest.param({}, {"groups": []}, id="sub-empty-groups"),
        pytest.param(
            {}, {"remove_branch_start": 0}, id="sub-zero-branch-start"
        ),
    ],
)
def test_python_api_invalid_indices_produce_input_error_report_without_crash(
    bad_skeleton,
    bad_substituent,
    iterate_jobrunner,
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Malformed Python-API indices/slots classify as ITR-INPUT-001 cleanly."""
    from chemsmart.jobs.job import JobFailedError

    assert issubclass(IterateExecutionError, JobFailedError)
    benzene_path = str(iterate_input_directory / "benzene.xyz")
    methane_path = str(iterate_input_directory / "methane.xyz")

    skel_entry = (
        {
            "file_path": benzene_path,
            "label": "benzene",
            "link_index": 1,
            **bad_skeleton,
        }
        if isinstance(bad_skeleton, dict)
        else bad_skeleton
    )
    sub_entry = (
        {
            "file_path": methane_path,
            "label": "Me",
            "link_index": 1,
            "groups": [1],
            **bad_substituent,
        }
        if isinstance(bad_substituent, dict)
        else bad_substituent
    )

    settings = IterateJobSettings()
    settings.skeleton_list = [skel_entry]  # type: ignore[list-item]
    settings.substituent_list = [sub_entry]  # type: ignore[list-item]
    job = IterateJob(
        settings=settings,
        jobrunner=iterate_jobrunner,
        nprocs=1,
        outputfile=str(tmp_path / "bad_pyapi"),
    )
    job.folder = str(tmp_path)

    with pytest.raises(IterateExecutionError) as exc_info:
        job.run()

    summary = exc_info.value.summary
    assert summary.exit_code == 1
    assert summary.error_codes == [ERROR_CODE_INPUT]
    assert ERROR_CODE_INTERNAL not in summary.error_codes
    assert summary.summary_write_error is None
    assert summary.summary_path is not None
    report_text = Path(summary.summary_path).read_text(encoding="utf-8")
    assert ERROR_CODE_INPUT in report_text
    assert ERROR_CODE_INTERNAL not in report_text
    assert "Error termination of CHEMSMART Iterate" in report_text


def test_error_report_renders_unnormalized_entries_without_secondary_crash(
    iterate_jobrunner,
    tmp_path: Path,
):
    """_build_error_report formats raw malformed entries without crashing."""
    from datetime import datetime

    settings = IterateJobSettings()
    settings.skeleton_list = [  # type: ignore[assignment]
        "raw_non_dict_skeleton",
        {"label": "scalar_slots", "slots": 42},
        {
            "label": "weird_slots",
            "slots": ["bad_slot", {}, {"group": 1, "link_indices": {3, 1}}],
        },
    ]
    settings.substituent_list = [  # type: ignore[assignment]
        123,
        {"label": "scalar_sub", "link_index": 1, "groups": {2, 1}},
        {"label": "bool_sub", "link_index": False},
    ]
    job = IterateJob(settings=settings, jobrunner=iterate_jobrunner)
    job.folder = str(tmp_path)

    now = datetime(2026, 6, 15, 12, 0, 0)
    report = iterate_jobrunner._build_error_report(
        job,
        "deadbeef1234",
        now,
        now,
        0.05,
        "simulated internal error",
    )
    rendered = report.render()
    assert ERROR_CODE_INTERNAL in rendered
    assert "raw_non_dict_skeleton" in rendered
    assert "group N/A: [N/A]" in rendered
    assert "group 1: [1, 3]" in rendered
    assert "Link index:        1" in rendered
    assert "Link index:        False" in rendered


@pytest.mark.parametrize("subcommand", ["yaml", "direct"])
@pytest.mark.parametrize(
    "deprecated_flag",
    [
        pytest.param(["-ms", "2"], id="removed-ms"),
        pytest.param(["-mins", "2"], id="removed-mins"),
        pytest.param(["-maxs", "2"], id="removed-maxs"),
        pytest.param(["-es", "2"], id="removed-es"),
    ],
)
def test_iterate_cli_rejects_removed_substituted_sites_short_flags(
    subcommand: str,
    deprecated_flag: list[str],
    iterate_configs_directory: Path,
    iterate_input_directory: Path,
    monkeypatch,
):
    """Removed multi-letter flags fail with Click exit_code == 2."""
    captured_jobs = capture_iterate_jobs(monkeypatch)
    if subcommand == "yaml":
        base_args = [
            "iterate",
            "yaml",
            "-f",
            str(iterate_configs_directory / "combination_traversal.yaml"),
        ]
    else:
        base_args = [
            "iterate",
            "direct",
            "-skf",
            str(iterate_input_directory / "benzene.xyz"),
            "-skg",
            "[1,3,5]",
            "-subf",
            str(iterate_input_directory / "methane.xyz"),
            "-subi",
            "1",
            "-subg",
            "[1]",
        ]

    result = CliRunner().invoke(
        run,
        [*base_args, *deprecated_flag],
        obj={},
    )

    assert result.exit_code == 2
    assert "No such option" in result.output
    assert captured_jobs == []


@pytest.mark.parametrize(
    ("option_args", "expected_message"),
    [
        pytest.param(
            ["-E", "3", "-M", "1"],
            "Option '-E' / '--exact-substituted-sites' cannot be combined "
            "with '-M' / '--min-substituted-sites' or "
            "'-X' / '--max-substituted-sites'.",
            id="exact-conflicts-with-min",
        ),
        pytest.param(
            ["-M", "3", "-X", "2"],
            "Option '-M' / '--min-substituted-sites' (3) cannot be greater "
            "than '-X' / '--max-substituted-sites' (2).",
            id="min-exceeds-max",
        ),
    ],
)
def test_iterate_cli_substituted_sites_error_messages_name_new_short_flags(
    option_args: list[str],
    expected_message: str,
    iterate_configs_directory: Path,
    monkeypatch,
):
    """UsageError messages reference single-letter -E, -M, and -X options."""
    captured_jobs = capture_iterate_jobs(monkeypatch)
    result = CliRunner().invoke(
        run,
        [
            "iterate",
            "yaml",
            "-f",
            str(iterate_configs_directory / "combination_traversal.yaml"),
            *option_args,
        ],
        obj={},
    )

    assert result.exit_code == 2
    assert expected_message in result.output
    assert captured_jobs == []


def test_iterate_run_max_tasks_and_min_substituted_sites_short_flag_isolation(
    iterate_input_directory: Path,
    tmp_path: Path,
    monkeypatch,
):
    """Parent ``run -M 2`` and child ``iterate yaml -M 2 -X 3`` do not mix."""
    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    config_path = write_text_file(
        tmp_path / "isolation_cfg.yaml",
        f"""\
algorithm:
  name: etkdg
  options:
    num_conformers: 1
    random_seed: 42
    force_field: none
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: "benzene"
    skeleton_indices: "1-6"
    link_index: "1,3,5"
substituents:
  - file_path: "{methane.as_posix()}"
    label: "Me"
    link_index: 1
    groups: [1]
""",
    )
    output_base = tmp_path / "isolated_out"

    executed_jobs: list[IterateJob] = []
    real_run = IterateJob.run

    def recording_run(self, *args, **kwargs):
        executed_jobs.append(self)
        return real_run(self, *args, **kwargs)

    monkeypatch.setattr(IterateJob, "run", recording_run)

    ctx_obj: dict = {}
    result = CliRunner().invoke(
        run,
        [
            "--num-cores",
            "1",
            "-M",
            "2",
            "iterate",
            "yaml",
            "-f",
            str(config_path),
            "-M",
            "2",
            "-X",
            "3",
            "-o",
            str(output_base),
        ],
        obj=ctx_obj,
    )

    assert result.exit_code == 0, result.output
    assert ctx_obj["jobrunner"].cli_array_concurrency == 2
    assert len(executed_jobs) == 1
    job = executed_jobs[0]
    assert job.settings.min_substituted_sites == 2
    assert job.settings.max_substituted_sites == 3
    assert job.command_line is not None
    assert "--max-tasks 2" in job.command_line
    assert "--min-substituted-sites 2" in job.command_line
    assert "--max-substituted-sites 3" in job.command_line

    report_path = tmp_path / "isolation_cfg_iterate.out"
    assert report_path.is_file()
    report_text = report_path.read_text(encoding="utf-8")
    command_line = next(
        line
        for line in report_text.splitlines()
        if line.strip().startswith("Command:")
    )
    assert "--max-tasks 2" in command_line
    assert "--min-substituted-sites 2" in command_line
    assert "--max-substituted-sites 3" in command_line
    assert "Minimum substituted sites: 2" in report_text
    assert "Maximum substituted sites: 3" in report_text


def test_iterate_windows_nt_overwrite_zip_and_report_without_fchmod(
    iterate_input_directory: Path,
    iterate_jobrunner,
    tmp_path: Path,
    monkeypatch,
):
    """Simulated Windows (os.name=='nt') overwrites ZIP & report cleanly."""
    from datetime import datetime
    from types import SimpleNamespace
    from unittest.mock import Mock

    import chemsmart.jobs.iterate.job as job_mod
    import chemsmart.jobs.iterate.output as output_mod

    monkeypatch.setattr(
        job_mod,
        "datetime",
        SimpleNamespace(now=lambda: datetime(2026, 7, 1, 9, 0, 0)),
    )

    nt_os = SimpleNamespace(**vars(output_mod.os))
    monkeypatch.setattr(output_mod, "os", nt_os)
    monkeypatch.setattr(output_mod.os, "name", "nt")
    monkeypatch.setattr(output_mod.os, "O_BINARY", 0x8000, raising=False)
    fchmod_guard = Mock(
        side_effect=AssertionError("fchmod must not be called on Windows")
    )
    monkeypatch.setattr(output_mod.os, "fchmod", fchmod_guard, raising=False)

    observed_flags: list[int] = []
    real_open = os.open

    def nt_open(path, flags, mode=0o777):
        observed_flags.append(flags)
        host_flags = flags if os.name == "nt" else (flags & ~0x8000)
        return real_open(path, host_flags, mode)

    monkeypatch.setattr(output_mod.os, "open", nt_open)

    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    config_path = write_text_file(
        tmp_path / "win_zip.yaml",
        f"""\
algorithm:
  name: etkdg
  options:
    num_conformers: 1
    random_seed: 42
    force_field: none
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: "benzene"
    skeleton_indices: "1-6"
    link_index: "1"
substituents:
  - file_path: "{methane.as_posix()}"
    label: "Me"
    link_index: 1
    groups: [1]
""",
    )
    job = build_iterate_job_from_config_path(
        config_path,
        iterate_jobrunner,
        tmp_path,
        output_mode="zip",
        skip_completed=False,
    )
    job.folder = str(tmp_path)

    old_zip_bytes = b"pre-existing binary zip bytes\x00\x0a\xff"
    old_report_text = "pre-existing iterate report\n"
    Path(job.outputfile).write_bytes(old_zip_bytes)
    Path(job.reportfile).write_text(old_report_text, encoding="utf-8")

    job.run()

    fchmod_guard.assert_not_called()
    assert len(observed_flags) >= 2
    assert all((flag & 0x8000) == 0x8000 for flag in observed_flags)

    structures = read_iterate_zip(job.outputfile)
    assert set(structures) == {"benzene_1Me"}
    report_text = Path(job.reportfile).read_text(encoding="utf-8")
    assert "Normal termination of CHEMSMART Iterate" in report_text

    backup_dir = tmp_path / "bk.2026-07-01_09-00-00"
    assert backup_dir.is_dir()
    assert (backup_dir / Path(job.outputfile).name).read_bytes() == (
        old_zip_bytes
    )
    backup_report = backup_dir / Path(job.reportfile).name
    assert backup_report.read_text(encoding="utf-8") == old_report_text
    assert list(tmp_path.glob(".*.tmp")) == []


def test_open_output_temporary_and_finalize_cleanup_on_post_open_failure(
    tmp_path: Path,
    monkeypatch,
):
    """Post-os.open setup errors close the raw fd and delete the .tmp file."""
    from types import SimpleNamespace
    from unittest.mock import Mock

    import chemsmart.jobs.iterate.output as output_mod
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.report import (
        STAGE_WRITE,
        STATUS_SUCCESS,
        STATUS_WRITE_FAILED,
        CombinationResult,
    )

    existing_target = tmp_path / "existing.xyz"
    existing_target.write_text("keep original\n", encoding="utf-8")

    # 1. Failure during post-os.open setup inside open_output_temporary
    posix_os = SimpleNamespace(**vars(output_mod.os))
    monkeypatch.setattr(output_mod, "os", posix_os)
    monkeypatch.setattr(output_mod.os, "name", "posix")

    opened_fds: list[int] = []
    real_open = os.open

    def tracking_open(path, flags, mode=0o777):
        fd = real_open(path, flags, mode)
        opened_fds.append(fd)
        return fd

    monkeypatch.setattr(output_mod.os, "open", tracking_open)
    monkeypatch.setattr(
        output_mod.os,
        "fchmod",
        Mock(side_effect=OSError("simulated fchmod failure")),
        raising=False,
    )

    with pytest.raises(OSError, match="simulated fchmod failure"):
        output_mod.open_output_temporary(str(existing_target))

    assert len(opened_fds) == 1
    with pytest.raises(OSError):
        os.fstat(opened_fds[0])
    assert list(tmp_path.glob(".*.tmp")) == []
    assert existing_target.read_text(encoding="utf-8") == "keep original\n"

    # 2. Failure during os.fdopen in IterateOutputWriter.finalize
    opened_fds.clear()
    monkeypatch.setattr(output_mod.os, "name", "nt")
    monkeypatch.setattr(output_mod.os, "O_BINARY", 0, raising=False)
    monkeypatch.setattr(
        output_mod.os,
        "fchmod",
        Mock(side_effect=AssertionError("fchmod must not run on nt")),
        raising=False,
    )
    real_fdopen = os.fdopen

    def fail_output_fdopen(fd, mode="r", *args, **kwargs):
        if mode == "wb":
            raise OSError("simulated fdopen failure")
        return real_fdopen(fd, mode, *args, **kwargs)

    monkeypatch.setattr(output_mod.os, "fdopen", fail_output_fdopen)

    job = IterateJob(outputfile=str(existing_target))
    job.folder = str(tmp_path)
    writer = IterateOutputWriter(job)
    result = CombinationResult(
        combination_number=1,
        label="combo_1",
        execution_status=STATUS_SUCCESS,
        molecule=Molecule(symbols=["H"], positions=np.zeros((1, 3))),
    )
    writer.consume(result)
    paths = writer.finalize([result])

    assert paths == []
    assert result.execution_status == STATUS_WRITE_FAILED
    assert result.failure_stage == STAGE_WRITE
    assert len(opened_fds) == 1
    with pytest.raises(OSError):
        os.fstat(opened_fds[0])
    assert list(tmp_path.glob(".*.tmp")) == []
    assert list(tmp_path.glob("*.spool")) == []
    assert existing_target.read_text(encoding="utf-8") == "keep original\n"


def test_windows_pure_path_as_posix_and_utf8_yaml_config_loading(
    iterate_input_directory: Path,
    tmp_path: Path,
):
    """Windows backslash paths via .as_posix() and UTF-8 YAML load cleanly."""
    from chemsmart.cli.iterate.yaml_cmd import _load_yaml_config

    win_posix = PureWindowsPath(r"C:\Users\test\apple\benzene.xyz").as_posix()
    parsed = yaml.safe_load(f'skeletons:\n  - file_path: "{win_posix}"\n')
    assert (
        parsed["skeletons"][0]["file_path"]
        == "C:/Users/test/apple/benzene.xyz"
    )

    benzene = iterate_input_directory / "benzene.xyz"
    methane = iterate_input_directory / "methane.xyz"
    utf8_yaml = tmp_path / "utf8_arrow.yaml"
    utf8_content = (
        "# Template mapping: skeleton → substituent (UTF-8 comment)\n"
        "skeletons:\n"
        f'  - file_path: "{benzene.as_posix()}"\n'
        '    label: "benzene"\n'
        "    link_index: 1\n"
        "substituents:\n"
        f'  - file_path: "{methane.as_posix()}"\n'
        '    label: "Me"\n'
        "    link_index: 1\n"
        "    groups: [1]\n"
    )
    utf8_yaml.write_text(utf8_content, encoding="utf-8")
    loaded = _load_yaml_config(str(utf8_yaml))
    assert loaded["skeletons"][0]["label"] == "benzene"
    assert loaded["substituents"][0]["label"] == "Me"
