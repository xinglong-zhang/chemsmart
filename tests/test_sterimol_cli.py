"""Tests for ``chemsmart run sterimol`` and ``chemsmart sub sterimol``.

Reference values come from morfeus-ml 0.8.0 (Sterimol with RDKit radii, 36000
rotation vectors, L_value_uncorrected, and the same excluded atoms). L and B5
are analytical. B1 is sampled more coarsely here, so it has a wider tolerance.
"""

import json
import re

import pytest
from click.testing import CliRunner

from chemsmart.cli.sub import sub
from chemsmart.jobs.sterimol.runner import SterimolJobRunner
from tests.helpers import (
    assert_sterimol_matches,
    assert_uses_submitting_python,
    invoke_sterimol,
    run_generated_script_command,
    run_sterimol_to_json,
)

# Commands without -s read the user's configuration, which CI does not have
pytestmark = pytest.mark.usefixtures("chemsmart_templates_config")

MORFEUS_REFERENCE = {
    (2, 4): (5.75827, 1.76204, 3.85632),
    (4, 2): (4.43546, 2.11960, 3.38237),
    (4, 5): (3.93579, 1.88007, 3.47812),
    (2, 3): (3.23416, 1.70809, 2.24541),
}


class TestSterimolValues:
    @pytest.mark.parametrize("axis, reference", MORFEUS_REFERENCE.items())
    def test_auto_fragment_matches_morfeus(
        self, tmp_path, sterimol_halo_chain_xyz_file, axis, reference
    ):
        report = run_sterimol_to_json(
            tmp_path,
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            *axis,
            "--auto-fragment",
        )
        assert_sterimol_matches(report, reference)

    def test_explicit_atoms_match_auto_fragment(
        self, tmp_path, sterimol_halo_chain_xyz_file
    ):
        """Ranges are 1-based, and order and spacing do not matter."""
        report = run_sterimol_to_json(
            tmp_path,
            "--file",
            sterimol_halo_chain_xyz_file,
            "--axis",
            2,
            4,
            "--atoms",
            "15-17, 4-7",
        )
        assert report["selection"] == "explicit"
        assert report["substituent_atoms"] == [4, 5, 6, 7, 15, 16, 17]
        assert_sterimol_matches(report, MORFEUS_REFERENCE[(2, 4)])

    def test_explicit_atoms_work_for_a_ring_bond(
        self, tmp_path, sterimol_toluene_xyz_file
    ):
        """--atoms is the way to measure what auto-fragment refuses."""
        report = run_sterimol_to_json(
            tmp_path,
            "-f",
            sterimol_toluene_xyz_file,
            "--axis",
            2,
            3,
            "--atoms",
            "3-5,12,13",
        )
        assert report["substituent_atoms"] == [3, 4, 5, 12, 13]
        assert report["L"] > 0


class TestSterimolIndex:
    def test_default_is_the_last_structure(
        self, tmp_path, sterimol_trajectory_xyz_file
    ):
        args = [
            "-f",
            sterimol_trajectory_xyz_file,
            "--axis",
            2,
            4,
            "--auto-fragment",
        ]
        first = run_sterimol_to_json(tmp_path, *args, "-i", 1)
        second = run_sterimol_to_json(tmp_path, *args, "-i", 2)
        default = run_sterimol_to_json(tmp_path, *args)

        assert_sterimol_matches(first, MORFEUS_REFERENCE[(2, 4)])
        assert default["B5"] == pytest.approx(second["B5"])
        assert default["B5"] != pytest.approx(first["B5"], abs=1e-3)

    def test_several_structures_write_one_report_each(
        self, tmp_path, monkeypatch, sterimol_trajectory_xyz_file
    ):
        """As in every program, each selected structure is its own job,
        labelled <name>_idx<N>_<axis>."""
        monkeypatch.chdir(tmp_path)
        args = ["-f", sterimol_trajectory_xyz_file, "--axis", 2, 4]
        result = invoke_sterimol(*args, "--auto-fragment", "-i", "1,2")
        assert result.exit_code == 0, result.output

        first = json.loads(
            (tmp_path / "traj_idx1_2_4_sterimol.json").read_text(
                encoding="utf-8"
            )
        )
        second = json.loads(
            (tmp_path / "traj_idx2_2_4_sterimol.json").read_text(
                encoding="utf-8"
            )
        )
        assert (first["index"], second["index"]) == ("1", "2")
        assert_sterimol_matches(first, MORFEUS_REFERENCE[(2, 4)])
        alone = run_sterimol_to_json(
            tmp_path, *args, "--auto-fragment", "-i", 2
        )
        for key in ("L", "B1", "B5"):
            assert second[key] == pytest.approx(alone[key])

    def test_one_output_file_cannot_hold_several_structures(
        self, tmp_path, sterimol_trajectory_xyz_file
    ):
        result = invoke_sterimol(
            "-f",
            sterimol_trajectory_xyz_file,
            "--axis",
            2,
            4,
            "--auto-fragment",
            "-i",
            ":",
            "-o",
            tmp_path / "one.json",
        )
        assert result.exit_code == 2
        assert "-o/--output names one report" in result.output

    def test_rejects_missing_structure(self, sterimol_trajectory_xyz_file):
        result = invoke_sterimol(
            "-f",
            sterimol_trajectory_xyz_file,
            "--axis",
            2,
            4,
            "--auto-fragment",
            "-i",
            5,
        )
        assert result.exit_code == 1
        assert "--index 5 does not select a structure" in result.output


class TestSterimolReport:
    def test_json_records_how_the_values_were_obtained(
        self, tmp_path, sterimol_halo_chain_xyz_file
    ):
        report = run_sterimol_to_json(
            tmp_path,
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            4,
            5,
            "--auto-fragment",
        )
        assert report["file"] == sterimol_halo_chain_xyz_file
        assert report["index"] == "-1"
        assert report["axis"] == {"atoms": [4, 5], "symbols": ["C", "C"]}
        assert report["selection"] == "auto-fragment"
        assert report["substituent_atoms"] == [5, 6, 7, 17]
        assert report["units"] == "Angstrom"
        assert "RDKit" in report["radius_source"]
        assert "+0.40" in report["length_convention"]

    def test_terminal_output(
        self, tmp_path, monkeypatch, sterimol_halo_chain_xyz_file
    ):
        monkeypatch.chdir(tmp_path)
        result = invoke_sterimol(
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            2,
            4,
            "--auto-fragment",
        )
        assert result.exit_code == 0, result.output
        assert "Axis:         C2 -> C4" in result.output
        assert "Substituent:  4-7,15-17 (auto-fragment)" in result.output
        assert "L  = 5.758 Å" in result.output
        assert "B1 = 1.763 Å" in result.output
        assert "B5 = 3.856 Å" in result.output


class TestSterimolErrors:
    @pytest.mark.parametrize(
        "selection",
        [[], ["--auto-fragment", "--atoms", "4"]],
        ids=["neither", "both"],
    )
    def test_needs_exactly_one_selection(
        self, sterimol_halo_chain_xyz_file, selection
    ):
        result = invoke_sterimol(
            "-f", sterimol_halo_chain_xyz_file, "--axis", 2, 4, *selection
        )
        assert result.exit_code == 2
        assert "exactly one of --auto-fragment or --atoms" in result.output

    @pytest.mark.parametrize(
        "axis, message",
        [
            ((2, 3), "is in a ring"),
            ((1, 4), "are not bonded"),
        ],
    )
    def test_auto_fragment_points_to_atoms_option(
        self, sterimol_toluene_xyz_file, axis, message
    ):
        result = invoke_sterimol(
            "-f",
            sterimol_toluene_xyz_file,
            "--axis",
            *axis,
            "--auto-fragment",
        )
        assert result.exit_code == 1
        assert message in result.output
        assert "Select the atoms with --atoms" in result.output

    @pytest.mark.parametrize(
        "axis, atoms, message",
        [
            ((2, 4), "2,4", "cannot contain the first axis atom"),
            ((2, 4), "5,6", "must contain the second axis atom"),
            ((2, 4), "4,99", r"\[99\] are outside"),
            ((2, 99), "4", r"\[99\] are outside"),
            ((2, 4), "abc", "abc"),
        ],
    )
    def test_rejects_bad_explicit_atoms(
        self, sterimol_halo_chain_xyz_file, axis, atoms, message
    ):
        result = invoke_sterimol(
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            *axis,
            "--atoms",
            atoms,
        )
        assert result.exit_code == 1
        assert re.search(message, result.output)

    def test_rejects_zero_based_axis(self, sterimol_halo_chain_xyz_file):
        """Index 0 is refused before any file is read."""
        result = invoke_sterimol(
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            0,
            1,
            "--auto-fragment",
        )
        assert result.exit_code == 2

    def test_auto_fragment_out_of_range_has_no_atoms_hint(
        self, sterimol_halo_chain_xyz_file
    ):
        """--atoms would not help with a wrong axis, so it is not suggested."""
        result = invoke_sterimol(
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            2,
            99,
            "--auto-fragment",
        )
        assert result.exit_code == 1
        assert "outside the valid 1-based range" in result.output
        assert "--atoms" not in result.output

    def test_rejects_an_empty_file(self, tmp_path):
        empty_file = tmp_path / "empty.xyz"
        empty_file.touch()
        result = invoke_sterimol(
            "-f", empty_file, "--axis", 1, 2, "--auto-fragment"
        )
        assert result.exit_code == 1
        assert "No structure could be read" in result.output


class TestSterimolRunner:
    def test_needs_no_executable(self, pbs_server):
        """It must not look for a program section in server.yaml."""
        assert SterimolJobRunner(server=pbs_server).executable is None


class TestSterimolOutputFile:
    def test_default_name_uses_file_and_axis(
        self, tmp_path, monkeypatch, sterimol_halo_chain_xyz_file
    ):
        monkeypatch.chdir(tmp_path)
        args = ["-f", sterimol_halo_chain_xyz_file, "--auto-fragment"]
        assert (
            invoke_sterimol(*args, "--axis", 2, 4).exit_code == 0
            and invoke_sterimol(*args, "--axis", 4, 2).exit_code == 0
        )

        report = json.loads(
            (tmp_path / "chain_2_4_sterimol.json").read_text(encoding="utf-8")
        )
        assert_sterimol_matches(report, MORFEUS_REFERENCE[(2, 4)])
        report = json.loads(
            (tmp_path / "chain_4_2_sterimol.json").read_text(encoding="utf-8")
        )
        assert_sterimol_matches(report, MORFEUS_REFERENCE[(4, 2)])

    def test_default_name_uses_selected_structure(
        self, tmp_path, monkeypatch, sterimol_trajectory_xyz_file
    ):
        monkeypatch.chdir(tmp_path)
        result = invoke_sterimol(
            "-f",
            sterimol_trajectory_xyz_file,
            "--axis",
            2,
            4,
            "--auto-fragment",
            "-i",
            1,
        )
        assert result.exit_code == 0, result.output
        # -i adds the structure's index, as in every program.
        assert (tmp_path / "traj_idx1_2_4_sterimol.json").exists()

    def test_label_names_the_report(
        self, tmp_path, monkeypatch, sterimol_halo_chain_xyz_file
    ):
        monkeypatch.chdir(tmp_path)
        result = invoke_sterimol(
            "-f",
            sterimol_halo_chain_xyz_file,
            "--axis",
            2,
            4,
            "--auto-fragment",
            "-l",
            "isobutyl",
        )
        assert result.exit_code == 0, result.output
        assert (tmp_path / "isobutyl_2_4_sterimol.json").exists()

    def test_append_label_follows_the_file_name(
        self, tmp_path, monkeypatch, sterimol_halo_chain_xyz_file
    ):
        monkeypatch.chdir(tmp_path)
        args = ["-f", sterimol_halo_chain_xyz_file, "--axis", 2, 4]
        result = invoke_sterimol(*args, "--auto-fragment", "-a", "tBu")
        assert result.exit_code == 0, result.output
        assert (tmp_path / "chain_tBu_2_4_sterimol.json").exists()

        both = invoke_sterimol(
            *args, "--auto-fragment", "-a", "tBu", "-l", "x"
        )
        assert both.exit_code != 0
        assert "not both" in both.output

    def test_rerun_replaces_an_existing_report(
        self, tmp_path, sterimol_halo_chain_xyz_file
    ):
        """The same axis with other atoms must not reuse the old values."""
        args = ["-f", sterimol_halo_chain_xyz_file, "--axis", 2, 4, "--atoms"]
        first = run_sterimol_to_json(tmp_path, *args, "4-7,15-17")
        second = run_sterimol_to_json(tmp_path, *args, "4,15,16")

        assert first["substituent_atoms"] == [4, 5, 6, 7, 15, 16, 17]
        assert second["substituent_atoms"] == [4, 15, 16]
        assert second["L"] != pytest.approx(first["L"])


class TestSterimolSubmission:
    """``sub`` writes scripts that repeat the command on a compute node."""

    def test_writes_scripts_without_a_program_section(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        sterimol_halo_chain_xyz_file,
    ):
        """The node finds the submitting Python, not a configured program."""
        monkeypatch.chdir(tmp_path)
        result = CliRunner().invoke(
            sub,
            [
                "-s",
                server_yaml_file,
                "--test",
                "sterimol",
                "-f",
                sterimol_halo_chain_xyz_file,
                "--axis",
                "2",
                "4",
                "--auto-fragment",
            ],
            catch_exceptions=False,
        )
        assert result.exit_code == 0, result.output

        run_script = tmp_path / "chemsmart_run_sterimol_chain_2_4.py"
        submit_script = tmp_path / "chemsmart_sub_sterimol_chain_2_4.sh"
        assert "'--test'" not in run_script.read_text(encoding="utf-8")
        submit_text = submit_script.read_text(encoding="utf-8")
        assert_uses_submitting_python(submit_script)
        assert "#PBS -N sterimol_chain_2_4" in submit_text
        assert "conda activate" not in submit_text
        # submitting calculates nothing
        assert not (tmp_path / "chain_2_4_sterimol.json").exists()

    @pytest.mark.parametrize(
        "selection",
        [["--auto-fragment"], ["--atoms", "4-7,15-17"]],
        ids=["auto-fragment", "explicit"],
    )
    def test_generated_command_gives_the_local_values(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        sterimol_halo_chain_xyz_file,
        selection,
    ):
        """Every option must survive the rebuilt command line."""
        monkeypatch.chdir(tmp_path)
        result = CliRunner().invoke(
            sub,
            [
                "-s",
                server_yaml_file,
                "--test",
                "sterimol",
                "-f",
                sterimol_halo_chain_xyz_file,
                "--axis",
                "2",
                "4",
                "-i",
                "1",
                *selection,
            ],
            catch_exceptions=False,
        )
        assert result.exit_code == 0, result.output

        run_script = tmp_path / "chemsmart_run_sterimol_chain_idx1_2_4.py"
        node_result = run_generated_script_command(run_script)
        assert node_result.exit_code == 0, node_result.output

        report = json.loads(
            (tmp_path / "chain_idx1_2_4_sterimol.json").read_text(
                encoding="utf-8"
            )
        )
        assert report["index"] == "1"
        assert report["substituent_atoms"] == [4, 5, 6, 7, 15, 16, 17]
        assert_sterimol_matches(report, MORFEUS_REFERENCE[(2, 4)])

    def test_bad_selection_fails_before_submission(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        sterimol_toluene_xyz_file,
    ):
        monkeypatch.chdir(tmp_path)
        result = CliRunner().invoke(
            sub,
            [
                "-s",
                server_yaml_file,
                "--test",
                "sterimol",
                "-f",
                sterimol_toluene_xyz_file,
                "--axis",
                "2",
                "3",
                "--auto-fragment",
            ],
        )
        assert result.exit_code == 1
        assert "is in a ring" in result.output
        assert not list(tmp_path.glob("chemsmart_*"))


class TestSterimolArraySubmission:
    @pytest.mark.parametrize(
        "label_options, label_stem",
        [
            ([], "traj_idx{n}_2_4"),
            (["-l", "mine"], "mine_idx{n}_2_4"),
            (["-a", "tBu"], "traj_tBu_idx{n}_2_4"),
        ],
    )
    def test_array_tasks_replay_one_structure_each(
        self,
        label_options,
        label_stem,
        sterimol_trajectory_xyz_file,
        pbs_server,
    ):
        """``sub`` submits several structures as one array; each task,
        replayed under ``run``, rebuilds its own job and label."""
        from unittest.mock import patch

        from chemsmart.cli.main import entry_point
        from chemsmart.jobs.sterimol import SterimolJob
        from tests.helpers import replay_array_task_cli

        with (
            patch(
                "chemsmart.cli.sub.Server.from_servername",
                return_value=pbs_server,
            ),
            patch(
                "chemsmart.settings.server.Server.submit_array_job"
            ) as submit_array,
        ):
            result = CliRunner().invoke(
                entry_point,
                ["sub", "-s", "PBS", "--test", "sterimol"]
                + ["-f", sterimol_trajectory_xyz_file, "--axis", "2", "4"]
                + ["--auto-fragment", "-i", "1,2"]
                + label_options,
                obj={},
                catch_exceptions=False,
            )
        assert result.exit_code == 0, result.output
        children = submit_array.call_args.kwargs["batch_job"].jobs
        tasks = submit_array.call_args.kwargs["cli_args"]
        assert [child.label for child in children] == [
            label_stem.format(n=n) for n in (1, 2)
        ]
        for task_cli, child in zip(tasks, children):
            assert replay_array_task_cli(
                task_cli, pbs_server, SterimolJob
            ) == [child.label]
