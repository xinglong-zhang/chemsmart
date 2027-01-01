"""``chemsmart sub`` for jobs that run in Python, with no external program.

These commands calculate as they parse under ``chemsmart run``. Under
``chemsmart sub`` they must only write scripts, and those scripts must repeat
the same calculation on the compute node.
"""

import os
import shutil
import sys

import pytest
from click.testing import CliRunner

from chemsmart.cli.run import run
from tests.helpers import (
    assert_uses_submitting_python,
    read_grouper_structures,
    read_iterate_zip,
    run_generated_script_command,
    run_submit_script,
    submit_for_test,
)

# Commands without -s read the user's configuration, which CI does not have
pytestmark = pytest.mark.usefixtures("chemsmart_templates_config")


class TestThermochemistrySubmission:
    def test_writes_scripts_without_calculating(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        gaussian_co2_opt_outfile,
    ):
        monkeypatch.chdir(tmp_path)
        result = submit_for_test(
            server_yaml_file,
            "thermochemistry",
            "-T",
            298.15,
            "-f",
            gaussian_co2_opt_outfile,
        )
        assert result.exit_code == 0, result.output

        label = os.path.splitext(os.path.basename(gaussian_co2_opt_outfile))[0]
        assert (
            tmp_path / f"chemsmart_run_thermochemistry_{label}.py"
        ).exists()
        assert_uses_submitting_python(
            tmp_path / f"chemsmart_sub_thermochemistry_{label}.sh"
        )
        assert not list(tmp_path.glob("*.dat"))

    def test_one_script_covers_all_files_and_matches_a_local_run(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        gaussian_co2_opt_outfile,
        gaussian_conformer1_outfile,
    ):
        """Several files are one job, with options kept on the node."""
        args = [
            "thermochemistry",
            "-T",
            "298.15",
            "-csg",
            "100",
            "-f",
            gaussian_co2_opt_outfile,
            "-f",
            gaussian_conformer1_outfile,
            "-o",
            "thermo.dat",
        ]
        local = tmp_path / "local"
        local.mkdir()
        monkeypatch.chdir(local)
        assert CliRunner().invoke(run, args).exit_code == 0

        node = tmp_path / "node"
        node.mkdir()
        monkeypatch.chdir(node)
        result = submit_for_test(server_yaml_file, *args)
        assert result.exit_code == 0, result.output
        run_scripts = list(node.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1

        node_result = run_generated_script_command(run_scripts[0])
        assert node_result.exit_code == 0, node_result.output
        assert (node / "thermo.dat").read_text(encoding="utf-8") == (
            local / "thermo.dat"
        ).read_text(encoding="utf-8")

    def test_no_files_is_an_error(
        self, tmp_path, monkeypatch, server_yaml_file
    ):
        monkeypatch.chdir(tmp_path)
        result = submit_for_test(
            server_yaml_file, "thermochemistry", "-T", 298.15
        )
        assert result.exit_code == 1
        assert "No thermochemistry output files to submit" in result.output
        assert not list(tmp_path.glob("chemsmart_*"))


class TestBoltzmannSubmission:
    def test_submits_and_then_gives_the_local_result(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        gaussian_conformer1_outfile,
        gaussian_conformer2_outfile,
    ):
        args = [
            "thermochemistry",
            "-T",
            "298.15",
            "-f",
            gaussian_conformer1_outfile,
            "-f",
            gaussian_conformer2_outfile,
            "boltzmann",
            "-w",
            "electronic",
        ]
        local = tmp_path / "local"
        local.mkdir()
        monkeypatch.chdir(local)
        assert CliRunner().invoke(run, args).exit_code == 0
        local_reports = list(local.glob("*.dat"))
        assert len(local_reports) == 1

        node = tmp_path / "node"
        node.mkdir()
        monkeypatch.chdir(node)
        result = submit_for_test(server_yaml_file, *args)
        assert result.exit_code == 0, result.output
        assert not list(node.glob("*.dat"))
        run_scripts = list(node.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1
        assert "'boltzmann'" in run_scripts[0].read_text(encoding="utf-8")

        node_result = run_generated_script_command(run_scripts[0])
        assert node_result.exit_code == 0, node_result.output
        node_report = node / local_reports[0].name
        assert node_report.read_text(encoding="utf-8") == local_reports[
            0
        ].read_text(encoding="utf-8")


class TestIterateSubmission:
    # Fast deterministic ETKDG flags; these must also survive rebuilding
    ALGORITHM = ["etkdg", "--num-conformers", "2", "--random-seed", "42"]

    def test_writes_scripts_without_generating_structures(
        self, iterate_submission_folder, server_yaml_file
    ):
        folder = iterate_submission_folder
        result = submit_for_test(
            server_yaml_file,
            "iterate",
            "yaml",
            "-f",
            "config.yaml",
            *self.ALGORITHM,
        )
        assert result.exit_code == 0, result.output
        assert (folder / "chemsmart_run_iterate_config_iterate.py").exists()
        assert_uses_submitting_python(
            folder / "chemsmart_sub_iterate_config_iterate.sh"
        )
        assert not (folder / "config_iterate.xyz").exists()
        assert not (folder / "config_iterate.out").exists()

    def test_generated_command_matches_a_local_run(
        self, iterate_submission_folder, server_yaml_file
    ):
        folder = iterate_submission_folder
        base_args = ["iterate", "yaml", "-f", "config.yaml"]
        assert (
            CliRunner()
            .invoke(run, [*base_args, "-o", "local", *self.ALGORITHM])
            .exit_code
            == 0
        ), "local run failed"

        result = submit_for_test(
            server_yaml_file, *base_args, "-o", "node", *self.ALGORITHM
        )
        assert result.exit_code == 0, result.output
        node_result = run_generated_script_command(
            folder / "chemsmart_run_iterate_config_iterate.py"
        )
        assert node_result.exit_code == 0, node_result.output
        assert (folder / "node.xyz").read_text(encoding="utf-8") == (
            folder / "local.xyz"
        ).read_text(encoding="utf-8")

    def test_zip_output_mode_survives_the_generated_command(
        self, iterate_submission_folder, server_yaml_file
    ):
        """ZIP output mode and default stem survive generated sub scripts."""
        folder = iterate_submission_folder
        result = submit_for_test(
            server_yaml_file,
            "iterate",
            "yaml",
            "-f",
            "config.yaml",
            "--output-mode",
            "zip",
            *self.ALGORITHM,
        )
        assert result.exit_code == 0, result.output
        assert not (folder / "config_iterate.zip").exists()

        node_result = run_generated_script_command(
            folder / "chemsmart_run_iterate_config_iterate.py"
        )
        assert node_result.exit_code == 0, node_result.output
        zip_path = folder / "config_iterate.zip"
        assert zip_path.is_file()
        assert read_iterate_zip(zip_path)


class TestGrouperSubmission:
    def test_writes_scripts_without_grouping(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        multiple_molecules_xyz_file,
    ):
        monkeypatch.chdir(tmp_path)
        result = submit_for_test(
            server_yaml_file,
            "grouper",
            "-f",
            multiple_molecules_xyz_file,
            "rmsd",
        )
        assert result.exit_code == 0, result.output
        assert (
            tmp_path / "chemsmart_run_grouper_crest_conformers_rmsd.py"
        ).exists()
        assert_uses_submitting_python(
            tmp_path / "chemsmart_sub_grouper_crest_conformers_rmsd.sh"
        )
        assert not list(tmp_path.glob("*_group_result"))

    def test_generated_command_matches_a_local_run(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        multiple_molecules_xyz_file,
    ):
        """Every non-default option changes the result or its file names."""
        args = [
            "grouper",
            "-f",
            multiple_molecules_xyz_file,
            "-ih",
            "-np",
            "2",
            "-N",
            "3",
            "-m",
            "csv",
            "-r",
            "center",
            "-a",
            "tagged",
            "rmsd",
        ]
        local = tmp_path / "local"
        local.mkdir()
        monkeypatch.chdir(local)
        assert CliRunner().invoke(run, args).exit_code == 0
        local_structures = read_grouper_structures(local)
        assert len(local_structures) == 3

        node = tmp_path / "node"
        node.mkdir()
        monkeypatch.chdir(node)
        result = submit_for_test(server_yaml_file, *args)
        assert result.exit_code == 0, result.output
        run_scripts = list(node.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1

        node_result = run_generated_script_command(run_scripts[0])
        assert node_result.exit_code == 0, node_result.output
        assert read_grouper_structures(node) == local_structures
        assert list(node.rglob("*.csv"))

    def test_directory_mode_keeps_thermochemistry_options(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        ts_conformers_log_directory,
    ):
        """The energies written depend on the options reaching the node."""
        args = [
            "grouper",
            "-d",
            ".",
            "-p",
            "gaussian",
            "-E",
            "qhG",
            "-temp",
            "350",
            "-c",
            "0.5",
            "--no-weighted",
            "--no-check-imaginary-frequencies",
            "rmsd",
        ]
        local = tmp_path / "local"
        shutil.copytree(ts_conformers_log_directory, local)
        monkeypatch.chdir(local)
        assert CliRunner().invoke(run, args).exit_code == 0
        local_structures = read_grouper_structures(local)
        assert local_structures
        assert all("qhG(Hartree)" in s for s in local_structures.values())

        node = tmp_path / "node"
        shutil.copytree(ts_conformers_log_directory, node)
        monkeypatch.chdir(node)
        result = submit_for_test(server_yaml_file, *args)
        assert result.exit_code == 0, result.output
        assert not read_grouper_structures(node)
        run_scripts = list(node.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1

        node_result = run_generated_script_command(run_scripts[0])
        assert node_result.exit_code == 0, node_result.output
        assert read_grouper_structures(node) == local_structures

    def test_truhlar_cutoff_matches_a_local_run(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        ts_conformers_log_directory,
    ):
        """No Grimme default may reach the node and conflict with -cst."""
        args = [
            "grouper",
            "-d",
            ts_conformers_log_directory,
            "-p",
            "gaussian",
            "-E",
            "qhG",
            "-cst",
            "110",
            "rmsd",
        ]
        local = tmp_path / "local"
        local.mkdir()
        monkeypatch.chdir(local)
        assert CliRunner().invoke(run, args).exit_code == 0
        local_structures = read_grouper_structures(local)
        assert local_structures

        node = tmp_path / "node"
        node.mkdir()
        monkeypatch.chdir(node)
        result = submit_for_test(server_yaml_file, *args)
        assert result.exit_code == 0, result.output
        run_scripts = list(node.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1
        assert "--cutoff-entropy-grimme" not in run_scripts[0].read_text(
            encoding="utf-8"
        )

        node_result = run_generated_script_command(run_scripts[0])
        assert node_result.exit_code == 0, node_result.output
        assert read_grouper_structures(node) == local_structures

    def test_failed_grouping_fails_the_generated_command(
        self,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        ts_conformers_log_directory,
    ):
        """A scheduler must not report a failed grouping as a success."""
        monkeypatch.chdir(tmp_path)
        result = submit_for_test(
            server_yaml_file,
            "grouper",
            "-d",
            ts_conformers_log_directory,
            "-p",
            "gaussian",
            "tanimoto",
        )
        assert result.exit_code == 0, result.output
        run_scripts = list(tmp_path.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1

        node_result = run_generated_script_command(run_scripts[0])
        assert node_result.exit_code == 1

    @pytest.mark.skipif(sys.platform == "win32", reason="Runs a bash script")
    @pytest.mark.parametrize(
        "strategy, expected_status", [("rmsd", 0), ("tanimoto", 1)]
    )
    def test_submit_script_reports_the_job_status(
        self,
        strategy,
        expected_status,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        ts_conformers_log_directory,
    ):
        """Runs the script itself, as only it decides what a scheduler sees."""
        monkeypatch.chdir(tmp_path)
        result = submit_for_test(
            server_yaml_file,
            "grouper",
            "-d",
            ts_conformers_log_directory,
            "-p",
            "gaussian",
            strategy,
        )
        assert result.exit_code == 0, result.output
        submit_scripts = list(tmp_path.glob("chemsmart_sub_*.sh"))
        assert len(submit_scripts) == 1
        assert run_submit_script(submit_scripts[0]) == expected_status

    @pytest.mark.parametrize(
        "strategy_args, expected",
        [
            (["irmsd", "--inversion", "off"], "'--inversion', 'off'"),
            (
                ["tanimoto", "-ft", "morgan"],
                "'--fingerprint-type', 'morgan'",
            ),
            (["tfd", "--use-weights"], "'--use-weights'"),
            (["pymolrmsd"], "'pymolrmsd'"),
        ],
    )
    def test_strategy_options_reach_the_node(
        self,
        strategy_args,
        expected,
        tmp_path,
        monkeypatch,
        server_yaml_file,
        multiple_molecules_xyz_file,
    ):
        """Checks the command only, as some strategies need optional tools."""
        monkeypatch.chdir(tmp_path)
        result = submit_for_test(
            server_yaml_file,
            "grouper",
            "-f",
            multiple_molecules_xyz_file,
            *strategy_args,
        )
        assert result.exit_code == 0, result.output
        run_scripts = list(tmp_path.glob("chemsmart_run_*.py"))
        assert len(run_scripts) == 1
        assert expected in run_scripts[0].read_text(encoding="utf-8")


class TestSelectedServer:
    """A server named with -s must be used instead of detecting one."""

    @pytest.mark.parametrize(
        "file_option", ["-f", "-d"], ids=["filenames", "directory"]
    )
    def test_thermochemistry_uses_it(
        self,
        file_option,
        tmp_path,
        monkeypatch,
        no_default_server,
        server_yaml_file,
        gaussian_co2_opt_outfile,
    ):
        monkeypatch.chdir(tmp_path)
        source = (
            gaussian_co2_opt_outfile
            if file_option == "-f"
            else os.path.dirname(gaussian_co2_opt_outfile)
        )
        directory_args = ["-p", "gaussian"] if file_option == "-d" else []
        result = submit_for_test(
            server_yaml_file,
            "thermochemistry",
            "-T",
            298.15,
            file_option,
            source,
            *directory_args,
        )
        assert result.exit_code == 0, result.output
        no_default_server.assert_not_called()

    def test_iterate_uses_it_when_submitting_and_on_the_node(
        self, iterate_submission_folder, no_default_server, server_yaml_file
    ):
        folder = iterate_submission_folder
        result = submit_for_test(
            server_yaml_file,
            "iterate",
            "yaml",
            "-f",
            "config.yaml",
            "etkdg",
            "--num-conformers",
            "2",
            "--random-seed",
            "42",
        )
        assert result.exit_code == 0, result.output

        node_result = run_generated_script_command(
            folder / "chemsmart_run_iterate_config_iterate.py"
        )
        assert node_result.exit_code == 0, node_result.output
        no_default_server.assert_not_called()
