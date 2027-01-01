"""
Tests for the standalone CLI scripts under ``chemsmart/scripts``.

These scripts are thin click-command wrappers around already-tested
library classes (``CubeFileOperator``, ``FileOrganizer``, output parsers,
etc). Each test mocks the underlying class so the CLI
argument-parsing and dispatch logic can be exercised without touching
real files or performing real computation.
"""

import importlib
from unittest.mock import MagicMock, patch

import pytest
from click.testing import CliRunner


class TestCubeOperationScript:
    def test_entry_point_invokes_cube_operator(self):
        from chemsmart.scripts.cube_operation import entry_point

        runner = CliRunner()
        with patch(
            "chemsmart.scripts.cube_operation.CubeFileOperator"
        ) as mock_cls:
            mock_operator = MagicMock()
            mock_cls.return_value = mock_operator
            result = runner.invoke(
                entry_point,
                [
                    "-c1",
                    "a.cube",
                    "-c2",
                    "b.cube",
                    "-x",
                    "add",
                    "-o",
                    "out.cube",
                ],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        mock_cls.assert_called_once_with(
            cubefile1="a.cube",
            cubefile2="b.cube",
            operation="add",
            output_cubefile="out.cube",
        )
        mock_operator.write_results.assert_called_once()

    def test_requires_both_cube_files(self):
        from chemsmart.scripts.cube_operation import entry_point

        runner = CliRunner()
        result = runner.invoke(entry_point, ["-c1", "a.cube"])
        assert result.exit_code != 0


class TestFileOrganizerScript:
    def test_entry_point_invokes_organizer(self):
        from chemsmart.scripts.file_organizer import entry_point

        runner = CliRunner()
        with patch(
            "chemsmart.scripts.file_organizer.FileOrganizer"
        ) as mock_cls:
            mock_organizer = MagicMock()
            mock_cls.return_value = mock_organizer
            result = runner.invoke(
                entry_point,
                ["-f", "data.xlsx", "-n", "sheet1"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        mock_cls.assert_called_once_with(
            directory=".",
            filename="data.xlsx",
            sheetname="sheet1",
            filetype="log",
            cols="B:D",
            skip=2,
            row=100,
            keep_default_na=False,
        )
        mock_organizer.organize_files.assert_called_once()

    def test_requires_filename_and_name(self):
        from chemsmart.scripts.file_organizer import entry_point

        runner = CliRunner()
        result = runner.invoke(entry_point, [])
        assert result.exit_code != 0


class TestSubmitJobsScript:
    def test_entry_point_submits_each_file(self, write_tmp_file):
        from chemsmart.scripts.submit_jobs import entry_point

        list_file = write_tmp_file("jobs.txt", "job1.com\njob2.com\n")

        runner = CliRunner()
        with patch("chemsmart.scripts.submit_jobs.subprocess.run") as mock_run:
            mock_run.return_value.returncode = 0
            result = runner.invoke(
                entry_point,
                [
                    "-f",
                    list_file,
                    "-c",
                    "chemsmart sub gaussian -p test -f file sp",
                ],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        commands = [" ".join(c.args[0]) for c in mock_run.call_args_list]
        assert commands == [
            "chemsmart sub gaussian -p test -f job1.com sp",
            "chemsmart sub gaussian -p test -f job2.com sp",
        ]

    def test_blank_lines_are_skipped(self, write_tmp_file):
        from chemsmart.scripts.submit_jobs import entry_point

        list_file = write_tmp_file("jobs.txt", "job1.com\n\n  \njob2.com\n\n")
        with patch("chemsmart.scripts.submit_jobs.subprocess.run") as mock_run:
            mock_run.return_value.returncode = 0
            result = CliRunner().invoke(
                entry_point, ["-f", list_file, "-c", "submit file"]
            )

        assert result.exit_code == 0, result.output
        assert [c.args[0][1] for c in mock_run.call_args_list] == [
            "job1.com",
            "job2.com",
        ]

    def test_failed_submissions_are_reported(self, write_tmp_file):
        """The other jobs are still submitted, and the script then fails."""
        from chemsmart.scripts.submit_jobs import entry_point

        list_file = write_tmp_file("jobs.txt", "a.com\nb.com\nc.com\n")
        with patch(
            "chemsmart.scripts.submit_jobs.subprocess.run",
            side_effect=[
                MagicMock(returncode=1),
                FileNotFoundError("no such command"),
                MagicMock(returncode=0),
            ],
        ) as mock_run:
            result = CliRunner().invoke(
                entry_point, ["-f", list_file, "-c", "submit file"]
            )

        assert mock_run.call_count == 3
        assert result.exit_code == 1
        assert "2 of 3 jobs were not submitted: a.com, b.com" in result.output
        assert "Job submitted for a.com" not in result.output
        assert "Job submitted for c.com" in result.output


class TestWbiAnalysisScript:
    def test_entry_point_logs_natural_charges(self):
        from chemsmart.scripts.wbi_analysis import entry_point

        runner = CliRunner()
        with patch(
            "chemsmart.scripts.wbi_analysis.Gaussian16WBIOutput"
        ) as mock_cls:
            mock_output = MagicMock()
            mock_output.natural_charges = {"1Fe": -0.5, "2O": 0.3}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log", "-n", "1"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        mock_cls.assert_called_once_with(filename="some.log")

    def test_entry_point_without_numbers_skips_per_atom_lookup(self):
        from chemsmart.scripts.wbi_analysis import entry_point

        runner = CliRunner()
        with patch(
            "chemsmart.scripts.wbi_analysis.Gaussian16WBIOutput"
        ) as mock_cls:
            mock_output = MagicMock()
            mock_output.natural_charges = {"1Fe": -0.5, "2O": 0.3}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output


class TestHirshfeldScript:
    def test_gaussian_output_dispatch(self):
        from chemsmart.scripts.hirshfeld import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.hirshfeld.get_program_type_from_file",
                return_value="gaussian",
            ),
            patch("chemsmart.scripts.hirshfeld.Gaussian16Output") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.hirshfeld_charges = {"1C": 0.1}
            mock_output.hirshfeld_spin_densities = {"1C": 0.0}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        mock_cls.assert_called_once_with(filename="some.log")

    def test_orca_output_dispatch(self):
        from chemsmart.scripts.hirshfeld import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.hirshfeld.get_program_type_from_file",
                return_value="orca",
            ),
            patch("chemsmart.scripts.hirshfeld.ORCAOutput") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.hirshfeld_charges = {"1C": 0.1}
            mock_output.hirshfeld_spin_densities = {"1C": 0.0}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.out"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        mock_cls.assert_called_once_with(filename="some.out")

    def test_numbers_option_prints_specific_atom_charges_and_spins(self):
        from chemsmart.scripts.hirshfeld import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.hirshfeld.get_program_type_from_file",
                return_value="gaussian",
            ),
            patch("chemsmart.scripts.hirshfeld.Gaussian16Output") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.hirshfeld_charges = {"1C": 0.1, "2O": -0.2}
            mock_output.hirshfeld_spin_densities = {"1C": 0.0, "2O": 0.05}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log", "-n", "1", "-n", "2"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output

    def test_unknown_program_raises(self):
        from chemsmart.scripts.hirshfeld import entry_point

        runner = CliRunner()
        with patch(
            "chemsmart.scripts.hirshfeld.get_program_type_from_file",
            return_value="unknown",
        ):
            with pytest.raises(TypeError, match="unknown filetype"):
                runner.invoke(
                    entry_point,
                    ["-f", "some.txt"],
                    catch_exceptions=False,
                )


class TestMullikenScript:
    def test_unrestricted_spin_reports_densities(self):
        from chemsmart.scripts.mulliken import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.mulliken.get_program_type_from_file",
                return_value="gaussian",
            ),
            patch("chemsmart.scripts.mulliken.Gaussian16Output") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.spin = "unrestricted"
            mock_output.mulliken_atomic_charges = {"1C": 0.1}
            mock_output.mulliken_spin_densities = {"1C": 0.5}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log", "-n", "1"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output

    def test_restricted_spin_skips_densities(self):
        from chemsmart.scripts.mulliken import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.mulliken.get_program_type_from_file",
                return_value="gaussian",
            ),
            patch("chemsmart.scripts.mulliken.Gaussian16Output") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.spin = "restricted"
            mock_output.mulliken_atomic_charges = {"1C": 0.1}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output

    def test_missing_spin_raises(self):
        from chemsmart.scripts.mulliken import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.mulliken.get_program_type_from_file",
                return_value="orca",
            ),
            patch("chemsmart.scripts.mulliken.ORCAOutput") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.spin = None
            mock_cls.return_value = mock_output
            with pytest.raises(ValueError, match="No spin information"):
                runner.invoke(
                    entry_point,
                    ["-f", "some.out"],
                    catch_exceptions=False,
                )

    def test_unknown_program_raises(self):
        from chemsmart.scripts.mulliken import entry_point

        runner = CliRunner()
        with patch(
            "chemsmart.scripts.mulliken.get_program_type_from_file",
            return_value="unknown",
        ):
            with pytest.raises(TypeError, match="unknown filetype"):
                runner.invoke(
                    entry_point,
                    ["-f", "some.txt"],
                    catch_exceptions=False,
                )

    def test_restricted_spin_with_numbers_skips_spin_density_lookup(self):
        """-n with a restricted-spin output hits the "No Mulliken Spin
        Densities Found" branch inside the per-atom-numbers block too,
        not just the top-level one (test_restricted_spin_skips_densities
        covers that one without -n)."""
        from chemsmart.scripts.mulliken import entry_point

        runner = CliRunner()
        with (
            patch(
                "chemsmart.scripts.mulliken.get_program_type_from_file",
                return_value="gaussian",
            ),
            patch("chemsmart.scripts.mulliken.Gaussian16Output") as mock_cls,
        ):
            mock_output = MagicMock()
            mock_output.spin = "restricted"
            mock_output.mulliken_atomic_charges = {"1C": 0.1}
            mock_cls.return_value = mock_output
            result = runner.invoke(
                entry_point,
                ["-f", "some.log", "-n", "1"],
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output


class TestAtomNumbers:
    """-n/--numbers with real outputs, for the three charge scripts."""

    def test_mulliken(self, gaussian_rc_hirshfeld_outfile):
        from chemsmart.scripts.mulliken import entry_point

        result = CliRunner().invoke(
            entry_point, ["-f", gaussian_rc_hirshfeld_outfile, "-n", "1"]
        )
        assert result.exit_code == 0, result.output
        assert "Mulliken Charge at O1 is 0.020." in result.output
        assert "Mulliken Spin density at O1 is 0.685." in result.output

    def test_hirshfeld(self, gaussian_rc_hirshfeld_outfile):
        from chemsmart.scripts.hirshfeld import entry_point

        result = CliRunner().invoke(
            entry_point, ["-f", gaussian_rc_hirshfeld_outfile, "-n", "1"]
        )
        assert result.exit_code == 0, result.output
        assert "Hirshfeld Charge at O1 is 0.100." in result.output
        assert "Hirshfeld Spin at O1 is 0.610." in result.output

    def test_wbi(self, wbi_outputfile):
        from chemsmart.scripts.wbi_analysis import entry_point

        result = CliRunner().invoke(
            entry_point, ["-f", wbi_outputfile, "-n", "2"]
        )
        assert result.exit_code == 0, result.output
        assert "Natural Charge at atom 2 is 0.930." in result.output

    @pytest.mark.parametrize(
        "script, fixture, natoms",
        [
            ("mulliken", "gaussian_rc_hirshfeld_outfile", 33),
            ("hirshfeld", "gaussian_rc_hirshfeld_outfile", 33),
            ("wbi_analysis", "wbi_outputfile", 128),
        ],
    )
    def test_missing_atom_is_a_clear_error(
        self, script, fixture, natoms, request
    ):
        entry_point = importlib.import_module(
            f"chemsmart.scripts.{script}"
        ).entry_point
        result = CliRunner().invoke(
            entry_point,
            ["-f", request.getfixturevalue(fixture), "-n", "999"],
        )
        assert result.exit_code == 2
        assert (
            f"there is no atom 999; the file has {natoms} atoms."
            in result.output
        )
        assert "Charges:" not in result.output
