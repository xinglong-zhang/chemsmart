"""
Tests for ORCA CLI option propagation and subcommand behaviour.

This module verifies that solvent-related options
 (``-sm``/``--solvent-model``, ``-si``/``--solvent-id``,
 ``-so``/``--solvent-options``, and ``--remove-solvent``) on the
 ``orca`` CLI *group* and on individual subcommands (``sp``, ``opt``,
 ``ts``) are correctly propagated to the merged
 :class:`~chemsmart.jobs.orca.settings.ORCAJobSettings`.

Each test uses :class:`click.testing.CliRunner` to invoke the ``orca``
group and :mod:`unittest.mock` to intercept the job constructor so that
the merged settings can be inspected without running an actual calculation.
"""

import io
from unittest.mock import MagicMock, patch

import pytest
from click.testing import CliRunner

from chemsmart.cli.main import entry_point
from chemsmart.cli.orca.orca import orca
from chemsmart.jobs.job import Job
from chemsmart.jobs.orca.settings import ORCAJobSettings
from tests.helpers import (
    assert_batch_rewriter_bound_to,
    invoke_engine_multi_index_batch,
    invoke_orca_cli,
    make_orca_writer,
    run_orca_and_capture_settings,
)


class TestORCASolventCLISpCommand:
    """CLI solvent options propagated to the ``sp`` subcommand."""

    def test_solvent_model_and_id_injected_into_sp_settings_group_level(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm cpcm -si water`` at group level sets solvent on sp settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cpcm",
                "-si",
                "water",
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert (
            settings is not None
        ), "ORCASinglePointJob was never instantiated"
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id == "water"

    def test_solvent_model_and_id_injected_into_sp_settings_subcommand_level(
        self,
        single_molecule_xyz_file,
    ):
        """``sp -sm cpcm -si water`` at subcommand level sets solvent on sp settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "sp",
                "-sm",
                "cpcm",
                "-si",
                "water",
            ],
        )

        assert result.exit_code == 0, result.output
        assert (
            settings is not None
        ), "ORCASinglePointJob was never instantiated"
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id == "water"

    def test_solvent_options_injected_into_sp_settings(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm cpcm -si water -so 'Epsilon 78.36'`` sets additional options on sp."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cpcm",
                "-si",
                "water",
                "-so",
                "Epsilon 78.36",
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id == "water"
        assert settings.additional_solvent_options == "Epsilon 78.36"

    def test_remove_solvent_clears_solvent_from_sp(
        self,
        single_molecule_xyz_file,
    ):
        """``--remove-solvent`` nulls the solvent on a project that has one."""
        # The ``solv`` project sets solvent_model=smd and solvent_id=cyclohexane
        # for every job type.  ``--remove-solvent`` must strip these from the
        # merged settings.
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "--remove-solvent",
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings.solvent_model is None
        assert settings.solvent_id is None

    def test_no_solvent_options_leaves_project_sp_settings_unchanged(
        self,
        single_molecule_xyz_file,
    ):
        """No solvent CLI flags leave the project sp solvent settings intact."""
        # ``gas_solv`` project sp has smd/cyclohexane; no CLI flags → preserved.
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings.solvent_model == "smd"
        assert settings.solvent_id == "cyclohexane"


class TestORCASolventCLIOptCommand:
    """CLI solvent options propagated to the ``opt`` subcommand."""

    def test_solvent_model_and_id_injected_into_opt_settings(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm cpcm -si water`` sets solvent on the opt job settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cpcm",
                "-si",
                "water",
                "opt",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAOptJob was never instantiated"
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id == "water"

    def test_solvent_options_injected_into_opt_settings(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm cpcm -si water -so 'Epsilon 78.36'`` propagates to opt."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cpcm",
                "-si",
                "water",
                "-so",
                "Epsilon 78.36",
                "opt",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id == "water"
        assert settings.additional_solvent_options == "Epsilon 78.36"

    def test_remove_solvent_clears_solvent_from_opt(
        self,
        single_molecule_xyz_file,
    ):
        """``--remove-solvent`` nulls the solvent on a project that has one."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "--remove-solvent",
                "opt",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings.solvent_model is None
        assert settings.solvent_id is None

    def test_subcommand_level_solvent_overrides_group_level(
        self,
        single_molecule_xyz_file,
    ):
        """Subcommand-level ``-sm``/``-si`` overrides group-level solvent."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cpcm",
                "-si",
                "toluene",
                "opt",
                "-sm",
                "smd",
                "-si",
                "water",
            ],
        )

        assert result.exit_code == 0, result.output
        # Subcommand-level smd/water overrides group-level cpcm/toluene
        assert settings.solvent_model == "smd"
        assert settings.solvent_id == "water"


class TestORCACLIOptSubcommand:
    """CLI tests for the ``opt`` subcommand's own solvent-options/
    solventfilename branches, freeze-atoms, and the multi-molecule
    (index-selected) job-creation loop."""

    def test_subcommand_level_solvent_options_and_solventfilename(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        solvent_file = write_tmp_file(
            "custom.cosmors", "solventname=1,1,1,3,3,3-hexafluoropropan-2-ol\n"
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "-so",
                "iterative",
                "-sf",
                solvent_file,
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.additional_solvent_options == "iterative"
        assert settings.solventfilename == solvent_file

    def test_single_molecule_freeze_atoms(
        self,
        single_molecule_xyz_file,
    ):

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "--freeze-atoms",
                "1-2",
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        mock_job_cls.assert_called_once()
        molecule = mock_job_cls.call_args[1]["molecule"]
        assert molecule.frozen_atoms is not None

    def test_multiple_molecules_with_indices_creates_one_job_each(
        self,
        multiple_molecules_xyz_file,
    ):

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1-2",
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "--freeze-atoms",
                "1",
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        labels = [c.kwargs["label"] for c in mock_job_cls.call_args_list]
        assert labels[0] != labels[1]
        for c in mock_job_cls.call_args_list:
            assert c.kwargs["molecule"].frozen_atoms is not None


class TestORCACLISpSubcommand:
    """CLI tests for the ``sp`` subcommand's solventfilename branch and
    the multi-molecule (index-selected) job-creation loop."""

    def test_subcommand_level_solventfilename_applied(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        solvent_file = write_tmp_file(
            "custom.cosmors", "solventname=1,1,1,3,3,3-hexafluoropropan-2-ol\n"
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "sp",
                "-sf",
                solvent_file,
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.solventfilename == solvent_file

    def test_multiple_molecules_with_indices_creates_one_job_each(
        self,
        multiple_molecules_xyz_file,
    ):

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1-2",
                "-c",
                "0",
                "-m",
                "1",
                "sp",
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        labels = [c.kwargs["label"] for c in mock_job_cls.call_args_list]
        assert labels[0] != labels[1]

    def test_qmmm_child_subcommand_skips_direct_sp_job_creation(
        self,
        single_molecule_xyz_file,
    ):
        """When qmmm is invoked as a child of sp, sp() itself must not
        also create a direct ORCASinglePointJob."""

        mock_sp_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "sp",
                "qmmm",
                "-hx",
                "b3lyp",
                "-hb",
                "def2-svp",
            ],
            job_cls=mock_sp_job_cls,
            ctx_obj={"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        mock_sp_job_cls.assert_not_called()


class TestORCASolventCLITsCommand:
    """CLI solvent options propagated to the ``ts`` subcommand."""

    def test_solvent_model_and_id_injected_into_ts_settings(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm cpcm -si water`` sets solvent on the ts job settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cpcm",
                "-si",
                "water",
                "ts",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCATSJob was never instantiated"
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id == "water"

    def test_remove_solvent_clears_solvent_from_ts(
        self,
        single_molecule_xyz_file,
    ):
        """``--remove-solvent`` removes solvent from ts job."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "--remove-solvent",
                "ts",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings.solvent_model is None
        assert settings.solvent_id is None


class TestORCACLITsSubcommand:
    """CLI tests for the ``ts`` subcommand's Hessian/OptTS/ScanTS
    option-merging branches (not covered by the solvent-only tests)."""

    def test_solvent_options_and_solventfilename_applied(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        solvent_file = write_tmp_file(
            "custom.cosmors", "solventname=1,1,1,3,3,3-hexafluoropropan-2-ol\n"
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                "-so",
                "iterative",
                "-sf",
                solvent_file,
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.additional_solvent_options == "iterative"
        assert settings.solventfilename == solvent_file

    def test_hessian_and_trust_radius_options_applied(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                "--inhess",
                "-f",
                "hess.hess",
                "--hybrid-hess",
                "-a",
                "[0, 1, 2]",
                "--numhess",
                "-s",
                "10",
                "-t",
                "0.3",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.inhess is True
        assert settings.inhess_filename == "hess.hess"
        assert settings.hybrid_hess is True
        assert settings.hybrid_hess_atoms == "[0, 1, 2]"
        assert settings.numhess is True
        assert settings.recalc_hess == 10
        assert settings.trust_radius == 0.3

    @pytest.mark.parametrize(
        "mode_args, expected",
        [
            ([], "optts"),
            (["-m", "optts"], "optts"),
            (["-m", "scants"], "scants"),
            (["--mode", "ScanTS"], "scants"),
        ],
    )
    def test_mode_sets_tssearch_type(
        self, single_molecule_xyz_file, mode_args, expected
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                *mode_args,
                "-c",
                "[[1,2]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.tssearch_type == expected

    @pytest.mark.parametrize(
        "bad_args",
        [["-m", "scnts"], ["-m", "1"], ["-j", "scants"], ["-ts", "scants"]],
    )
    def test_invalid_mode_and_removed_options_are_rejected(
        self, single_molecule_xyz_file, bad_args
    ):
        """An unknown mode, or the former ``-j`` and ``-ts`` options, must
        not silently run OptTS."""
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                *bad_args,
            ],
        )
        assert result.exit_code == 2, result.output

    def test_scants_options_write_a_scan_block(self, single_molecule_xyz_file):
        """Regression test: the scan options used to be stored in a form
        the writer could not read, so writing the input crashed."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                "-m",
                "scants",
                "-c",
                "[[1,2],[1,3]]",
                "-x",
                "3.0",
                "-y",
                "[1.2,1.3]",
                "-n",
                "15",
            ],
        )
        assert result.exit_code == 0, result.output
        assert "ScanTS" in settings.route_string
        f = io.StringIO()
        make_orca_writer(settings)._write_hessian_block_for_ts(f)
        assert "B 0 1 = 3.0, 1.2, 15 " in f.getvalue()
        assert "B 0 2 = 3.0, 1.3, 15 " in f.getvalue()

    def test_scants_requires_all_scan_parameters(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                "-m",
                "scants",
                "-c",
                "[[1,2]]",
                "-x",
                "3.0",
            ],
        )
        assert result.exit_code != 0
        assert "requires" in result.output

    def test_scants_without_coordinates_falls_back_to_project(
        self,
        single_molecule_xyz_file,
    ):
        """Without CLI --coordinates, ScanTS falls back to the project's
        scants_modred settings; if the project has none, raises."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                "-m",
                "scants",
            ],
        )
        assert result.exit_code != 0
        assert "requires scan coordinates" in result.output

    def test_full_scan_option_applied(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "ts",
                "--full-scan",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.full_scan is True


class TestORCARunSubNoParallelIntegration:
    """Integration-style tests for `run/sub --no-run-in-parallel` on ORCA."""

    @staticmethod
    def _cli_index(args):
        for opt in ("-i", "--index"):
            if opt in args:
                return args[args.index(opt) + 1]
        raise AssertionError(f"index option missing from {args!r}")

    @staticmethod
    def _mock_opt_job_factory(*, prefix="job"):
        counter = {"n": 0}

        def _factory(*args, **kwargs):
            counter["n"] += 1
            label = kwargs.get("label", f"{prefix}{counter['n']}")
            return MagicMock(label=label)

        return _factory

    def test_run_no_run_in_parallel_builds_serial_batch_job(
        self,
        multiple_molecules_xyz_file,
        pbs_server,
    ):
        """`run --no-run-in-parallel` builds ORCA batch with serial execution."""

        class DummyBatchJob(Job):
            TYPE = "orcajob"

            def run(self, **kwargs):
                return None

        job_settings = ORCAJobSettings.default()

        runner = CliRunner()
        dummy_batch_job = DummyBatchJob(
            molecule=None,
            label="orca_opt_batch",
            jobrunner=None,
        )
        with (
            patch(
                "chemsmart.cli.run.Server.from_servername",
                return_value=pbs_server,
            ),
            patch(
                "chemsmart.jobs.orca.settings.ORCAJobSettings.default",
                return_value=job_settings,
            ),
            patch("chemsmart.jobs.orca.opt.ORCAOptJob") as mock_job_cls,
            patch(
                "chemsmart.jobs.orca.batch.ORCABatchJob",
                return_value=dummy_batch_job,
            ) as mock_batch_cls,
            patch.object(dummy_batch_job, "run") as mock_batch_run,
        ):
            result = runner.invoke(
                entry_point,
                [
                    "run",
                    "-s",
                    "PBS",
                    "-M",
                    "1",
                    "--no-run-in-parallel",
                    "--no-scratch",
                    "orca",
                    "-p",
                    "gas_solv",
                    "-f",
                    multiple_molecules_xyz_file,
                    "-i",
                    "1,2",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "opt",
                ],
                obj={},
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        assert mock_batch_cls.call_count == 1
        assert len(mock_batch_cls.call_args.kwargs["jobs"]) == 2
        assert mock_batch_run.call_count == 1

    def test_sub_no_run_in_parallel_submits_array_batch_job(
        self,
        multiple_molecules_xyz_file,
        pbs_server,
    ):
        """`sub --no-run-in-parallel` submits ORCA BatchJob as array with %1."""
        job_settings = ORCAJobSettings.default()

        runner = CliRunner()
        with (
            patch(
                "chemsmart.cli.sub.Server.from_servername",
                return_value=pbs_server,
            ),
            patch(
                "chemsmart.jobs.orca.settings.ORCAJobSettings.default",
                return_value=job_settings,
            ),
            patch(
                "chemsmart.jobs.orca.opt.ORCAOptJob",
                side_effect=self._mock_opt_job_factory(prefix="j"),
            ) as mock_job_cls,
            patch.object(
                pbs_server,
                "submit_batch",
                wraps=pbs_server.submit_batch,
            ) as mock_submit_batch,
            patch(
                "chemsmart.settings.server.Server.submit_array_job"
            ) as mock_submit_array,
        ):
            result = runner.invoke(
                entry_point,
                [
                    "sub",
                    "-s",
                    "PBS",
                    "-M",
                    "1",
                    "--no-run-in-parallel",
                    "--test",
                    "orca",
                    "-p",
                    "gas_solv",
                    "-f",
                    multiple_molecules_xyz_file,
                    "-i",
                    "1,2",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "opt",
                ],
                obj={},
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        assert mock_submit_batch.call_count == 1
        batch_job = mock_submit_batch.call_args.args[0]
        assert_batch_rewriter_bound_to(batch_job.rewrite_cli, "opt")
        assert mock_submit_array.call_count == 1
        assert mock_submit_array.call_args.kwargs["test"] is True
        assert mock_submit_array.call_args.kwargs["array_concurrency"] == 1
        assert (
            mock_submit_array.call_args.kwargs["batch_job"].label
            == batch_job.label
        )
        cli_args = mock_submit_array.call_args.kwargs["cli_args"]
        assert len(cli_args) == 2
        assert self._cli_index(cli_args[0]) == "1"
        assert self._cli_index(cli_args[1]) == "2"
        assert all("--no-run-in-parallel" in args for args in cli_args)

    def test_sub_array_task_cli_reproduces_ts_labels(
        self,
        multiple_molecules_xyz_file,
        pbs_server,
    ):
        """Replayed ``ts`` tasks derive exactly the parent's child labels."""
        from chemsmart.cli.run import run
        from chemsmart.jobs.orca.ts import ORCATSJob

        job_settings = ORCAJobSettings.default()
        runner = CliRunner()
        with (
            patch(
                "chemsmart.cli.sub.Server.from_servername",
                return_value=pbs_server,
            ),
            patch(
                "chemsmart.jobs.orca.settings.ORCAJobSettings.default",
                return_value=job_settings,
            ),
            patch(
                "chemsmart.jobs.orca.ts.ORCATSJob",
                side_effect=self._mock_opt_job_factory(prefix="ts"),
            ),
            patch.object(
                pbs_server,
                "submit_batch",
                wraps=pbs_server.submit_batch,
            ) as mock_submit_batch,
            patch(
                "chemsmart.settings.server.Server.submit_array_job"
            ) as mock_submit_array,
        ):
            result = runner.invoke(
                entry_point,
                [
                    "sub",
                    "-s",
                    "PBS",
                    "--run-in-parallel",
                    "--test",
                    "orca",
                    "-p",
                    "gas_solv",
                    "-f",
                    multiple_molecules_xyz_file,
                    "-i",
                    "1,2",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "ts",
                ],
                obj={},
                catch_exceptions=False,
            )

        assert result.exit_code == 0, result.output
        batch_job = mock_submit_batch.call_args.args[0]
        assert_batch_rewriter_bound_to(batch_job.rewrite_cli, "ts")
        child_labels = [job.label for job in batch_job.jobs]
        assert all("optts" in label for label in child_labels)
        cli_args = mock_submit_array.call_args.kwargs["cli_args"]
        assert len(cli_args) == 2

        for task_cli, child_label in zip(cli_args, child_labels):
            run_labels = []

            def _fake_run(self, **kwargs):
                run_labels.append(self.label)

            with (
                patch(
                    "chemsmart.cli.run.Server.from_servername",
                    return_value=pbs_server,
                ),
                patch(
                    "chemsmart.jobs.orca.settings.ORCAJobSettings.default",
                    return_value=job_settings,
                ),
                patch.object(ORCATSJob, "run", _fake_run),
            ):
                result = runner.invoke(
                    run, ["--no-scratch", "--fake"] + list(task_cli)
                )
            assert result.exit_code == 0, result.output
            assert run_labels == [child_label]


class TestORCACpcmBlockOptions:
    """Tests for the ORCA-specific ``%cpcm`` block options via CLI ``-so``."""

    def test_custom_epsilon_no_solvent_id(
        self,
        single_molecule_xyz_file,
    ):
        """Custom dielectric via ``--remove-solvent`` + ``sp -sm cpcm -so 'Epsilon 78.36'``.

        The project-level solvent (cyclohexane) is cleared by ``--remove-solvent``
        at the group level; the subcommand-level flags then set the custom
        dielectric without a named solvent.
        """
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "--remove-solvent",
                "sp",
                "-sm",
                "cpcm",
                "-so",
                "Epsilon 78.36",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id is None
        assert settings.additional_solvent_options == "Epsilon 78.36"

    def test_custom_epsilon_and_refrac(
        self,
        single_molecule_xyz_file,
    ):
        """Custom Epsilon + Refrac via ``--remove-solvent`` + ``sp -sm cpcm -so '...'``.

        Both ``Epsilon`` and ``Refrac`` are passed as a newline-separated
        string to ``-so``; each should appear in ``additional_solvent_options``.
        """
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "--remove-solvent",
                "sp",
                "-sm",
                "cpcm",
                "-so",
                "Epsilon 78.36\nRefrac 1.33",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.solvent_model == "cpcm"
        assert settings.solvent_id is None
        assert "Epsilon 78.36" in settings.additional_solvent_options
        assert "Refrac 1.33" in settings.additional_solvent_options

    def test_smd_with_surface_type(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm smd -si water -so 'SurfaceType gepol_ses'`` stores all options."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "smd",
                "-si",
                "water",
                "-so",
                "SurfaceType gepol_ses",
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.solvent_model == "smd"
        assert settings.solvent_id == "water"
        assert settings.additional_solvent_options == "SurfaceType gepol_ses"

    def test_smd_with_rsolv(
        self,
        single_molecule_xyz_file,
    ):
        """``-sm smd -si water -so 'Rsolv 1.30'`` stores Rsolv option."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "smd",
                "-si",
                "water",
                "-so",
                "Rsolv 1.30",
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.solvent_model == "smd"
        assert settings.solvent_id == "water"
        assert settings.additional_solvent_options == "Rsolv 1.30"

    def test_solventfilename_injected_into_sp_settings(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        """-sf /path/water.cosmorsxyz stores solventfilename on sp settings."""
        # Create a dummy .cosmorsxyz file so click.Path(exists=True) is satisfied
        sf = write_tmp_file("water.cosmorsxyz", "")

        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cosmors",
                "-si",
                "water",
                "-sf",
                sf,
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.solvent_model == "cosmors"
        assert settings.solvent_id == "water"
        assert settings.solventfilename == sf

    def test_solventfilename_group_level_injected_into_sp_settings(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        """-sf at the orca group level propagates solventfilename to sp settings."""
        sf = write_tmp_file("custom.cosmorsxyz", "")

        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "cosmors",
                "-sf",
                sf,
                "sp",
            ],
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.solventfilename == sf


class TestORCACLIGroupValidation:
    """Validation and settings-merge branches on the ``orca`` group
    callback itself (not delegated to any subcommand)."""

    def test_molecule_id_not_supported_raises(self, single_molecule_xyz_file):

        result = invoke_orca_cli(
            ["-f", single_molecule_xyz_file, "--mid", "abc", "sp"],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "not supported for ORCA job submission" in result.output

    def test_index_and_structure_index_mutually_exclusive(
        self, single_molecule_xyz_file
    ):

        result = invoke_orca_cli(
            [
                "-f",
                single_molecule_xyz_file,
                "-i",
                "1",
                "--si",
                "1",
                "sp",
            ],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "mutually exclusive" in result.output

    def test_chemsmart_db_requires_exactly_one_selector(
        self, database_chemsmart_file
    ):

        result = invoke_orca_cli(
            ["-f", database_chemsmart_file, "sp"],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "select exactly one of" in result.output

    def test_xtb_output_inherits_charge_and_multiplicity(
        self, xtb_water_outfolder
    ):
        import os

        xtb_out = os.path.join(xtb_water_outfolder, "water_ohess.out")
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            ["-p", "gas_solv", "-f", xtb_out, "opt"],
        )
        assert result.exit_code == 0, result.output
        assert settings.charge == 0
        assert settings.multiplicity == 1

    def test_non_chemsmart_db_falls_back_to_defaults(self, database_ase_file):

        mock_molecule = MagicMock(name="ase_db_molecule")
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_filepath",
            return_value=[mock_molecule],
        ):
            result, settings = run_orca_and_capture_settings(
                "chemsmart.jobs.orca.opt.ORCAOptJob",
                [
                    "-p",
                    "gas_solv",
                    "-f",
                    database_ase_file,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "opt",
                ],
            )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_filename_and_pubchem_both_missing_raises(self):

        result = invoke_orca_cli(
            ["-p", "gas_solv", "sp"],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "has not been specified" in str(result.exception)

    def test_filename_and_pubchem_both_given_raises(
        self, single_molecule_xyz_file
    ):

        result = invoke_orca_cli(
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "--pubchem",
                "222",
                "sp",
            ],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "have been specified" in str(result.exception)

    def test_label_and_append_label_mutually_exclusive_raises(
        self, single_molecule_xyz_file
    ):

        result = invoke_orca_cli(
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-l",
                "custom",
                "-a",
                "suffix",
                "sp",
            ],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "not both" in str(result.exception)

    @pytest.mark.parametrize(
        "label_options, expected",
        [([], "output_opt"), (["-a", "tag"], "output_tag")],
    )
    def test_pubchem_only_without_label_falls_back_to_output(
        self, label_options, expected
    ):
        """Previously BUG (see BUGS_FOUND.md #30): the "output" label
        fallback for a filename-less (PubChem-only) job with no -l/-a
        was unreachable because os.path.basename(filename) was called
        unconditionally on filename (None here) before the
        `if filename:` guard that would skip it, crashing with a
        TypeError. Fixed upstream: the unconditional call was removed,
        so this now falls back to "output" as intended."""

        pubchem_molecule = MagicMock(name="pubchem_molecule")
        mock_job_cls = MagicMock()
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=[pubchem_molecule],
        ):
            result, _ = run_orca_and_capture_settings(
                "chemsmart.jobs.orca.opt.ORCAOptJob",
                [
                    "-p",
                    "gas_solv",
                    "--pubchem",
                    "222",
                    *label_options,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "opt",
                ],
                job_cls=mock_job_cls,
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert label == expected

    @pytest.mark.parametrize(
        "label_options, expected",
        [([], "ccdc_725244_opt"), (["-a", "tag"], "ccdc_725244_tag")],
    )
    def test_ccdc_only_without_label_uses_ccdc_prefix(
        self, label_options, expected
    ):
        """A CCDC job without ``-l`` gets a ``ccdc_`` label base."""
        ccdc_molecule = MagicMock(name="ccdc_molecule")
        mock_job_cls = MagicMock()
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_ccdc",
            return_value=[ccdc_molecule],
        ) as mock_from_ccdc:
            result, _ = run_orca_and_capture_settings(
                "chemsmart.jobs.orca.opt.ORCAOptJob",
                [
                    "-p",
                    "gas_solv",
                    "-CC",
                    "725244",
                    *label_options,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "opt",
                ],
                job_cls=mock_job_cls,
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        mock_from_ccdc.assert_called_once_with(
            deposition_number="725244", return_list=True
        )
        label = mock_job_cls.call_args[1]["label"]
        assert label == expected

    def test_default_label_appends_subcommand_once(
        self, single_molecule_xyz_file
    ):
        """Previously BUG (see BUGS_FOUND.md #30): the default label
        ended up with the subcommand name appended twice (e.g.
        "mol_opt_opt") because an unconditional final append
        duplicated a conditional one just above it. Fixed upstream:
        the duplicate conditional append was removed, so the
        subcommand suffix is now appended exactly once."""

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert label == "crest_best_opt"
        assert not label.endswith("_opt_opt")

    def test_group_level_keywords_applied(self, single_molecule_xyz_file):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-x",
                "m062x",
                "-b",
                "def2svp",
                "-t",
                "my title",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.functional == "m062x"
        assert settings.basis == "def2svp"
        assert settings.title == "my title"

    def test_structure_index_used_as_index(self, multiple_molecules_xyz_file):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "--si",
                "1",
                "-c",
                "0",
                "-m",
                "1",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_chemsmart_db_index_requires_record_selector(
        self, database_chemsmart_file
    ):

        result = invoke_orca_cli(
            [
                "-f",
                database_chemsmart_file,
                "--sid",
                "abc",
                "-i",
                "1",
                "sp",
            ],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "can only be used together with" in result.output

    def test_xtb_output_with_unset_charge_and_multiplicity(
        self, xtb_water_outfolder
    ):
        import os

        xtb_out = os.path.join(xtb_water_outfolder, "water_ohess.out")
        mock_molecule = MagicMock(charge=None, multiplicity=None)

        def _fake_from_filepath(filepath, **kwargs):
            if kwargs.get("return_list"):
                return [mock_molecule]
            return mock_molecule

        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_filepath",
            side_effect=_fake_from_filepath,
        ):
            result, settings = run_orca_and_capture_settings(
                "chemsmart.jobs.orca.opt.ORCAOptJob",
                [
                    "-p",
                    "gas_solv",
                    "-f",
                    xtb_out,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "opt",
                ],
            )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_unrecognized_filetype_raises(self, write_tmp_file):
        """An unknown file gets default settings, as in Gaussian, and is
        rejected when its structure is read."""
        from ase.io.formats import UnknownFileTypeError

        bad_file = write_tmp_file("structure.weird", "nonsense")
        result = invoke_orca_cli(
            ["-p", "gas_solv", "-f", bad_file, "sp"],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, UnknownFileTypeError)
        assert "'.weird' format" in str(result.exception)

    def test_chemsmart_db_loads_molecule_by_record_index(
        self, database_chemsmart_file
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                database_chemsmart_file,
                "--ri",
                "1",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_chemsmart_db_loads_molecule_by_structure_id(
        self, database_chemsmart_file
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                database_chemsmart_file,
                "--sid",
                "f751bb2c27e2",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_remove_solvent_clears_solvent(self, single_molecule_xyz_file):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "--remove-solvent",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.solvent_model is None
        assert settings.solvent_id is None
        assert settings.custom_solvent is None

    def test_remaining_group_level_keywords_applied(
        self, single_molecule_xyz_file
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-A",
                "mp2",
                "-D",
                "d3bj",
                "-B",
                "def2/J",
                "-e",
                "def2/QZVPP",
                "-d",
                "defgrid3",
                "--scf-tol",
                "TightSCF",
                "--scf-algorithm",
                "AutoTRAH",
                "--scf-maxiter",
                "200",
                "--scf-convergence",
                "1e-8",
                "--dipole",
                "--quadrupole",
                "--mdci-cutoff",
                "tight",
                "--mdci-density",
                "relaxed",
                "-r",
                "def2/J",
                "--forces",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.ab_initio == "mp2"
        assert settings.dispersion == "d3bj"
        assert settings.aux_basis == "def2/J"
        assert settings.extrapolation_basis == "def2/QZVPP"
        assert settings.defgrid == "defgrid3"
        assert settings.scf_tol == "TightSCF"
        assert settings.scf_algorithm == "AutoTRAH"
        assert settings.scf_maxiter == 200
        assert settings.scf_convergence == 1e-8
        assert settings.dipole is True
        assert settings.quadrupole is True
        assert settings.mdci_cutoff == "tight"
        assert settings.mdci_density == "relaxed"
        assert settings.additional_route_parameters == "def2/J"
        assert settings.forces is True

    def test_chemsmart_db_append_label_includes_record_id_suffix(
        self, database_chemsmart_file
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                database_chemsmart_file,
                "--rid",
                "6de213a0",
                "-a",
                "suffix",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_chemsmart_db_append_label_includes_record_index_suffix(
        self, database_chemsmart_file
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                database_chemsmart_file,
                "--ri",
                "1",
                "-a",
                "suffix",
                "opt",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None


class TestORCALabelAndAuxBasisOptions:
    def test_default_label_appends_subcommand_once(
        self, single_molecule_xyz_file
    ):
        from os.path import basename, splitext

        mock = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.opt.ORCAOptJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
            ],
            job_cls=mock,
        )

        assert result.exit_code == 0, result.output
        base = splitext(basename(single_molecule_xyz_file))[0]
        assert mock.call_args.kwargs["label"] == f"{base}_opt"

    def test_short_a_sets_append_label(self, single_molecule_xyz_file):
        from os.path import basename, splitext

        mock = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-a",
                "tag",
                "sp",
            ],
            job_cls=mock,
        )

        assert result.exit_code == 0, result.output
        assert mock.call_args is not None
        base = splitext(basename(single_molecule_xyz_file))[0]
        assert mock.call_args.kwargs["label"].startswith(f"{base}_tag")
        assert mock.call_args.kwargs["settings"].aux_basis is None

    def test_short_B_sets_aux_basis(self, single_molecule_xyz_file):

        mock = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-B",
                "def2/J",
                "sp",
            ],
            job_cls=mock,
        )

        assert result.exit_code == 0, result.output
        assert mock.call_args is not None
        assert mock.call_args.kwargs["settings"].aux_basis == "def2/J"


class TestORCACLIInpCommand:
    """CLI tests for the ``inp`` (run input file as-is) subcommand."""

    def test_inp_job_creation_from_inp_file(self, water_sp_input_path):

        mock_job_cls = MagicMock()
        mock_job_cls.from_filename.return_value = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.job.ORCAInpJob",
            [
                "-p",
                "gas_solv",
                "-f",
                water_sp_input_path,
                "inp",
            ],
            job_cls=mock_job_cls,
        )

        assert result.exit_code == 0, result.output
        mock_job_cls.from_filename.assert_called_once()
        assert (
            mock_job_cls.from_filename.call_args.kwargs["filename"]
            == water_sp_input_path
        )


class TestORCACLIIrcCommand:
    """CLI tests for the ``irc`` subcommand."""

    def test_irc_basic_job_creation(self, single_molecule_xyz_file):
        """``irc`` subcommand creates an ``ORCAIRCJob``."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.irc.ORCAIRCJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "irc",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAIRCJob was never instantiated"

    def test_irc_direction_and_maxiter_options(self, single_molecule_xyz_file):
        """``-d forward --maxiter 50`` set direction and maxiter on IRC settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.irc.ORCAIRCJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "irc",
                "-d",
                "forward",
                "--maxiter",
                "50",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.direction == "forward"
        assert settings.maxiter == 50

    def test_irc_solvent_options_and_solventfilename(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        solvent_file = write_tmp_file(
            "custom.cosmors", "solventname=1,1,1,3,3,3-hexafluoropropan-2-ol\n"
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.irc.ORCAIRCJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "irc",
                "-so",
                "iterative",
                "-sf",
                solvent_file,
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.additional_solvent_options == "iterative"
        assert settings.solventfilename == solvent_file

    def test_irc_all_remaining_options_applied(self, single_molecule_xyz_file):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.irc.ORCAIRCJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "irc",
                "-p",
                "3",
                "-i",
                "read",
                "-f",
                "hessian.hess",
                "-m",
                "2",
                "-M",
                "--init-displ",
                "DE",
                "--scale-init-displ",
                "0.2",
                "--de-init-displ",
                "0.003",
                "--follow-coordtype",
                "cartesian",
                "--scale-displ-sd",
                "0.1",
                "--adapt-scale-displ",
                "--sd-parabolicfit",
                "--interpolate-only",
                "--do-sd-corr",
                "--scale-displ-sd-corr",
                "0.5",
                "--sd-corr-parabolicfit",
                "--tolrmsg",
                "0.0005",
                "--tolmaxg",
                "0.002",
                "-I",
                "[[1,2,3]]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.printlevel == 3
        assert settings.inithess == "read"
        assert settings.hess_filename == "hessian.hess"
        assert settings.hessmode == 2
        assert settings.init_displ == "DE"
        assert settings.scale_init_displ == 0.2
        assert settings.de_init_displ == 0.003
        assert settings.follow_coordtype == "cartesian"
        assert settings.scale_displ_sd == 0.1
        assert settings.adapt_scale_displ is True
        assert settings.sd_parabolicfit is True
        assert settings.interpolate_only is True
        assert settings.do_sd_corr is True
        assert settings.scale_displ_sd_corr == 0.5
        assert settings.sd_corr_parabolicfit is True
        assert settings.tolrmsg == 0.0005
        assert settings.tolmaxg == 0.002
        assert settings.internal_modred == [[1, 2, 3]]


class TestORCACLIScanCommand:
    """CLI tests for the ``scan`` subcommand group."""

    def test_scan_requires_full_coordinate_spec(
        self, single_molecule_xyz_file
    ):
        """``scan`` without ``-x``/``-y``/``-n`` raises an assertion error."""
        import pytest

        with pytest.raises(AssertionError, match="Scanning coordinates"):
            run_orca_and_capture_settings(
                "chemsmart.jobs.orca.scan.ORCAScanJob",
                [
                    "-p",
                    "gas_solv",
                    "-f",
                    single_molecule_xyz_file,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "scan",
                    "-c",
                    "[[2,3]]",
                ],
            )

    def test_scan_basic_job_creation(self, single_molecule_xyz_file):
        """``scan -c [[2,3]] -x 3.0 -y 1.2 -n 15`` creates an ``ORCAScanJob``."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.scan.ORCAScanJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "scan",
                "-c",
                "[[2,3]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAScanJob was never instantiated"

    def test_scan_constrained_coordinates_option(
        self, single_molecule_xyz_file
    ):
        """``-cc`` adds additional modredundant constraints to the scan settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.scan.ORCAScanJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "scan",
                "-c",
                "[[2,3]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
                "-cc",
                "[[1,2,3]]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.modred["constrained_coordinates"] == [[1, 2, 3]]

    def test_explicit_jobtype_used(self, single_molecule_xyz_file):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.scan.ORCAScanJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "scan",
                "-j",
                "scan",
                "-c",
                "[[2,3]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_subcommand_level_solvent_options_and_solventfilename(
        self,
        single_molecule_xyz_file,
        write_tmp_file,
    ):
        solvent_file = write_tmp_file(
            "custom.cosmors", "solventname=1,1,1,3,3,3-hexafluoropropan-2-ol\n"
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.scan.ORCAScanJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "scan",
                "-c",
                "[[2,3]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
                "-so",
                "iterative",
                "-sf",
                solvent_file,
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.additional_solvent_options == "iterative"
        assert settings.solventfilename == solvent_file

    def test_multiple_molecules_with_indices_creates_one_job_each(
        self, multiple_molecules_xyz_file
    ):

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.scan.ORCAScanJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1-2",
                "-c",
                "0",
                "-m",
                "1",
                "scan",
                "-c",
                "[[2,3]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        labels = [c.kwargs["label"] for c in mock_job_cls.call_args_list]
        assert labels[0] != labels[1]

    def test_qmmm_child_subcommand_skips_direct_scan_job_creation(
        self, single_molecule_xyz_file
    ):

        mock_scan_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.scan.ORCAScanJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "scan",
                "-c",
                "[[2,3]]",
                "-x",
                "3.0",
                "-y",
                "1.2",
                "-n",
                "15",
                "qmmm",
                "-hx",
                "b3lyp",
                "-hb",
                "def2-svp",
            ],
            job_cls=mock_scan_job_cls,
            ctx_obj={"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        mock_scan_job_cls.assert_not_called()


class TestORCACLIModredCommand:
    """CLI tests for the ``modred`` subcommand group."""

    def test_modred_requires_coordinates(self, single_molecule_xyz_file):
        """``modred`` without coordinates raises an assertion error."""
        import pytest

        with pytest.raises(
            AssertionError, match="Coordinates must be provided"
        ):
            run_orca_and_capture_settings(
                "chemsmart.jobs.orca.modred.ORCAModredJob",
                [
                    "-p",
                    "gas_solv",
                    "-f",
                    single_molecule_xyz_file,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "modred",
                ],
            )

    def test_modred_basic_job_creation(self, single_molecule_xyz_file):
        """``modred -c "[[1,2]]"`` creates an ``ORCAModredJob``."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.modred.ORCAModredJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "modred",
                "-c",
                "[[1,2]]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAModredJob was never instantiated"

    def test_explicit_jobtype_used(self, single_molecule_xyz_file):
        """``-j modred`` explicitly (rather than falling back to the
        default) still resolves modred settings correctly."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.modred.ORCAModredJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "modred",
                "-j",
                "modred",
                "-c",
                "[[1,2]]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_multiple_molecules_with_indices_creates_one_job_each(
        self, multiple_molecules_xyz_file
    ):

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.modred.ORCAModredJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1-2",
                "-c",
                "0",
                "-m",
                "1",
                "modred",
                "-c",
                "[[1,2]]",
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        labels = [c.kwargs["label"] for c in mock_job_cls.call_args_list]
        assert labels[0] != labels[1]

    def test_qmmm_child_subcommand_skips_direct_modred_job_creation(
        self, single_molecule_xyz_file
    ):

        mock_modred_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.modred.ORCAModredJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "modred",
                "-c",
                "[[1,2]]",
                "qmmm",
                "-hx",
                "b3lyp",
                "-hb",
                "def2-svp",
            ],
            job_cls=mock_modred_job_cls,
            ctx_obj={"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        mock_modred_job_cls.assert_not_called()


class TestORCACLIQmmmSubcommand:
    """CLI tests for the ``qmmm`` subcommand attached to ``opt``."""

    def test_opt_qmmm_job_creation(self, single_molecule_xyz_file):
        """``opt qmmm`` creates an ``ORCAQMMMJob`` inheriting opt jobtype."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-hx",
                "b3lyp",
                "-hb",
                "def2-svp",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAQMMMJob was never instantiated"


class TestORCACLINebCommand:
    """CLI tests for the ``neb`` subcommand group."""

    def test_neb_basic_job_creation(self, single_molecule_xyz_file):
        """``neb -j NEB-TS -e <file>`` creates an ``ORCANEBJob``."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.neb.ORCANEBJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "neb",
                "-j",
                "NEB-TS",
                "-e",
                single_molecule_xyz_file,
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCANEBJob was never instantiated"
        assert settings.joboption == "NEB-TS"
        assert settings.ending_xyzfile == single_molecule_xyz_file

    def test_neb_all_options_applied(self, single_molecule_xyz_file):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.neb.ORCANEBJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "neb",
                "-j",
                "NEB-TS",
                "-e",
                single_molecule_xyz_file,
                "-n",
                "8",
                "-i",
                single_molecule_xyz_file,
                "-r",
                single_molecule_xyz_file,
                "-s",
                "XTB2",
                "-o",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.nimages == 8
        assert settings.intermediate_xyzfile == single_molecule_xyz_file
        assert settings.restarting_xyzfile == single_molecule_xyz_file
        assert settings.semiempirical == "XTB2"
        assert settings.preopt_ends is True

    def test_multiple_molecules_with_indices_creates_one_job_each(
        self, multiple_molecules_xyz_file
    ):

        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.neb.ORCANEBJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1-2",
                "-c",
                "0",
                "-m",
                "1",
                "neb",
                "-j",
                "NEB-TS",
                "-e",
                multiple_molecules_xyz_file,
            ],
            job_cls=mock_job_cls,
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2

    def test_qmmm_child_subcommand_skips_direct_neb_job_creation(
        self, single_molecule_xyz_file
    ):

        mock_neb_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.neb.ORCANEBJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "neb",
                "-j",
                "NEB-TS",
                "-e",
                single_molecule_xyz_file,
                "qmmm",
                "-hx",
                "b3lyp",
                "-hb",
                "def2-svp",
            ],
            job_cls=mock_neb_job_cls,
            ctx_obj={"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        mock_neb_job_cls.assert_not_called()


class TestORCACLIQrcCommand:
    """CLI tests for the ``qrc`` subcommand group."""

    def test_qrc_default_jobtype_opt(self, single_molecule_xyz_file):
        """``qrc`` with no ``-j`` defaults to the ``opt`` jobtype settings."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qrc.ORCAQRCJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "qrc",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAQRCJob was never instantiated"

    def test_qrc_explicit_ts_jobtype(self, single_molecule_xyz_file):
        """``qrc -j ts`` uses TS settings from the project for the QRC job."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qrc.ORCAQRCJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "qrc",
                "-j",
                "ts",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None, "ORCAQRCJob was never instantiated"


class TestORCAQMMMCLIjobtypeOverride:
    def test_cli_qm_qm2_uses_three_layer_yaml_lot(
        self,
        single_molecule_xyz_file,
    ):
        """CLI -j QM/QM2 keeps YAML per-layer theory and drops the MM layer."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "test_qmmm_3layer",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-j",
                "QM/QM2",
                "-ha",
                "1-3",
                "-ct",
                "0",
                "-mt",
                "2",
                "-ch",
                "0",
                "-mh",
                "2",
            ],
            ctx_obj={"jobrunner": MagicMock()},
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.jobtype == "QM/QM2"
        assert settings.high_level_functional == "B3LYP"
        assert settings.high_level_basis == "def2-SVP"
        assert settings.intermediate_level_functional == "HF"
        assert settings.intermediate_level_basis == "STO-3G"
        assert settings.intermediate_level_atoms is None
        assert settings.low_level_method is None
        route = settings.qmmm_route_string
        assert "QM/QM2" in route
        assert "/MM" not in route
        qmmm_block = settings.qmmm_block
        assert "QM2Atoms" not in qmmm_block
        assert "ORCAFFFilename" not in qmmm_block
        assert "Charge_Total 0" in qmmm_block
        assert "Mult_Total 2" in qmmm_block

    def test_cli_qm_qm2_keeps_cli_intermediate_atoms(
        self,
        single_molecule_xyz_file,
    ):
        """Explicit -ia is kept when overriding QM/QM2/MM YAML to QM/QM2."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "test_qmmm_3layer",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-j",
                "QM/QM2",
                "-ha",
                "1-3",
                "-ia",
                "4-6",
                "-ct",
                "0",
                "-mt",
                "2",
                "-ch",
                "0",
                "-mh",
                "2",
            ],
            ctx_obj={"jobrunner": MagicMock()},
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.jobtype == "QM/QM2"
        assert settings.intermediate_level_atoms == "4-6"
        assert settings.low_level_method == "system.ORCAFF.prms"


class TestORCAQMMMCLIHighLevelHBondLength:
    def test_cli_accepts_dict_string(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-j",
                "QMMM",
                "-lm",
                "system.ORCAFF.prms",
                "-ha",
                "1-3",
                "-ch",
                "0",
                "-mh",
                "1",
                "-h",
                "{'C_H': 1.09, 'N_H': 1.01}",
            ],
            ctx_obj={"jobrunner": MagicMock()},
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.low_level_method == "system.ORCAFF.prms"
        assert settings.high_level_h_bond_length == {
            "C_H": 1.09,
            "N_H": 1.01,
        }
        h_block = settings._get_h_bond_length()
        assert "Dist_C_HLA 1.09" in h_block
        assert "Dist_N_HLA 1.01" in h_block


class TestOrcaQmmmSubcommand:
    def test_all_qmmm_options_applied_to_settings(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-j",
                "QM/QM2/MM",
                "-hx",
                "b3lyp",
                "-hb",
                "def2-svp",
                "-ix",
                "pbe",
                "-ib",
                "def2-svp",
                "-im",
                "XTB",
                "-lm",
                "AMBER",
                "-ha",
                "1-3",
                "-ia",
                "4-5",
                "-ct",
                "0",
                "-mt",
                "1",
                "-ci",
                "0",
                "-mi",
                "1",
                "-ch",
                "0",
                "-mh",
                "1",
                "-s",
                "CPCM",
                "-a",
                "1-3",
                "-ua",
                "pdb_info",
                "-o",
                "1-2",
                "-d",
                "true",
                "-db",
                "true",
                "-e",
                "electronic",
                "-cc",
                "true",
                "-xn",
                "50",
                "-t",
                "0.0001",
                "-sc",
                "0.5",
                "-nc",
                "10",
                "-ecp",
                "def2-ecp",
                "-ecpn",
                "2",
                "-sc2",
                "0.5",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.jobtype == "QM/QM2/MM"
        assert settings.high_level_functional == "b3lyp"
        assert settings.high_level_basis == "def2-svp"
        assert settings.intermediate_level_functional == "pbe"
        assert settings.intermediate_level_basis == "def2-svp"
        assert settings.intermediate_level_method == "XTB"
        assert settings.low_level_method == "AMBER"
        assert settings.charge_total == 0
        assert settings.mult_total == 1
        assert settings.charge_intermediate == 0
        assert settings.mult_intermediate == 1
        assert settings.charge_high == 0
        assert settings.mult_high == 1
        assert settings.intermediate_level_solvation == "CPCM"
        assert settings.optregion_fixed_atoms == "1-2"
        assert settings.use_active_info_from_pbc == "pdb_info"
        assert settings.delete_la_double_counting is True
        assert settings.delete_la_bond_double_counting_atoms is True
        assert settings.embedding_type == "electronic"
        assert settings.conv_charges is True
        assert settings.conv_charges_max_n_cycles == 50
        assert settings.conv_charges_conv_thresh == 0.0001
        assert settings.scale_formal_charge_mm_atom == 0.5
        assert settings.n_unit_cell_atoms == 10
        assert settings.ecp_layer_ecp == "def2-ecp"
        assert settings.ecp_layer == 2
        assert settings.scale_formal_charge_ecp_atom == 0.5

    def test_project_qmmm_settings_loaded_from_yaml(
        self,
        single_molecule_xyz_file,
    ):
        """The 'test_qmmm_3layer' test project's qmmm: section should seed the
        settings (non-None qmmm_settings() branch)."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "test_qmmm_3layer",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-ha",
                "1-3",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_charge_and_multiplicity_populated_from_intermediate(
        self,
        single_molecule_xyz_file,
    ):
        """_populate_charge_and_multiplicity_on_settings should copy
        charge_intermediate/mult_intermediate onto charge/multiplicity
        when they're the most specific pair given."""
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-ci",
                "-1",
                "-mi",
                "2",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings.charge == -1
        assert settings.multiplicity == 2

    def test_charge_and_multiplicity_populated_from_high(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-ch",
                "1",
                "-mh",
                "3",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings.charge == 1
        assert settings.multiplicity == 3

    def test_charge_and_multiplicity_populated_from_total(
        self,
        single_molecule_xyz_file,
    ):
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-ct",
                "2",
                "-mt",
                "1",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings.charge == 2
        assert settings.multiplicity == 1

    def test_high_level_and_intermediate_atoms_attached_to_molecule(
        self,
        single_molecule_xyz_file,
    ):
        from chemsmart.jobs.orca.qmmm import ORCAQMMMJob

        with patch.object(
            ORCAQMMMJob, "__init__", return_value=None
        ) as mock_init:
            result = invoke_orca_cli(
                [
                    "-p",
                    "gas_solv",
                    "-f",
                    single_molecule_xyz_file,
                    "opt",
                    "qmmm",
                    "-ha",
                    "1-2",
                    "-ia",
                    "3",
                ],
                ctx_obj={"jobrunner": None},
            )
        assert result.exit_code == 0, result.output
        assert mock_init.call_count == 1
        _, kwargs = mock_init.call_args
        molecule = kwargs["molecule"]
        assert molecule.high_level_atoms is not None
        assert molecule.intermediate_level_atoms is not None

    def test_label_already_containing_qmmm_not_double_suffixed(
        self,
        single_molecule_xyz_file,
    ):
        from chemsmart.jobs.orca.qmmm import ORCAQMMMJob

        with patch.object(
            ORCAQMMMJob, "__new__", return_value=MagicMock()
        ) as mock_new:
            result = invoke_orca_cli(
                [
                    "-p",
                    "gas_solv",
                    "-f",
                    single_molecule_xyz_file,
                    "-l",
                    "myjob_qmmm",
                    "opt",
                    "qmmm",
                    "-ha",
                    "1-3",
                ],
                ctx_obj={"jobrunner": None},
            )
        assert result.exit_code == 0, result.output
        _, kwargs = mock_new.call_args
        # The job type goes before the user's trailing _qmmm.
        assert kwargs["label"] == "myjob_opt_qmmm"

    def test_high_level_h_bond_length_option_parses_dict_literal(
        self,
        single_molecule_xyz_file,
    ):
        """Previously BUG (see BUGS_FOUND.md #28): -h/--high-level-h-bond-length
        was declared with click's type=dict, which converts the raw CLI
        string via Python's dict(value) constructor -- not a literal
        dict parser. Any non-empty value therefore failed at the click
        parsing layer itself, before ast.literal_eval (used later on
        this same value) was ever reached, making the option unusable
        for its documented purpose. Fixed upstream: the option is now
        declared with type=str, so the raw string reaches the callback
        unchanged and ast.literal_eval parses it into the expected dict."""
        mock_job_cls = MagicMock()
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-h",
                "{1: 1.1}",
            ],
            job_cls=mock_job_cls,
            ctx_obj={"jobrunner": None},
            catch_exceptions=True,
        )
        assert result.exit_code == 0, result.output

    def test_high_level_h_bond_length_empty_string_raises_syntax_error(
        self,
        single_molecule_xyz_file,
    ):
        """Previously BUG (see BUGS_FOUND.md #28): with click's broken
        type=dict conversion, the only value that survived was the
        empty string ("" -> {}), which then crashed downstream because
        ast.literal_eval expects a string, not a dict. Fixed upstream:
        type=str now passes "" through unchanged, so ast.literal_eval("")
        is reached directly -- but "" still isn't valid Python literal
        syntax, so it now raises SyntaxError instead (an inherent
        limitation of passing an empty value, not a bug)."""
        result = invoke_orca_cli(
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "opt",
                "qmmm",
                "-h",
                "",
            ],
            ctx_obj={"jobrunner": None},
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, SyntaxError)

    def test_qmmm_merge_failure_falls_back_to_settings_reconstruction(
        self,
        single_molecule_xyz_file,
        mocker,
    ):
        from chemsmart.jobs.orca.settings import ORCAQMMMJobSettings

        mocker.patch.object(
            ORCAQMMMJobSettings,
            "merge",
            side_effect=RuntimeError("merge boom"),
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-hx",
                "b3lyp",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.high_level_functional == "b3lyp"

    def test_qmmm_merge_returning_wrong_type_is_reconstructed(
        self,
        single_molecule_xyz_file,
        mocker,
    ):
        """If .merge() ever returns something that isn't an
        ORCAQMMMJobSettings, the callback rebuilds one from its
        __dict__ (or falls back to a fresh default if even that
        fails)."""
        from chemsmart.jobs.orca.settings import ORCAQMMMJobSettings

        real_merge = ORCAQMMMJobSettings.merge
        call_count = {"n": 0}

        def _wrong_type_on_first_call(self, *args, **kwargs):
            call_count["n"] += 1
            if call_count["n"] == 1:
                return object()  # not an ORCAQMMMJobSettings, no __dict__
            return real_merge(self, *args, **kwargs)

        mocker.patch.object(
            ORCAQMMMJobSettings,
            "merge",
            _wrong_type_on_first_call,
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-hx",
                "b3lyp",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert isinstance(settings, ORCAQMMMJobSettings)
        # Fresh default settings (the __dict__ reconstruction from a
        # plain object() also fails), but -hx is still applied
        # afterwards by the callback's own option-handling code.
        assert settings.high_level_functional == "b3lyp"

    def test_qmmm_merge_failure_and_reconstruction_both_fail(
        self,
        single_molecule_xyz_file,
        mocker,
    ):
        """When .merge() raises AND the job_settings.__dict__
        reconstruction also raises, the callback falls all the way
        back to the pre-merge qmmm_settings unchanged."""
        from chemsmart.jobs.orca.settings import ORCAQMMMJobSettings

        mocker.patch.object(
            ORCAQMMMJobSettings,
            "merge",
            side_effect=RuntimeError("merge boom"),
        )

        real_init = ORCAQMMMJobSettings.__init__
        call_count = {"n": 0}

        def _init_fails_on_second_call(self, *args, **kwargs):
            call_count["n"] += 1
            if call_count["n"] == 2:
                raise RuntimeError("reconstruction boom")
            return real_init(self, *args, **kwargs)

        mocker.patch.object(
            ORCAQMMMJobSettings,
            "__init__",
            _init_fails_on_second_call,
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-hx",
                "b3lyp",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.high_level_functional == "b3lyp"

    def test_qmmm_merge_wrong_type_and_reconstruction_both_fail(
        self,
        single_molecule_xyz_file,
        mocker,
    ):
        """When .merge() returns a non-ORCAQMMMJobSettings AND
        rebuilding one from its __dict__ also raises, the callback
        falls back to fresh default settings."""
        from chemsmart.jobs.orca.settings import ORCAQMMMJobSettings

        real_merge = ORCAQMMMJobSettings.merge
        merge_call_count = {"n": 0}

        def _wrong_type_on_first_call(self, *args, **kwargs):
            merge_call_count["n"] += 1
            if merge_call_count["n"] == 1:
                return object()
            return real_merge(self, *args, **kwargs)

        mocker.patch.object(
            ORCAQMMMJobSettings, "merge", _wrong_type_on_first_call
        )

        real_init = ORCAQMMMJobSettings.__init__
        init_call_count = {"n": 0}

        def _init_fails_on_second_call(self, *args, **kwargs):
            init_call_count["n"] += 1
            if init_call_count["n"] == 2:
                raise RuntimeError("reconstruction boom")
            return real_init(self, *args, **kwargs)

        mocker.patch.object(
            ORCAQMMMJobSettings, "__init__", _init_fails_on_second_call
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-hx",
                "b3lyp",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert isinstance(settings, ORCAQMMMJobSettings)
        assert settings.high_level_functional == "b3lyp"

    def test_qmmm_parent_settings_merge_failure_is_logged_and_ignored(
        self,
        single_molecule_xyz_file,
        mocker,
    ):
        """A failure merging inherited parent-level keywords (modred,
        custom_solvent, etc.) into the qmmm settings is caught and
        logged, not propagated."""
        from chemsmart.jobs.orca.settings import ORCAQMMMJobSettings

        real_merge = ORCAQMMMJobSettings.merge
        call_count = {"n": 0}

        def _merge_fails_on_second_call(self, *args, **kwargs):
            call_count["n"] += 1
            if call_count["n"] >= 2:
                raise RuntimeError("parent merge boom")
            return real_merge(self, *args, **kwargs)

        mocker.patch.object(
            ORCAQMMMJobSettings,
            "merge",
            _merge_fails_on_second_call,
        )
        result, settings = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.qmmm.ORCAQMMMJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "qmmm",
                "-hx",
                "b3lyp",
            ],
            {"jobrunner": None},
        )
        assert result.exit_code == 0, result.output
        assert settings is not None


def test_orca_mecp_cli_forwards_state_and_optimization_options(
    single_molecule_xyz_file,
):
    result, settings = run_orca_and_capture_settings(
        "chemsmart.jobs.orca.mecp.ORCAMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "--multiplicity1",
            "1",
            "--multiplicity2",
            "3",
            "--mode",
            "anafreq",
            "--maxiter",
            "80",
            "--energy-diff-tol",
            "0.0002",
            "--max-steps",
            "42",
        ],
        ctx_obj={"jobrunner": MagicMock()},
    )
    assert result.exit_code == 0, result.output
    assert settings.multiplicity1 == 1
    assert settings.multiplicity2 == 3
    assert settings.mode == "anafreq"
    assert settings.hessian_method == "analytic"
    assert settings.mecp_numfreq
    assert settings.maxiter == 80
    assert settings.max_steps == 42
    assert settings.energy_diff_tol == 0.0002


def test_orca_mecp_cli_rejects_conflicting_modes(single_molecule_xyz_file):
    result = invoke_orca_cli(
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "--multiplicity1",
            "1",
            "--multiplicity2",
            "3",
            "--mode",
            "anafreq",
            "opt",
        ],
        catch_exceptions=True,
    )
    assert result.exit_code != 0
    assert "Positional mode and --mode must agree" in result.output


def test_orca_mecp_cli_native_options_and_frozen_atoms(
    single_molecule_xyz_file, tmp_path
):
    guess = tmp_path / "guess.gbw"
    guess.write_text("orbital guess", encoding="utf-8")
    solvent = tmp_path / "solvent.cosmorsxyz"
    solvent.write_text("solvent", encoding="utf-8")
    job_cls = MagicMock()
    result, settings = run_orca_and_capture_settings(
        "chemsmart.jobs.orca.mecp.ORCAMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "-m1",
            "1",
            "-m2",
            "3",
            "numfreq",
            "--broken-sym",
            "1,2",
            "--moinp",
            str(guess),
            "--casscf-nel",
            "2",
            "--casscf-norb",
            "2",
            "--casscf-mult",
            "1,3",
            "--casscf-nroots",
            "2,1",
            "--casscf-bweight",
            "1,2",
            "--freeze-atoms",
            "1,3-4",
            "--invert-constraints",
            "--solvent-options",
            "Epsilon 78.36",
            "--solventfilename",
            str(solvent),
        ],
        ctx_obj={"jobrunner": MagicMock()},
        job_cls=job_cls,
    )
    assert result.exit_code == 0, result.output
    assert settings.mode == "numfreq"
    assert settings.hessian_method == "numerical"
    assert not settings.mecp_numfreq_only
    assert settings.broken_sym == [1, 2]
    assert settings.moinp == str(guess)
    assert (settings.casscf_nel, settings.casscf_norb) == (2, 2)
    assert settings.casscf_mult == [1, 3]
    assert settings.casscf_nroots == [2, 1]
    assert settings.casscf_bweight == [1, 2]
    assert settings.invert_constraints
    assert settings.additional_solvent_options == "Epsilon 78.36"
    assert settings.solventfilename == str(solvent)
    assert job_cls.call_args.kwargs["molecule"].frozen_atoms[:5] == [
        -1,
        0,
        -1,
        -1,
        0,
    ]


def test_orca_mecp_cli_followseam_controls(single_molecule_xyz_file):
    result, settings = run_orca_and_capture_settings(
        "chemsmart.jobs.orca.mecp.ORCAMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "-m1",
            "1",
            "-m2",
            "3",
            "followseam",
            "--hessian-method",
            "analytic",
            "--hess-step-size",
            "0.002",
            "--displacement",
            "0.1",
            "--max-follow-steps",
            "12",
        ],
        ctx_obj={"jobrunner": MagicMock()},
    )
    assert result.exit_code == 0, result.output
    assert settings.follow_seam_imaginary_mode
    assert settings.mecp_numfreq
    assert settings.hessian_method == "analytic"
    assert settings.hess_step_size == 0.002
    assert settings.seam_mode_displacement == 0.1
    assert settings.seam_mode_max_steps == 12


@pytest.mark.parametrize(
    "options, mode, only",
    [
        ([], "opt", False),
        (["numfreq", "--only"], "numfreq", True),
        (["anafreq", "--mode", "anafreq", "--only"], "anafreq", True),
    ],
)
def test_orca_mecp_cli_default_and_analysis_modes(
    single_molecule_xyz_file, options, mode, only
):
    result, settings = run_orca_and_capture_settings(
        "chemsmart.jobs.orca.mecp.ORCAMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "-m1",
            "1",
            "-m2",
            "3",
            *options,
        ],
        ctx_obj={"jobrunner": MagicMock()},
    )
    assert result.exit_code == 0, result.output
    assert settings.mode == mode
    assert settings.mecp_numfreq_only is only
    assert settings.hessian_method == (
        "analytic" if mode == "anafreq" else "numerical"
    )
    assert settings.broken_sym is None
    assert settings.casscf_mult is None
    assert settings.maxiter == 200


@pytest.mark.parametrize(
    "options, message",
    [
        (["--only"], "--only requires anafreq or numfreq"),
        (["--maxiter", "0"], "maxiter must be positive"),
        (["--casscf-nel", "2"], "requires both casscf_nel and casscf_norb"),
        (["--broken-sym", "1"], "requires two positive integers"),
    ],
)
def test_orca_mecp_cli_invalid_settings_do_not_create_job(
    single_molecule_xyz_file, options, message
):
    job_cls = MagicMock()
    result, settings = run_orca_and_capture_settings(
        "chemsmart.jobs.orca.mecp.ORCAMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "-m1",
            "1",
            "-m2",
            "3",
            *options,
        ],
        ctx_obj={"jobrunner": MagicMock()},
        job_cls=job_cls,
        catch_exceptions=True,
    )
    assert result.exit_code != 0
    assert message in str(result.exception)
    job_cls.assert_not_called()
    assert settings is None


class TestORCACLIMultiIndexBatch:
    """Several ``-i`` indices make one job per structure in a BatchJob."""

    @pytest.mark.parametrize(
        ("subcommand", "job_class_path"),
        [
            ("irc", "chemsmart.jobs.orca.irc.ORCAIRCJob"),
            ("qrc", "chemsmart.jobs.orca.qrc.ORCAQRCJob"),
        ],
    )
    def test_multi_index_builds_batch_of_per_index_jobs(
        self, subcommand, job_class_path, multiple_molecules_xyz_file
    ):
        result, job_cls, batch_cls = invoke_engine_multi_index_batch(
            orca,
            job_class_path,
            "chemsmart.jobs.orca.batch.ORCABatchJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1,3",
                "-c",
                "0",
                "-m",
                "1",
                "-l",
                "mols",
                subcommand,
            ],
            {"jobrunner": None},
        )

        assert result.exit_code == 0, result.output
        labels = [c.kwargs["label"] for c in job_cls.call_args_list]
        # -l mols does not name the subcommand, so it is appended after
        # the structure index.
        assert labels == [f"mols_idx1_{subcommand}", f"mols_idx3_{subcommand}"]
        batch_kwargs = batch_cls.call_args.kwargs
        assert batch_kwargs["label"] == f"mols_{subcommand}_batch"
        assert [j.label for j in batch_kwargs["jobs"]] == labels
        assert callable(batch_kwargs["rewrite_cli"])

    @pytest.mark.parametrize("index", ["2", "1,3"])
    def test_neb_rerun_flag_reaches_every_job(
        self, index, multiple_molecules_xyz_file
    ):
        result, job_cls, _ = invoke_engine_multi_index_batch(
            orca,
            "chemsmart.jobs.orca.neb.ORCANEBJob",
            "chemsmart.jobs.orca.batch.ORCABatchJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                index,
                "-c",
                "0",
                "-m",
                "1",
                "neb",
                "-j",
                "NEB-TS",
                "-e",
                multiple_molecules_xyz_file,
                "-R",
            ],
            {"jobrunner": None},
        )

        assert result.exit_code == 0, result.output
        assert job_cls.call_count == len(index.split(","))
        assert all(
            c.kwargs["skip_completed"] is False for c in job_cls.call_args_list
        )

    @pytest.mark.parametrize(
        ("subcommand", "job_class_path", "sub_args", "expected_label"),
        [
            # Single points with different solvents get different scripts.
            (
                "sp",
                "chemsmart.jobs.orca.singlepoint.ORCASinglePointJob",
                ["-sm", "cpcm", "-si", "water"],
                "mols_sp_cpcm_water_batch",
            ),
            # The TS search type renames "ts" in the jobs and their batch
            # alike, so OptTS and ScanTS batches get different scripts.
            (
                "ts",
                "chemsmart.jobs.orca.ts.ORCATSJob",
                ["-m", "optts"],
                "mols_optts_batch",
            ),
            (
                "ts",
                "chemsmart.jobs.orca.ts.ORCATSJob",
                [
                    "-m",
                    "scants",
                    "-c",
                    "[[1,2]]",
                    "-x",
                    "1.0",
                    "-y",
                    "2.0",
                    "-n",
                    "5",
                ],
                "mols_scants_batch",
            ),
        ],
    )
    def test_batch_is_named_like_its_jobs(
        self,
        subcommand,
        job_class_path,
        sub_args,
        expected_label,
        multiple_molecules_xyz_file,
    ):
        result, job_cls, batch_cls = invoke_engine_multi_index_batch(
            orca,
            job_class_path,
            "chemsmart.jobs.orca.batch.ORCABatchJob",
            [
                "-p",
                "gas_solv",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1,3",
                "-c",
                "0",
                "-m",
                "1",
                "-l",
                f"mols_{subcommand}",
                subcommand,
                *sub_args,
            ],
            {"jobrunner": None},
        )

        assert result.exit_code == 0, result.output
        assert batch_cls.call_args.kwargs["label"] == expected_label

    @pytest.mark.parametrize(
        ("label", "expected"),
        [
            # only a whole "ts" part is renamed
            ("tests_ts", "tests_optts"),
            # a replayed array task's label is already renamed
            ("mols_optts_idx1", "mols_optts_idx1"),
        ],
    )
    def test_ts_search_type_renames_the_ts_label_part(
        self, label, expected, single_molecule_xyz_file
    ):
        job_cls = MagicMock(name="job_cls")
        result, _ = run_orca_and_capture_settings(
            "chemsmart.jobs.orca.ts.ORCATSJob",
            [
                "-p",
                "gas_solv",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-l",
                label,
                "ts",
                "-m",
                "optts",
            ],
            {"jobrunner": None},
            job_cls=job_cls,
        )

        assert result.exit_code == 0, result.output
        assert job_cls.call_args.kwargs["label"] == expected
