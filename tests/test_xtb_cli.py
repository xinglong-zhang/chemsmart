from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from click.testing import CliRunner

from chemsmart.cli.main import entry_point
from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from chemsmart.cli.xtb.xtb import xtb
from chemsmart.jobs.xtb.hess import XTBHessJob
from chemsmart.jobs.xtb.opt import XTBOptJob
from chemsmart.jobs.xtb.settings import XTBJobSettings
from chemsmart.jobs.xtb.singlepoint import XTBSinglePointJob
from tests.helpers import (
    assert_batch_rewriter_bound_to,
    invoke_engine_multi_index_batch,
    invoke_xtb_cli,
    replay_array_task_cli,
    run_xtb_and_capture_settings,
)


class TestXTBHelp:
    def test_run_help_lists_xtb(self):
        result = CliRunner().invoke(run, ["--help"])
        assert result.exit_code == 0, result.output
        assert "xtb" in result.output

    def test_sub_help_lists_xtb(self):
        result = CliRunner().invoke(sub, ["--help"])
        assert result.exit_code == 0, result.output
        assert "xtb" in result.output
        assert "-N, --num-nodes" in result.output

    def test_batch_node_and_core_options_require_positive_integers(self):
        options = {option.name: option for option in sub.params}
        assert options["num_nodes"].type.min == 1
        assert options["num_cores"].type.min == 1

    def test_xtb_help_lists_jobs(self, current_server_is_local):
        result = CliRunner().invoke(run, ["xtb", "--help"])
        assert result.exit_code == 0, result.output
        assert "opt" in result.output
        assert "sp" in result.output
        assert "hess" in result.output


class TestXTBCLISettings:
    def test_sp_settings_merge(self, single_molecule_xyz_file):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "-1",
                "-m",
                "2",
                "-g",
                "gfn1",
                "-sm",
                "alpb",
                "-si",
                "water",
                "--grad",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_args[0] == ()
        assert settings.jobtype == "sp"
        assert settings.charge == -1
        assert settings.multiplicity == 2
        assert settings.gfn_version == "gfn1"
        assert settings.solvent_model == "alpb"
        assert settings.solvent_id == "water"
        assert settings.grad is True
        assert settings.freq is False

    def test_opt_instantiates_xtb_opt_job(self, single_molecule_xyz_file):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.opt.XTBOptJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "-O",
                "loose",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.jobtype == "opt"
        assert settings.optimization_level == "loose"
        assert settings.freq is True

    def test_opt_constrain_and_force_constant(self, single_molecule_xyz_file):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.opt.XTBOptJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "opt",
                "-c",
                "[[1,2],[1,2,3],[1,2,3,4]]",
                "-f",
                "0.25",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.jobtype == "opt"
        assert settings.constraints == [[1, 2], [1, 2, 3], [1, 2, 3, 4]]
        assert settings.force_constant == 0.25

    def test_hess_instantiates_xtb_hess_job(self, single_molecule_xyz_file):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.hess.XTBHessJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "hess",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.jobtype == "hess"

    def test_sp_additional_flags_merge(self, single_molecule_xyz_file):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-r",
                "--copy --json",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.additional_flags == "--copy --json"

    def test_settings_from_xtb_main_output(self, xtb_p_benzyne_opt_outfolder):
        filepath = (
            f"{xtb_p_benzyne_opt_outfolder}/" f"p_benzyne_opt_alpb_toluene.out"
        )
        settings = XTBJobSettings.from_filepath(filepath)

        assert settings.gfn_version == "gfn2"
        assert settings.optimization_level == "loose"
        assert settings.charge == 0
        assert settings.multiplicity == 3
        assert settings.jobtype == "opt"
        assert settings.freq is False
        assert settings.grad is True
        assert settings.solvent_model == "alpb"
        assert settings.solvent_id == "toluene"

    def test_settings_from_xtb_sp_output(self, xtb_p_benzyne_sp_outfolder):
        filepath = (
            f"{xtb_p_benzyne_sp_outfolder}/" f"p_benzyne_sp_alpb_toluene.out"
        )
        settings = XTBJobSettings.from_filepath(filepath)

        assert settings.gfn_version == "gfn2"
        assert settings.optimization_level is None
        assert settings.charge == 0
        assert settings.multiplicity == 3
        assert settings.jobtype == "sp"
        assert settings.freq is False
        assert settings.grad is False
        assert settings.solvent_model == "alpb"
        assert settings.solvent_id == "toluene"

    def test_hess_accepts_xtb_main_output(self, xtb_co2_outfolder):
        xtb_main_output = str(Path(xtb_co2_outfolder) / "co2_ohess.out")
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.hess.XTBHessJob",
            ["-p", "test", "-f", xtb_main_output, "hess"],
        )

        assert result.exit_code == 0, result.output
        assert settings.jobtype == "hess"
        assert settings.freq is True
        assert settings.charge == 0
        assert settings.multiplicity == 1
        assert (
            mock_job_cls.call_args.kwargs["molecule"].empirical_formula
            == "CO2"
        )
        assert mock_job_cls.call_args.kwargs["label"] == "co2_ohess_hess"


class TestXTBCLIGroupValidation:
    """Validation and settings-merge branches on the ``xtb`` group
    callback itself (not delegated to any subcommand)."""

    def test_molecule_id_not_supported_raises(self, single_molecule_xyz_file):
        result = invoke_xtb_cli(
            [
                "-f",
                single_molecule_xyz_file,
                "--mid",
                "abc",
                "sp",
            ],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "not supported for xTB job submission" in result.output

    def test_index_and_structure_index_mutually_exclusive(
        self, single_molecule_xyz_file
    ):
        result = invoke_xtb_cli(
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

    def test_structure_index_used_as_index(self, multiple_molecules_xyz_file):
        """``--si`` is treated as an alias for ``-i`` when given alone."""
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                multiple_molecules_xyz_file,
                "--si",
                "1",
                "-c",
                "0",
                "-m",
                "1",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_chemsmart_db_requires_exactly_one_selector(
        self, database_chemsmart_file
    ):
        result = invoke_xtb_cli(
            ["-f", database_chemsmart_file, "sp"],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "select exactly one of" in result.output

    def test_chemsmart_db_rejects_multiple_selectors(
        self, database_chemsmart_file
    ):
        result = invoke_xtb_cli(
            [
                "-f",
                database_chemsmart_file,
                "--ri",
                "1",
                "--sid",
                "abc",
                "sp",
            ],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "select exactly one of" in result.output

    def test_chemsmart_db_index_requires_record_selector(
        self, database_chemsmart_file
    ):
        result = invoke_xtb_cli(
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

    def test_non_chemsmart_db_falls_back_to_defaults(self, database_ase_file):
        """A .db file that isn't a chemsmart database (e.g. a plain ASE
        db) falls back to default xTB settings entirely."""
        mock_molecule = MagicMock(name="ase_db_molecule")
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_filepath",
            return_value=[mock_molecule],
        ):
            result, settings, _ = run_xtb_and_capture_settings(
                "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
                [
                    "-p",
                    "test",
                    "-f",
                    database_ase_file,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "sp",
                ],
            )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_filename_and_pubchem_both_missing_raises(self):
        result = invoke_xtb_cli(
            ["-p", "test", "sp"],
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "has not been specified" in str(result.exception)

    def test_filename_and_pubchem_both_given_raises(
        self, single_molecule_xyz_file
    ):
        result = invoke_xtb_cli(
            [
                "-p",
                "test",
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
        result = invoke_xtb_cli(
            [
                "-p",
                "test",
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

    def test_append_label_suffixes_filename_derived_label(
        self, single_molecule_xyz_file
    ):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-a",
                "suffix",
                "-c",
                "0",
                "-m",
                "1",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        # The "sp" subcommand further appends "_gas_phase" when no
        # solvent model/id is given.
        assert label.endswith("_suffix_gas_phase")

    def test_pubchem_only_without_label_falls_back_to_output(self):
        pubchem_molecule = MagicMock(name="pubchem_molecule")
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=[pubchem_molecule],
        ):
            result, _, mock_job_cls = run_xtb_and_capture_settings(
                "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
                [
                    "-p",
                    "test",
                    "--pubchem",
                    "222",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "sp",
                ],
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert label == "output_sp_gas_phase"

    def test_pubchem_only_with_append_label_falls_back_to_output(self):
        pubchem_molecule = MagicMock(name="pubchem_molecule")
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=[pubchem_molecule],
        ):
            result, _, mock_job_cls = run_xtb_and_capture_settings(
                "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
                [
                    "-p",
                    "test",
                    "--pubchem",
                    "222",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "-a",
                    "suffix",
                    "sp",
                ],
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert label == "output_suffix_gas_phase"

    def test_default_label_suffixed_with_invoked_subcommand(
        self, single_molecule_xyz_file
    ):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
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
        label = mock_job_cls.call_args[1]["label"]
        # The "sp" subcommand further appends "_gas_phase" when no
        # solvent model/id is given.
        assert label.endswith("_sp_gas_phase")

    def test_chemsmart_db_loads_molecule_by_record_index(
        self, database_chemsmart_file
    ):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                database_chemsmart_file,
                "--ri",
                "1",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_chemsmart_db_loads_molecule_by_structure_id(
        self, database_chemsmart_file
    ):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                database_chemsmart_file,
                "--sid",
                "f751bb2c27e2",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_chemsmart_db_append_label_includes_structure_id_suffix(
        self, database_chemsmart_file
    ):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                database_chemsmart_file,
                "--sid",
                "f751bb2c27e2",
                "-a",
                "suffix",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert "SID-f751bb2c27e2" in label

    def test_chemsmart_db_append_label_includes_record_id_suffix(
        self, database_chemsmart_file
    ):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                database_chemsmart_file,
                "--rid",
                "6de213a0",
                "-a",
                "suffix",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert "RID-6de213a0" in label

    def test_chemsmart_db_default_label_includes_record_id_suffix(
        self, database_chemsmart_file
    ):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                database_chemsmart_file,
                "--rid",
                "6de213a0",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert "RID-6de213a0" in label

    def test_chemsmart_db_append_label_includes_record_index_suffix(
        self, database_chemsmart_file
    ):
        result, settings, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                database_chemsmart_file,
                "--ri",
                "1",
                "-a",
                "suffix",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        label = mock_job_cls.call_args[1]["label"]
        assert "RI-1" in label

    def test_remove_solvent_clears_solvent_fields(
        self, single_molecule_xyz_file
    ):
        result, settings, _ = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-sm",
                "gbsa",
                "-si",
                "water",
                "--remove-solvent",
                "sp",
            ],
        )
        assert result.exit_code == 0, result.output
        assert settings.solvent_model is None
        assert settings.solvent_id is None

    def test_multiple_molecules_with_indices_creates_one_job_each(
        self, multiple_molecules_xyz_file
    ):
        result, _, mock_job_cls = run_xtb_and_capture_settings(
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            [
                "-p",
                "test",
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
        )
        assert result.exit_code == 0, result.output
        assert mock_job_cls.call_count == 2
        labels = [c.kwargs["label"] for c in mock_job_cls.call_args_list]
        assert labels[0] != labels[1]


class TestXTBMultiStructureBatch:
    """Several selected structures become one ``XTBBatchJob``, like the
    Gaussian and ORCA fan-out, so ``sub`` submits a single array whose
    tasks each replay one ``--index``."""

    SELECTION = ["-c", "0", "-m", "1"]

    @pytest.mark.parametrize(
        "subcommand, job_class_path, suffix",
        [
            (
                "sp",
                "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
                "_gas_phase",
            ),
            ("opt", "chemsmart.jobs.xtb.opt.XTBOptJob", ""),
            ("hess", "chemsmart.jobs.xtb.hess.XTBHessJob", ""),
        ],
    )
    def test_multi_index_builds_batch_of_per_index_jobs(
        self, subcommand, job_class_path, suffix, multiple_molecules_xyz_file
    ):
        result, job_cls, batch_cls = invoke_engine_multi_index_batch(
            xtb,
            job_class_path,
            "chemsmart.jobs.xtb.batch.XTBBatchJob",
            ["-p", "test", "-f", multiple_molecules_xyz_file, "-i", "1,3"]
            + self.SELECTION
            + [subcommand],
            ctx_obj={"jobrunner": MagicMock()},
        )
        assert result.exit_code == 0, result.output
        stem = Path(multiple_molecules_xyz_file).stem
        batch_cls.assert_called_once()
        batch_kwargs = batch_cls.call_args.kwargs
        assert [job.label for job in batch_kwargs["jobs"]] == [
            f"{stem}_idx1_{subcommand}{suffix}",
            f"{stem}_idx3_{subcommand}{suffix}",
        ]
        # The batch is named like its jobs, so gas-phase and solvated
        # batches from one file get different array scripts.
        assert batch_kwargs["label"] == f"{stem}_{subcommand}{suffix}_batch"
        assert_batch_rewriter_bound_to(batch_kwargs["rewrite_cli"], subcommand)

    def test_single_index_builds_one_indexed_job(
        self, multiple_molecules_xyz_file
    ):
        result, job_cls, batch_cls = invoke_engine_multi_index_batch(
            xtb,
            "chemsmart.jobs.xtb.singlepoint.XTBSinglePointJob",
            "chemsmart.jobs.xtb.batch.XTBBatchJob",
            ["-p", "test", "-f", multiple_molecules_xyz_file, "-i", "2"]
            + self.SELECTION
            + ["sp"],
            ctx_obj={"jobrunner": MagicMock()},
        )
        assert result.exit_code == 0, result.output
        batch_cls.assert_not_called()
        stem = Path(multiple_molecules_xyz_file).stem
        assert job_cls.call_args.kwargs["label"] == f"{stem}_idx2_sp_gas_phase"

    @pytest.mark.parametrize(
        "solvent, suffix",
        [([], "_gas_phase"), (["-sm", "alpb", "-si", "water"], "_alpb_water")],
    )
    def test_sub_submits_one_array_whose_tasks_replay_one_structure(
        self, solvent, suffix, multiple_molecules_xyz_file, pbs_server
    ):
        """Each task's CLI, replayed under ``run``, rebuilds exactly its
        child: one structure, the same label."""
        with (
            patch(
                "chemsmart.cli.sub.Server.from_servername",
                return_value=pbs_server,
            ),
            patch(
                "chemsmart.settings.server.Server.submit_array_job"
            ) as submit_array,
            patch("chemsmart.settings.server.Server.submit") as submit,
        ):
            result = CliRunner().invoke(
                entry_point,
                ["sub", "-s", "PBS", "--test", "xtb", "-p", "test"]
                + ["-f", multiple_molecules_xyz_file, "-i", "1,3"]
                + self.SELECTION
                + solvent
                + ["sp"],
                obj={},
                catch_exceptions=False,
            )
        assert result.exit_code == 0, result.output
        submit.assert_not_called()
        submit_array.assert_called_once()
        children = submit_array.call_args.kwargs["jobs"]
        tasks = submit_array.call_args.kwargs["cli_args"]
        stem = Path(multiple_molecules_xyz_file).stem
        assert [child.label for child in children] == [
            f"{stem}_idx1_sp{suffix}",
            f"{stem}_idx3_sp{suffix}",
        ]
        for task_cli, child in zip(tasks, children):
            assert replay_array_task_cli(
                task_cli, pbs_server, XTBSinglePointJob
            ) == [child.label]

    @pytest.mark.parametrize(
        "label_options, label_stem",
        [([], "{stem}_idx{n}_sp"), (["-l", "mine"], "mine_idx{n}_sp")]
        # -a text follows the file name, in place of the job type
        + [(["-a", "tag"], "{stem}_tag_idx{n}")],
    )
    def test_array_tasks_replay_labels_from_label_options(
        self,
        label_options,
        label_stem,
        multiple_molecules_xyz_file,
        pbs_server,
    ):
        """Each task replays its child's finished label exactly, whether it
        came from the file name, ``-l`` or ``-a``."""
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
                ["sub", "-s", "PBS", "--test", "xtb", "-p", "test"]
                + ["-f", multiple_molecules_xyz_file, "-i", "1,3"]
                + self.SELECTION
                + label_options
                + ["sp"],
                obj={},
                catch_exceptions=False,
            )
        assert result.exit_code == 0, result.output
        children = submit_array.call_args.kwargs["jobs"]
        tasks = submit_array.call_args.kwargs["cli_args"]
        stem = Path(multiple_molecules_xyz_file).stem
        assert [child.label for child in children] == [
            label_stem.format(stem=stem, n=n) + "_gas_phase" for n in (1, 3)
        ]
        for task_cli, child in zip(tasks, children):
            assert replay_array_task_cli(
                task_cli, pbs_server, XTBSinglePointJob
            ) == [child.label]

    def test_run_executes_every_selected_structure(
        self, tmp_path, monkeypatch, multiple_molecules_xyz_file, pbs_server
    ):
        """``run`` executes the batch locally, one child per structure."""
        monkeypatch.chdir(tmp_path)
        stem = Path(multiple_molecules_xyz_file).stem
        # The local batch checks each child finished; run() is replaced.
        with patch.object(XTBOptJob, "is_complete", return_value=True):
            labels = replay_array_task_cli(
                ["xtb", "-p", "test", "-f", multiple_molecules_xyz_file]
                + ["-i", "1,3"]
                + self.SELECTION
                + ["opt"],
                pbs_server,
                XTBOptJob,
            )
        assert labels == [f"{stem}_idx1_opt", f"{stem}_idx3_opt"]


class TestXTBJobClasses:
    def test_xtb_job_types_are_distinct(self):
        assert XTBOptJob.TYPE == "xtbopt"
        assert XTBSinglePointJob.TYPE == "xtbsp"
        assert XTBHessJob.TYPE == "xtbhess"


class TestXTBSubmission:
    def test_sub_test_writes_xtb_scripts(
        self, tmp_path, server_yaml_file, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        xyz_file = (
            Path(__file__).resolve().parent
            / "data"
            / "XTBTests"
            / "inputs"
            / "water.xyz"
        )
        result = CliRunner().invoke(
            sub,
            [
                "-s",
                server_yaml_file,
                "--test",
                "xtb",
                "-p",
                "test",
                "-f",
                str(xyz_file),
                "-c",
                "0",
                "-m",
                "1",
                "sp",
            ],
            catch_exceptions=False,
        )
        assert result.exit_code == 0, result.output
        run_script = tmp_path / "chemsmart_run_xtb_water_sp_gas_phase.py"
        submit_script = tmp_path / "chemsmart_sub_xtb_water_sp_gas_phase.sh"
        assert run_script.exists()
        assert submit_script.exists()
        assert "'--test'" not in run_script.read_text(encoding="utf-8")
        assert "'xtb'" in run_script.read_text(encoding="utf-8")
        assert (
            "conda activate ~/anaconda3/envs/chemsmart"
            in submit_script.read_text(encoding="utf-8")
        )
