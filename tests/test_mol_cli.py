"""
Tests for the ``mol`` CLI subcommands (PyMOL visualization jobs).

Each test uses :class:`click.testing.CliRunner` to invoke the ``mol``
group and :mod:`unittest.mock` to intercept the job constructor so that
the merged settings can be inspected without running an actual PyMOL job.
"""

import inspect
import json
import os
import shutil
from pathlib import Path
from unittest.mock import MagicMock, patch

import click
import pytest

from tests.helpers import (
    invoke_mol_cli,
    run_mol_and_capture_kwargs,
    write_hybrid_palette_file,
)

NCI_JOB = "chemsmart.jobs.mol.nci.PyMOLNCIJob"


class TestMolCLIGroupValidation:
    """Direct CLI tests for the ``mol`` group callback's own parsing
    and validation logic (chemsmart:cli/mol/mol.py), using the ``nci``
    subcommand as a lightweight vehicle since group-level behavior is
    independent of which subcommand is ultimately invoked."""

    def test_index_and_structure_index_mutually_exclusive(
        self, single_molecule_xyz_file
    ):
        result, _ = run_mol_and_capture_kwargs(
            NCI_JOB,
            [
                "-f",
                single_molecule_xyz_file,
                "-i",
                "1",
                "--si",
                "1",
                "nci",
            ],
        )
        assert result.exit_code != 0
        assert "mutually exclusive" in result.output

    def test_structure_index_used_as_index(self, multiple_molecules_xyz_file):
        """``--si`` alone is treated as an alias for ``-i``."""
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB,
            ["-f", multiple_molecules_xyz_file, "--si", "1", "nci"],
        )
        assert result.exit_code == 0, result.output
        assert len(kwargs["molecule"]) == 1

    def test_chemsmart_db_requires_exactly_one_selector(
        self, database_chemsmart_file
    ):
        result, _ = run_mol_and_capture_kwargs(
            NCI_JOB, ["-f", database_chemsmart_file, "nci"]
        )
        assert result.exit_code != 0
        assert "select exactly one of" in result.output

    def test_chemsmart_db_rejects_multiple_selectors(
        self, database_chemsmart_file
    ):
        result, _ = run_mol_and_capture_kwargs(
            NCI_JOB,
            [
                "-f",
                database_chemsmart_file,
                "--ri",
                "1",
                "--sid",
                "f751bb2c27e2",
                "nci",
            ],
        )
        assert result.exit_code != 0
        assert "select exactly one of" in result.output

    def test_chemsmart_db_index_requires_record_selector(
        self, database_chemsmart_file
    ):
        result, _ = run_mol_and_capture_kwargs(
            NCI_JOB,
            [
                "-f",
                database_chemsmart_file,
                "--sid",
                "f751bb2c27e2",
                "-i",
                "1",
                "nci",
            ],
        )
        assert result.exit_code != 0
        assert "can only be used together with" in result.output

    def test_directory_and_filetype_uses_auto_label(self, tmp_path):
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB, ["-d", str(tmp_path), "-t", "xyz", "nci"]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == f"all_xyz_files_in_{tmp_path.name}"

    def test_directory_and_filetype_respects_explicit_label(self, tmp_path):
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB, ["-d", str(tmp_path), "-t", "xyz", "-l", "custom", "nci"]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "custom"

    def test_directory_and_program_uses_auto_label(self, tmp_path):
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB, ["-d", str(tmp_path), "-p", "gaussian", "nci"]
        )
        assert result.exit_code == 0, result.output
        assert (
            kwargs["label"]
            == f"all_output_files_from_gaussian_in_{tmp_path.name}"
        )

    def test_directory_and_program_respects_explicit_label(self, tmp_path):
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB,
            ["-d", str(tmp_path), "-p", "gaussian", "-l", "custom", "nci"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "custom"

    def test_filenames_and_pubchem_both_specified_raises(
        self, single_molecule_xyz_file
    ):
        with pytest.raises(ValueError, match="have been specified"):
            run_mol_and_capture_kwargs(
                NCI_JOB,
                ["-f", single_molecule_xyz_file, "-P", "water", "nci"],
            )

    def test_multiple_filenames_non_align_task_raises(
        self,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
    ):
        with pytest.raises(ValueError, match="can only process one file"):
            run_mol_and_capture_kwargs(
                NCI_JOB,
                [
                    "-f",
                    single_molecule_xyz_file,
                    "-f",
                    two_rotated_molecules_xyz_file,
                    "nci",
                ],
            )

    def test_label_and_append_label_both_given_raises(
        self, single_molecule_xyz_file
    ):
        with pytest.raises(ValueError, match="not both"):
            run_mol_and_capture_kwargs(
                NCI_JOB,
                [
                    "-f",
                    single_molecule_xyz_file,
                    "-l",
                    "x",
                    "-a",
                    "y",
                    "nci",
                ],
            )

    def test_pubchem_only_without_label_falls_back_to_output(self):
        """-P/--pubchem without -l/--label has no file name to build the
        label from, so it falls back to "output" (it used to crash)."""
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=[MagicMock()],
        ):
            result, kwargs = run_mol_and_capture_kwargs(
                NCI_JOB, ["-P", "water", "nci"]
            )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "output"

    def test_append_label_non_chemsmart_db_file(
        self, single_molecule_xyz_file
    ):
        """The is_chemsmart_db-specific suffix branches (SID/RID/RI/MID)
        are skipped entirely for an ordinary (non-database) file."""
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB,
            ["-f", single_molecule_xyz_file, "-a", "suffix", "nci"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "crest_best_suffix"

    def test_pubchem_with_label_succeeds(self):
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=[MagicMock()],
        ) as mock_from_pubchem:
            result, kwargs = run_mol_and_capture_kwargs(
                NCI_JOB, ["-P", "water", "-l", "water_mol", "nci"]
            )
        assert result.exit_code == 0, result.output
        mock_from_pubchem.assert_called_once_with(
            identifier="water", return_list=True
        )
        assert kwargs["label"] == "water_mol"

    @pytest.mark.parametrize(
        "selector_flag,selector_value",
        [
            ("--ri", "1"),
            ("--rid", "6de213a0"),
            ("--sid", "f751bb2c27e2"),
            ("--mid", "YGQDVTLERYVWNN-UHFFFAOYSA-N"),
        ],
    )
    def test_chemsmart_db_default_label_selector_branches(
        self,
        database_chemsmart_file,
        selector_flag,
        selector_value,
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB,
            [
                "-f",
                database_chemsmart_file,
                selector_flag,
                selector_value,
                "nci",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"].startswith("chemsmart_")

    @pytest.mark.parametrize(
        "selector_flag,selector_value",
        [
            ("--ri", "1"),
            ("--rid", "6de213a0"),
            ("--sid", "f751bb2c27e2"),
            ("--mid", "YGQDVTLERYVWNN-UHFFFAOYSA-N"),
        ],
    )
    def test_chemsmart_db_append_label_selector_branches(
        self,
        database_chemsmart_file,
        selector_flag,
        selector_value,
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            NCI_JOB,
            [
                "-f",
                database_chemsmart_file,
                selector_flag,
                selector_value,
                "-a",
                "suffix",
                "nci",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"].endswith("_suffix")


class TestMolCLINciCommand:
    """CLI tests for the ``nci`` subcommand."""

    def test_nci_job_creation(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.nci.PyMOLNCIJob",
            ["-f", single_molecule_xyz_file, "nci"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs is not None, "PyMOLNCIJob was never instantiated"

    def test_nci_coordinates_option(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.nci.PyMOLNCIJob",
            [
                "-f",
                single_molecule_xyz_file,
                "nci",
                "-c",
                "[[1,2],[3,4]]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["coordinates"] == [[1, 2], [3, 4]]

    def test_nci_invalid_coordinates_raises(self, single_molecule_xyz_file):
        with pytest.raises(ValueError, match="Invalid coordinates input"):
            run_mol_and_capture_kwargs(
                "chemsmart.jobs.mol.nci.PyMOLNCIJob",
                [
                    "-f",
                    single_molecule_xyz_file,
                    "nci",
                    "-c",
                    "not-a-literal(",
                ],
            )


class TestMolCLIMoCommand:
    """CLI tests for the ``mo`` (molecular orbital) subcommand."""

    def test_mo_job_creation(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.mo.PyMOLMOJob",
            ["-f", single_molecule_xyz_file, "mo"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs is not None, "PyMOLMOJob was never instantiated"

    def test_mo_homo_flag(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.mo.PyMOLMOJob",
            ["-f", single_molecule_xyz_file, "mo", "--homo"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["homo"] is True

    def test_mo_invalid_coordinates_raises(self, single_molecule_xyz_file):
        with pytest.raises(ValueError, match="Invalid coordinates input"):
            run_mol_and_capture_kwargs(
                "chemsmart.jobs.mol.mo.PyMOLMOJob",
                [
                    "-f",
                    single_molecule_xyz_file,
                    "mo",
                    "-c",
                    "not-a-literal(",
                ],
            )


class TestMolCLIMovieCommand:
    """CLI tests for the ``movie`` subcommand."""

    def test_movie_job_creation(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.movie.PyMOLMovieJob",
            ["-f", single_molecule_xyz_file, "movie"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs is not None, "PyMOLMovieJob was never instantiated"

    def test_movie_overwrite_flag(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.movie.PyMOLMovieJob",
            ["-f", single_molecule_xyz_file, "movie", "-o"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["overwrite"] is True

    def test_movie_invalid_coordinates_raises(self, single_molecule_xyz_file):
        with pytest.raises(ValueError, match="Invalid coordinates input"):
            run_mol_and_capture_kwargs(
                "chemsmart.jobs.mol.movie.PyMOLMovieJob",
                [
                    "-f",
                    single_molecule_xyz_file,
                    "movie",
                    "-c",
                    "not-a-literal(",
                ],
            )


class TestMolCLIIrcCommand:
    """CLI tests for the ``irc`` subcommand."""

    def test_irc_full_run_uses_all_file(self):
        with patch("chemsmart.jobs.mol.irc.PyMOLIRCMovieJob") as mock_job_cls:
            mock_job_cls.from_files.return_value = MagicMock()
            result = invoke_mol_cli(["irc", "-a", "full_irc.log"])
        assert result.exit_code == 0, result.output
        mock_job_cls.from_files.assert_called_once()
        assert (
            mock_job_cls.from_files.call_args.kwargs["all_file"]
            == "full_irc.log"
        )

    def test_irc_reactant_and_product_files(self):
        with patch("chemsmart.jobs.mol.irc.PyMOLIRCMovieJob") as mock_job_cls:
            mock_job_cls.from_files.return_value = MagicMock()
            result = invoke_mol_cli(
                [
                    "irc",
                    "-r",
                    "reactant.log",
                    "-p",
                    "product.log",
                ]
            )
        assert result.exit_code == 0, result.output
        assert (
            mock_job_cls.from_files.call_args.kwargs["reactant_file"]
            == "reactant.log"
        )
        assert (
            mock_job_cls.from_files.call_args.kwargs["product_file"]
            == "product.log"
        )

    def test_irc_invalid_coordinates_raises(self):
        with patch("chemsmart.jobs.mol.irc.PyMOLIRCMovieJob") as mock_job_cls:
            mock_job_cls.from_files.return_value = MagicMock()
            with pytest.raises(ValueError, match="Invalid coordinates input"):
                invoke_mol_cli(
                    ["irc", "-a", "full_irc.log", "-c", "not-a-literal("]
                )


@pytest.mark.parametrize(
    "args,mode,display",
    [
        (["charge"], "mulliken-charge", "spheres"),
        (["charge", "-L"], "mulliken-charge", "labels"),
        (["charge", "-P"], "mulliken-charge", "table"),
        (["spin", "-L"], "mulliken-spin", "labels"),
        (["spin", "-P"], "mulliken-spin", "table"),
        (["charge", "--labels"], "mulliken-charge", "labels"),
        (["charge", "--population"], "mulliken-charge", "table"),
        (["spin", "--labels"], "mulliken-spin", "labels"),
        (["spin", "--population"], "mulliken-spin", "table"),
    ],
)
def test_atomic_mol_commands(single_molecule_xyz_file, args, mode, display):
    cli = ["-f", single_molecule_xyz_file, *args, "-R"]
    result, kwargs = run_mol_and_capture_kwargs(
        "chemsmart.jobs.mol.visualize.PyMOLPopulationVisualizationJob", cli
    )
    assert result.exit_code == 0, result.output
    assert kwargs["population"] == mode
    assert kwargs["display"] == display
    assert not kwargs["png"] and not kwargs["csv"]
    assert not kwargs["skip_completed"]
    result = invoke_mol_cli(cli)
    assert result.exit_code == 2
    assert f"Missing {mode}" in result.output


@pytest.mark.parametrize(
    "command",
    [
        ["charge", "--labels"],
        ["spin", "--population"],
        ["visualize", "--population", "mulliken-charge"],
    ],
)
@pytest.mark.parametrize(
    "flags", [[], ["--png"], ["--csv"], ["--png", "--csv"]]
)
def test_population_exports(single_molecule_xyz_file, command, flags):
    result, kwargs = run_mol_and_capture_kwargs(
        "chemsmart.jobs.mol.visualize.PyMOLPopulationVisualizationJob",
        ["-f", single_molecule_xyz_file, *command, *flags],
    )
    assert result.exit_code == 0, result.output
    assert kwargs["png"] == ("--png" in flags)
    assert kwargs["csv"] == ("--csv" in flags)


@pytest.mark.parametrize("command", ["spin", "visualize"])
def test_atomic_exports_require_atomic_mode(single_molecule_xyz_file, command):
    result = invoke_mol_cli(["-f", single_molecule_xyz_file, command, "--csv"])
    assert result.exit_code == 2
    assert "--population" in result.output


@pytest.mark.parametrize(
    "command,flag",
    [
        ("spin", "--isosurface"),
        ("spin", "--labels"),
        ("charge", "--labels"),
    ],
)
def test_atomic_conflicting_flags(single_molecule_xyz_file, command, flag):
    result = invoke_mol_cli(
        ["-f", single_molecule_xyz_file, command, flag, "--population"]
    )
    assert result.exit_code == 2
    assert "Choose" in result.output


@pytest.mark.parametrize(
    "args",
    [
        ["spin", "-P", "--vdw"],
        ["visualize", "--population", "mulliken-spin", "--hide-hydrogens"],
    ],
)
def test_atomic_map_rejects_incompatible_styles(
    single_molecule_xyz_file, args
):
    result = invoke_mol_cli(["-f", single_molecule_xyz_file, *args])
    assert result.exit_code == 2
    assert "Remove" in result.output


class TestMolCLISpinCommand:
    """CLI tests for the ``spin`` subcommand."""

    @pytest.mark.parametrize("flags", [[], ["--isosurface"]])
    def test_spin_job_creation(self, single_molecule_xyz_file, flags):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.spin.PyMOLSpinJob",
            ["-f", single_molecule_xyz_file, "spin", *flags],
        )
        assert result.exit_code == 0, result.output
        assert kwargs is not None, "PyMOLSpinJob was never instantiated"

    def test_spin_basename_uses_provided_label(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.spin.PyMOLSpinJob",
            [
                "-f",
                single_molecule_xyz_file,
                "-l",
                "custom_label",
                "spin",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["spin_basename"] == "custom_label"
        assert kwargs["label"] == "custom_label"

    def test_spin_invalid_coordinates_raises(self, single_molecule_xyz_file):
        with pytest.raises(ValueError, match="Invalid coordinates input"):
            run_mol_and_capture_kwargs(
                "chemsmart.jobs.mol.spin.PyMOLSpinJob",
                [
                    "-f",
                    single_molecule_xyz_file,
                    "spin",
                    "-c",
                    "not-a-literal(",
                ],
            )


class TestMolCLIAlignCommand:
    """CLI tests for the ``align`` subcommand."""

    def test_align_requires_input_files(self):
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["align"],
        )
        assert result.exit_code != 0

    def test_align_multi_structure_single_file(
        self, multiple_molecules_xyz_file
    ):
        """A single multi-structure file with default index (``:``) aligns all structures."""
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["-f", multiple_molecules_xyz_file, "align"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs is not None, "PyMOLAlignJob was never instantiated"
        assert len(kwargs["molecule"]) >= 2

    def test_align_directory_without_filetype_raises(
        self, structure_test_directory
    ):
        """Directory given via the -p/--program group path (so
        ctx.obj["directory"] is set but ctx.obj["filetype"] is not)
        reaches align's own "directory without filetype" guard."""
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            [
                "-d",
                os.path.join(structure_test_directory, "xyz"),
                "-p",
                "gaussian",
                "align",
            ],
        )
        assert result.exit_code != 0
        assert "no filetype provided" in result.output

    def test_align_directory_with_filetype(
        self,
        tmp_path,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
    ):
        """Directory + filetype: align loads and aligns one structure
        from each matched file in the directory."""
        shutil.copy(single_molecule_xyz_file, tmp_path / "a.xyz")
        shutil.copy(two_rotated_molecules_xyz_file, tmp_path / "b.xyz")
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["-d", str(tmp_path), "-t", "xyz", "align"],
        )
        assert result.exit_code == 0, result.output
        assert len(kwargs["molecule"]) == 2

    def test_align_multiple_files_two_structures_label(
        self,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            [
                "-f",
                single_molecule_xyz_file,
                "-f",
                two_rotated_molecules_xyz_file,
                "align",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(kwargs["molecule"]) == 2
        assert kwargs["label"].endswith("_and_1_structure_align")

    def test_align_multiple_files_more_than_two_structures_label(
        self,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
        visualized_1_mer_xyz_file,
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            [
                "-f",
                single_molecule_xyz_file,
                "-f",
                two_rotated_molecules_xyz_file,
                "-f",
                visualized_1_mer_xyz_file,
                "align",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(kwargs["molecule"]) == 3
        assert kwargs["label"].endswith("_and_2_structures_align")

    def test_align_explicit_label_used_directly(
        self,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            [
                "-f",
                single_molecule_xyz_file,
                "-f",
                two_rotated_molecules_xyz_file,
                "-l",
                "mycustom",
                "align",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "mycustom"

    def test_align_not_enough_molecules_raises(self, single_molecule_xyz_file):
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["-f", single_molecule_xyz_file, "-i", "1", "align"],
        )
        assert result.exit_code != 0
        assert "at least 2 molecules" in result.output
        assert "may not select enough structures" in result.output

    def test_align_directory_no_files_found_for_filetype(
        self, tmp_path, single_molecule_xyz_file
    ):
        shutil.copy(single_molecule_xyz_file, tmp_path / "a.xyz")
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["-d", str(tmp_path), "-t", "nonexistentext", "align"],
        )
        assert result.exit_code != 0
        assert "No files found with extension" in result.output

    def test_align_directory_out_of_range_index_raises_bad_parameter(
        self,
        tmp_path,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
    ):
        """Covers the per-file ValueError -> click.BadParameter wrapping
        shared by both the directory and multi-filenames branches."""
        shutil.copy(single_molecule_xyz_file, tmp_path / "a.xyz")
        shutil.copy(two_rotated_molecules_xyz_file, tmp_path / "b.xyz")
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["-d", str(tmp_path), "-t", "xyz", "-i", "5", "align"],
        )
        assert result.exit_code != 0
        assert "Error processing file" in result.output
        assert "out of range" in result.output

    def test_align_single_file_out_of_range_index_raises_bad_parameter(
        self, single_molecule_xyz_file
    ):
        """Covers the single-file branch's own ValueError ->
        click.BadParameter wrapping (distinct from the per-file helper
        used by the directory/multi-filenames branches)."""
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            ["-f", single_molecule_xyz_file, "-i", "100", "align"],
        )
        assert result.exit_code != 0
        assert "out of range" in result.output
        assert "Error processing file" not in result.output

    def test_align_multiple_files_out_of_range_index_raises_bad_parameter(
        self,
        single_molecule_xyz_file,
        two_rotated_molecules_xyz_file,
    ):
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.align.PyMOLAlignJob",
            [
                "-f",
                single_molecule_xyz_file,
                "-f",
                two_rotated_molecules_xyz_file,
                "-i",
                "5",
                "align",
            ],
        )
        assert result.exit_code != 0
        assert "Error processing file" in result.output
        assert "out of range" in result.output


def _invoke_align_callback_directly(**ctx_obj_overrides):
    """Directly call align's own undecorated callback, bypassing both
    Click's option-parsing and mol.py's own group-level ctx.obj
    population.

    Several of align.py's own internal guards (a second
    directory-without-filetype check, a second no-input-files check,
    an isinstance(filenames, str) normalization, and the "may not
    select enough structures" hint's False arm) are unreachable
    through the real CLI: mol.py's group callback already validates
    directory/filetype pairing before align.py runs, and always
    populates ctx.obj["filenames"] as a real list whenever directory
    mode is used, so align.py's own re-checks of the same invariants
    never see the states they guard against. See
    BUGS_FOUND.md for the corresponding entry.
    """
    import sys

    import click

    import chemsmart.cli.mol.align  # noqa: F401 - ensures submodule cached

    align_mod = sys.modules["chemsmart.cli.mol.align"]
    real_fn = inspect.unwrap(align_mod.align.callback)

    ctx_obj = {
        "index": None,
        "label": None,
        "filenames": None,
        "directory": None,
        "filetype": None,
    }
    ctx_obj.update(ctx_obj_overrides)

    ctx = click.Context(align_mod.align)
    ctx.obj = ctx_obj
    with ctx:
        return real_fn(
            ctx,
            file=None,
            style=None,
            trace=None,
            quiet=False,
            command_line_only=False,
            skip_completed=False,
        )


class TestMolCLIAlignDirectInvocation:
    """Covers align.py branches unreachable through the real ``mol``
    group CLI (see BUGS_FOUND.md)."""

    def test_directory_without_filetype_second_guard(self, tmp_path):
        with pytest.raises(
            click.exceptions.BadParameter, match="no filetype provided"
        ):
            _invoke_align_callback_directly(directory=str(tmp_path))

    def test_filenames_as_plain_string_is_normalized(
        self, single_molecule_xyz_file, two_rotated_molecules_xyz_file
    ):
        """Covers `if isinstance(filenames, str): filenames = [filenames]`,
        unreachable via real CLI since mol.py always supplies a list/tuple."""
        with pytest.raises(
            click.exceptions.BadParameter, match="out of range"
        ):
            _invoke_align_callback_directly(
                filenames=single_molecule_xyz_file,
                index="100",
            )

    def test_not_enough_molecules_without_filenames_hint(self, tmp_path):
        """Covers the "may not select enough structures" hint's False
        arm: with filenames falsy (e.g. molecules supplied via some
        other means), the hint must not be appended."""
        single_atom_file = tmp_path / "single.xyz"
        single_atom_file.write_text(
            "1\ncomment\nH 0.0 0.0 0.0\n", encoding="utf-8"
        )
        with pytest.raises(click.exceptions.BadParameter) as exc_info:
            _invoke_align_callback_directly(
                directory=str(tmp_path), filetype="xyz"
            )
        message = str(exc_info.value)
        assert "at least 2 molecules" in message
        assert "may not select enough structures" not in message


class TestMolCLIVisualizeCommand:
    """CLI tests for the ``visualize`` subcommand."""

    @pytest.mark.parametrize("mode", ["mulliken-charge", "mulliken-spin"])
    def test_population_routing(self, single_molecule_xyz_file, mode):
        args = [
            "-f",
            single_molecule_xyz_file,
            "visualize",
            "--population",
            mode,
        ]
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLPopulationVisualizationJob",
            args,
        )
        assert result.exit_code == 0, result.output
        assert kwargs["population"] == mode
        result = invoke_mol_cli(args)
        assert result.exit_code == 2
        assert f"Missing {mode}" in result.output

    def test_plain_visualize_preserves_job_error(
        self, single_molecule_xyz_file
    ):
        with patch(
            "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
            side_effect=ValueError("invalid geometry"),
        ):
            with pytest.raises(ValueError, match="invalid geometry"):
                invoke_mol_cli(["-f", single_molecule_xyz_file, "visualize"])

    def test_visualize_basic_job_creation(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
            ["-f", single_molecule_xyz_file, "visualize"],
        )
        assert result.exit_code == 0, result.output
        assert (
            kwargs is not None
        ), "PyMOLVisualizationJob was never instantiated"

    @pytest.mark.parametrize("mode", [[], ["surface"]])
    def test_visualize_hybrid_job_creation(
        self, single_molecule_xyz_file, mode
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                *mode,
                "-G",
                "1,2-5",
            ],
        )
        assert result.exit_code == 0, result.output
        assert (
            kwargs is not None
        ), "PyMOLHybridVisualizationJob was never instantiated"
        assert kwargs["groups"] == ("1,2-5",)
        assert kwargs["hybrid_mode"] == "surface"
        assert "surface_atoms" not in kwargs

    def test_transparent_hybrid(self, single_molecule_xyz_file):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "--hybrid",
                "Transparent",
                "-G",
                "1",
                "-G",
                "2-3",
                "-AT",
                "0",
                "-BT",
                "1",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hybrid_mode"] == "transparent"
        assert kwargs["groups"] == ("1", "2-3")
        assert kwargs["atom_transparency"] == 0
        assert kwargs["bond_transparency"] == 1

    @pytest.mark.parametrize(
        "args, message",
        [
            (
                ["-H", "surface", "-AT", "0"],
                "requires -H/--hybrid transparent",
            ),
            (
                ["-H", "surface", "-BT", "0.5"],
                "requires -H/--hybrid transparent",
            ),
            (
                ["-H", "transparent", "-SC", "red"],
                "requires -H/--hybrid surface",
            ),
            (
                ["-H", "transparent", "-ST", "0"],
                "requires -H/--hybrid surface",
            ),
            (
                ["-H", "transparent", "-SA", "1-2"],
                "requires -H/--hybrid surface",
            ),
            (["-SA", "1-2"], "requires -H/--hybrid surface"),
            (["-C", "cbay"], "-C/--colors requires -H/--hybrid"),
            (
                ["-NC", "[1,1,0]"],
                "-NC/--new-color-carbon requires -H/--hybrid",
            ),
            (
                ["-H", "transparent", "-G", "1", "-C", "cbay", "-P", "slate"],
                "cannot be used together",
            ),
            (["-H", "transparent"], "requires -G"),
            (["-H", "transparent", "-G", "1", "-v"], "cannot use -v"),
            (["-H", "transparent", "-G", "1", "-AT", "1.1"], "Invalid value"),
            (["-H", "unknown"], "Invalid value"),
            (["-G", "1"], "require -H"),
            (["--stick-radius", "0.16"], "--stick-radius requires"),
            (["--sphere-scale", "0.20"], "--sphere-scale requires"),
            (["-H", "surface", "--sphere-scale", "0"], "greater than 0.05"),
            (["-H", "surface", "--stick-radius", "0.05"], "greater than 0.05"),
            (["-P", "slate"], "require -H/--hybrid"),
            (
                ["-H", "surface", "-G", "1-2", "-P", "missing"],
                "Unknown palette name",
            ),
            (
                ["--palette-file", "palettes.json"],
                "require -H/--hybrid",
            ),
            (
                ["-P", "slate", "--palette-file", "palettes.json"],
                "require -H/--hybrid",
            ),
            (
                ["-H", "surface", "-C", "cbay", "-P", "slate"],
                "cannot be used together",
            ),
            (
                [
                    "-H",
                    "surface",
                    "-C",
                    "cbay",
                    "--palette-file",
                    "palettes.json",
                ],
                "cannot be used together",
            ),
        ],
    )
    def test_invalid_hybrid_options(
        self, single_molecule_xyz_file, args, message
    ):
        result = invoke_mol_cli(
            ["-f", single_molecule_xyz_file, "visualize", *args]
        )
        assert result.exit_code == 2
        assert message in result.output

    def test_visualize_derived_style_job_creation(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLScientificStyleVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-s",
                "editorial-minimal",
            ],
        )
        assert result.exit_code == 0, result.output
        assert (
            kwargs is not None
        ), "PyMOLScientificStyleVisualizationJob was never instantiated"
        assert kwargs["style"] == "editorial_minimal"

    def test_visualize_hybrid_with_derived_style_raises(
        self, single_molecule_xyz_file
    ):
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "-s",
                "editorial-minimal",
            ],
        )
        assert result.exit_code != 0

    def test_visualize_invalid_coordinates_raises(
        self, single_molecule_xyz_file
    ):
        with pytest.raises(ValueError, match="Invalid coordinates input"):
            run_mol_and_capture_kwargs(
                "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
                [
                    "-f",
                    single_molecule_xyz_file,
                    "visualize",
                    "-c",
                    "not-a-literal(",
                ],
            )

    def test_visualize_hybrid_only_option_without_hybrid_raises(
        self, single_molecule_xyz_file
    ):
        result, _ = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "--surface-color",
                "blue",
            ],
        )
        assert result.exit_code != 0
        assert "-H/--hybrid" in result.output

    @pytest.mark.parametrize("mode", [[], ["surface"]])
    def test_visualize_hybrid_only_option_with_hybrid_is_forwarded(
        self, single_molecule_xyz_file, mode
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                *mode,
                "-G",
                "1-2",
                "-C",
                "cbay",
                "--surface-color",
                "blue",
                "-ST",
                "0.3",
                "-NC",
                "[0.6,0.7,0.8]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["surface_color"] == "blue"
        assert kwargs["surface_transparency"] == "0.3"
        assert kwargs["new_color_carbon"] == "[0.6,0.7,0.8]"
        assert kwargs["colors"] == ("cbay",)
        assert "atom_transparency" not in kwargs
        assert "bond_transparency" not in kwargs

    def test_visualize_transparent_new_color_is_forwarded(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "transparent",
                "-G",
                "1-2",
                "-NC",
                "[0.6,0.7,0.8]",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hybrid_mode"] == "transparent"
        assert kwargs["new_color_carbon"] == "[0.6,0.7,0.8]"

    def test_visualize_transparent_colors_are_forwarded(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "transparent",
                "-G",
                "1-2",
                "-C",
                "cbay",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hybrid_mode"] == "transparent"
        assert kwargs["colors"] == ("cbay",)

    def test_visualize_non_derived_style_job_creation(
        self, single_molecule_xyz_file
    ):
        """A -s value that isn't one of the derived
        zhang_group_scientific_styles.py styles (e.g. "cylview") is
        passed straight through as the plain style kwarg."""
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-s",
                "cylview",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["style"] == "cylview"

    def test_visualize_hide_hydrogens_default_and_flag(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
            ["-f", single_molecule_xyz_file, "visualize"],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hide_hydrogens"] is False

        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "--hide-hydrogens",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hide_hydrogens"] is True

        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "--hide-hydrogens",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hide_hydrogens"] is True

    def test_visualize_hybrid_region_sizes_are_forwarded(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-G",
                "1-2",
                "--stick-radius",
                "0.135",
                "--sphere-scale",
                "0.20",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["stick_radius"] == 0.135
        assert kwargs["sphere_scale"] == 0.20

    def test_visualize_hybrid_palette_options_are_forwarded(
        self, tmp_path, single_molecule_xyz_file
    ):
        from chemsmart.jobs.mol.visualize import PyMOLHybridVisualizationJob

        palette_file = write_hybrid_palette_file(tmp_path / "palettes.json")
        job_class_path = (
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob"
        )
        with patch(job_class_path) as mock_job_cls:
            mock_job_cls.load_hybrid_palette_schemes = (
                PyMOLHybridVisualizationJob.load_hybrid_palette_schemes
            )
            mock_job_cls.resolve_group_palettes = (
                PyMOLHybridVisualizationJob.resolve_group_palettes
            )
            mock_job_cls.return_value = MagicMock()
            result = invoke_mol_cli(
                [
                    "-f",
                    single_molecule_xyz_file,
                    "visualize",
                    "-H",
                    "surface",
                    "-G",
                    "1-12",
                    "-G",
                    "13-24",
                    "--palette-file",
                    palette_file,
                    "-P",
                    "slate",
                    "-P",
                    "teal",
                ]
            )
            kwargs = mock_job_cls.call_args.kwargs
        assert result.exit_code == 0, result.output
        palettes = kwargs["group_palettes"]
        schemes = json.loads(Path(palette_file).read_text(encoding="utf-8"))[
            "schemes"
        ]
        assert palettes[0]["C"] == schemes["slate"]["C"]
        assert palettes[1]["C"] == schemes["teal"]["C"]
        assert "colors" not in kwargs

    def test_visualize_palette_file_activates_palette_mode(
        self, tmp_path, single_molecule_xyz_file
    ):
        from chemsmart.jobs.mol.visualize import PyMOLHybridVisualizationJob

        palette_file = write_hybrid_palette_file(
            tmp_path / "palettes.json",
            schemes={
                "slate": {"C": [0.42, 0.46, 0.52]},
                "teal": {"C": [0.02, 0.50, 0.58]},
            },
        )
        job_class_path = (
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob"
        )
        with patch(job_class_path) as mock_job_cls:
            mock_job_cls.load_hybrid_palette_schemes = (
                PyMOLHybridVisualizationJob.load_hybrid_palette_schemes
            )
            mock_job_cls.load_palette_schemes = (
                PyMOLHybridVisualizationJob.load_palette_schemes
            )
            mock_job_cls.resolve_group_palettes = (
                PyMOLHybridVisualizationJob.resolve_group_palettes
            )
            mock_job_cls.return_value = MagicMock()
            result = invoke_mol_cli(
                [
                    "-f",
                    single_molecule_xyz_file,
                    "visualize",
                    "-H",
                    "surface",
                    "-G",
                    "1-12",
                    "-G",
                    "13-24",
                    "--palette-file",
                    palette_file,
                ]
            )
            kwargs = mock_job_cls.call_args.kwargs
        assert result.exit_code == 0, result.output
        palettes = kwargs["group_palettes"]
        assert palettes[0]["C"] == [0.42, 0.46, 0.52]
        assert palettes[1]["C"] == [0.02, 0.50, 0.58]
        assert "colors" not in kwargs

    def test_visualize_palette_file_uses_first_schemes_when_extra(
        self, tmp_path, single_molecule_xyz_file
    ):
        from chemsmart.jobs.mol.visualize import PyMOLHybridVisualizationJob

        palette_file = write_hybrid_palette_file(
            tmp_path / "palettes.json",
            schemes={
                "slate": {"C": [0.42, 0.46, 0.52]},
                "teal": {"C": [0.02, 0.50, 0.58]},
                "violet": {"C": [0.42, 0.24, 0.60]},
            },
        )
        job_class_path = (
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob"
        )
        with patch(job_class_path) as mock_job_cls:
            mock_job_cls.load_hybrid_palette_schemes = (
                PyMOLHybridVisualizationJob.load_hybrid_palette_schemes
            )
            mock_job_cls.load_palette_schemes = (
                PyMOLHybridVisualizationJob.load_palette_schemes
            )
            mock_job_cls.resolve_group_palettes = (
                PyMOLHybridVisualizationJob.resolve_group_palettes
            )
            mock_job_cls.return_value = MagicMock()
            result = invoke_mol_cli(
                [
                    "-f",
                    single_molecule_xyz_file,
                    "visualize",
                    "-H",
                    "surface",
                    "-G",
                    "1-12",
                    "-G",
                    "13-24",
                    "--palette-file",
                    palette_file,
                ]
            )
            kwargs = mock_job_cls.call_args.kwargs
        assert result.exit_code == 0, result.output
        palettes = kwargs["group_palettes"]
        assert palettes[0]["C"] == [0.42, 0.46, 0.52]
        assert palettes[1]["C"] == [0.02, 0.50, 0.58]
        assert len(palettes) == 2

    def test_visualize_builtin_palettes_are_forwarded(
        self, single_molecule_xyz_file
    ):
        from chemsmart.jobs.mol.visualize import PyMOLHybridVisualizationJob

        job_class_path = (
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob"
        )
        with patch(job_class_path) as mock_job_cls:
            mock_job_cls.load_hybrid_palette_schemes = (
                PyMOLHybridVisualizationJob.load_hybrid_palette_schemes
            )
            mock_job_cls.resolve_group_palettes = (
                PyMOLHybridVisualizationJob.resolve_group_palettes
            )
            mock_job_cls.return_value = MagicMock()
            result = invoke_mol_cli(
                [
                    "-f",
                    single_molecule_xyz_file,
                    "visualize",
                    "-H",
                    "surface",
                    "-G",
                    "1-12",
                    "-G",
                    "13-24",
                    "-P",
                    "slate",
                    "-P",
                    "teal",
                ]
            )
            kwargs = mock_job_cls.call_args.kwargs
        assert result.exit_code == 0, result.output
        palettes = kwargs["group_palettes"]
        assert palettes[0]["C"] == [0.42, 0.46, 0.52]
        assert palettes[1]["C"] == [0.02, 0.50, 0.58]
        assert "colors" not in kwargs

    def test_visualize_palette_file_overrides_and_adds_schemes(
        self, tmp_path, single_molecule_xyz_file
    ):
        from chemsmart.jobs.mol.visualize import PyMOLHybridVisualizationJob

        palette_file = write_hybrid_palette_file(
            tmp_path / "palettes.json",
            schemes={
                "teal": {"C": [0.11, 0.22, 0.33]},
                "metal-halide": {"Fe": [0.80, 0.36, 0.14]},
            },
        )
        job_class_path = (
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob"
        )
        with patch(job_class_path) as mock_job_cls:
            mock_job_cls.load_hybrid_palette_schemes = (
                PyMOLHybridVisualizationJob.load_hybrid_palette_schemes
            )
            mock_job_cls.resolve_group_palettes = (
                PyMOLHybridVisualizationJob.resolve_group_palettes
            )
            mock_job_cls.return_value = MagicMock()
            result = invoke_mol_cli(
                [
                    "-f",
                    single_molecule_xyz_file,
                    "visualize",
                    "-H",
                    "surface",
                    "-G",
                    "1-12",
                    "-G",
                    "13-24",
                    "-G",
                    "25-36",
                    "--palette-file",
                    palette_file,
                    "-P",
                    "slate",
                    "-P",
                    "teal",
                    "-P",
                    "metal-halide",
                ]
            )
            kwargs = mock_job_cls.call_args.kwargs
        assert result.exit_code == 0, result.output
        palettes = kwargs["group_palettes"]
        assert palettes[0]["C"] == [0.42, 0.46, 0.52]
        assert palettes[1]["C"] == [0.11, 0.22, 0.33]
        assert palettes[2]["Fe"] == [0.80, 0.36, 0.14]

    def test_visualize_surface_colors_remain_compatible(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-G",
                "1-2",
                "-C",
                "cbay",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["colors"] == ("cbay",)
        assert kwargs["hybrid_mode"] == "surface"

    def test_visualize_surface_atoms_are_forwarded(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-G",
                "1-2",
                "-SA",
                "27-55,61,64-68",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["hybrid_mode"] == "surface"
        assert kwargs["surface_atoms"] == "27-55,61,64-68"

    def test_visualize_groups_accept_whitespace_selection(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-G",
                "1 2",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["groups"] == ("1 2",)

    @pytest.mark.parametrize(
        "selection, message",
        [
            ("0", "out of bounds"),
            ("abc", "Invalid atom index token"),
            ("10-1", "range start 10 exceeds its end 1"),
            ("1-100", "out of bounds"),
        ],
    )
    def test_visualize_groups_reject_invalid_selection(
        self, single_molecule_xyz_file, selection, message
    ):
        result = invoke_mol_cli(
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-G",
                selection,
            ]
        )
        assert result.exit_code == 2
        assert "Invalid -G/--groups selection" in result.output
        assert message in result.output

    def test_visualize_groups_check_every_directory_molecule(
        self, tmp_path, single_molecule_xyz_file, visualized_1_mer_xyz_file
    ):
        shutil.copy(single_molecule_xyz_file, tmp_path / "large.xyz")
        shutil.copy(visualized_1_mer_xyz_file, tmp_path / "small.xyz")
        result = invoke_mol_cli(
            [
                "-d",
                str(tmp_path),
                "-t",
                "xyz",
                "visualize",
                "-H",
                "surface",
                "-G",
                "50",
            ]
        )
        assert result.exit_code == 2
        assert "Invalid -G/--groups selection" in result.output
        assert "out of bounds" in result.output

    def test_visualize_surface_atoms_accepts_whitespace_selection(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.visualize.PyMOLHybridVisualizationJob",
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-SA",
                "1 2",
            ],
        )
        assert result.exit_code == 0, result.output
        assert kwargs["surface_atoms"] == "1 2"

    def test_visualize_surface_atoms_checks_every_directory_molecule(
        self, tmp_path, single_molecule_xyz_file, visualized_1_mer_xyz_file
    ):
        shutil.copy(single_molecule_xyz_file, tmp_path / "large.xyz")
        shutil.copy(visualized_1_mer_xyz_file, tmp_path / "small.xyz")
        result = invoke_mol_cli(
            [
                "-d",
                str(tmp_path),
                "-t",
                "xyz",
                "visualize",
                "-H",
                "surface",
                "-SA",
                "50",
            ]
        )
        assert result.exit_code == 2
        assert "Invalid -SA/--surface-atoms selection" in result.output
        assert "out of bounds" in result.output

    @pytest.mark.parametrize(
        "selection, message",
        [
            ("0", "out of bounds"),
            ("abc", "Invalid atom index token"),
            ("10-1", "range start 10 exceeds its end 1"),
            ("1-100", "out of bounds"),
        ],
    )
    def test_visualize_surface_atoms_rejects_invalid_selection(
        self, single_molecule_xyz_file, selection, message
    ):
        result = invoke_mol_cli(
            [
                "-f",
                single_molecule_xyz_file,
                "visualize",
                "-H",
                "surface",
                "-SA",
                selection,
            ]
        )
        assert result.exit_code == 2
        assert "Invalid -SA/--surface-atoms selection" in result.output
        assert message in result.output

    @pytest.mark.parametrize(
        "setup, message",
        [
            ("missing", "Palette file not found"),
            ("invalid-json", "Invalid JSON"),
            ("invalid-schema", "schema is invalid"),
            ("schemes-not-object", "'schemes' must be an object"),
            ("empty-name", "palette names must be"),
            ("scheme-not-object", "must be an object of element colors"),
            ("unknown-name", "Unknown palette name"),
            ("invalid-element", "Invalid element symbol"),
            ("empty-element", "Invalid element symbol"),
            ("dummy-element", "Invalid element symbol"),
            ("invalid-color", "Invalid color value"),
            (
                "count-mismatch",
                "exactly one -P/--palette name per -G/--groups group",
            ),
            (
                "auto-count-mismatch",
                "at least one --palette-file scheme per -G/--groups group",
            ),
        ],
    )
    def test_visualize_palette_validation_errors(
        self, tmp_path, single_molecule_xyz_file, setup, message, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        palette_file = tmp_path / "palettes.json"
        args = [
            "-f",
            single_molecule_xyz_file,
            "visualize",
            "-H",
            "surface",
            "-G",
            "1-2",
            "-G",
            "3-4",
            "--palette-file",
            str(palette_file),
            "-P",
            "slate",
            "-P",
            "teal",
        ]
        if setup == "missing":
            pass
        elif setup == "invalid-json":
            palette_file.write_text("{", encoding="utf-8")
        elif setup == "invalid-schema":
            palette_file.write_text('{"palette": {}}', encoding="utf-8")
        elif setup == "schemes-not-object":
            palette_file.write_text('{"schemes": []}', encoding="utf-8")
        elif setup == "empty-name":
            palette_file.write_text(
                '{"schemes": {"": {"C": [0.1, 0.2, 0.3]}}}',
                encoding="utf-8",
            )
            args = args[:-2]
        elif setup == "scheme-not-object":
            palette_file.write_text(
                '{"schemes": {"slate": []}}', encoding="utf-8"
            )
            args = args[:-2]
        elif setup == "unknown-name":
            write_hybrid_palette_file(palette_file)
            args[-1] = "missing"
        elif setup == "invalid-element":
            write_hybrid_palette_file(
                palette_file, schemes={"slate": {"Xx": [1.0, 1.0, 1.0]}}
            )
            args = args[:-2]
        elif setup == "empty-element":
            write_hybrid_palette_file(
                palette_file, schemes={"slate": {"": [1.0, 1.0, 1.0]}}
            )
            args = args[:-2]
        elif setup == "dummy-element":
            write_hybrid_palette_file(
                palette_file, schemes={"slate": {"X": [1.0, 1.0, 1.0]}}
            )
            args = args[:-2]
        elif setup == "invalid-color":
            write_hybrid_palette_file(
                palette_file, schemes={"slate": {"C": [1.2, 0.0, 0.0]}}
            )
            args = args[:-2]
        elif setup == "count-mismatch":
            write_hybrid_palette_file(palette_file)
            args = args[:-2]
        elif setup == "auto-count-mismatch":
            write_hybrid_palette_file(
                palette_file, schemes={"slate": {"C": [0.42, 0.46, 0.52]}}
            )
            args = args[:-4]
        else:
            write_hybrid_palette_file(palette_file)

        result = invoke_mol_cli(args)
        assert result.exit_code == 2
        assert message in result.output
        if setup == "invalid-json":
            template = tmp_path / "template_hybrid_palettes.json"
            assert f"Wrote template JSON file {template}." in result.output
            assert template.is_file()


def _invoke_mol_qmmm_callback(**overrides):
    """Direct-invocation helper for BUGS_FOUND.md #38: `mol_qmmm` has
    no subcommands registered and is never attached to any parent CLI
    group, so it cannot be reached via CliRunner (Click raises "Missing
    command" before the group callback ever runs). This bypasses
    Click's command routing to unit-test the callback body itself."""
    import click

    from chemsmart.cli.mol.mol import mol_qmmm

    kwargs = dict(
        filenames=None,
        label=None,
        append_label=None,
        index=None,
        directory=None,
        filetype=None,
        program=None,
        pubchem=None,
    )
    kwargs.update(overrides)
    ctx = click.Context(mol_qmmm, obj={})
    ctx.invoke(mol_qmmm.callback, **kwargs)
    return ctx.obj


class TestMolQmmmGroupDirectInvocation:
    """See BUGS_FOUND.md #38: mol_qmmm is orphaned code with no
    reachable entry point. These tests exercise its callback body
    directly via ctx.invoke to get unit coverage on logic that no real
    CLI invocation can ever reach."""

    def test_directory_and_filetype(self, tmp_path, single_molecule_xyz_file):
        shutil.copy(single_molecule_xyz_file, tmp_path / "a.xyz")
        obj = _invoke_mol_qmmm_callback(
            directory=str(tmp_path), filetype="xyz"
        )
        assert obj["label"] == f"all_xyz_files_in_{tmp_path.name}"
        assert len(obj["molecules"]) == 1

    def test_directory_and_filetype_respects_explicit_label(
        self, tmp_path, single_molecule_xyz_file
    ):
        shutil.copy(single_molecule_xyz_file, tmp_path / "a.xyz")
        obj = _invoke_mol_qmmm_callback(
            directory=str(tmp_path), filetype="xyz", label="custom"
        )
        assert obj["label"] == "custom"

    def test_directory_and_program(self, tmp_path):
        """An empty directory yields zero matched output files, so no
        real Gaussian/ORCA log parsing is needed to exercise this
        branch (mirrors the equivalent `mol`-group test)."""
        obj = _invoke_mol_qmmm_callback(
            directory=str(tmp_path), program="gaussian"
        )
        assert (
            obj["label"]
            == f"all_output_files_from_gaussian_in_{tmp_path.name}"
        )
        assert obj["molecules"] == []

    def test_no_filenames_no_pubchem_warns_and_returns_none(self):
        obj = _invoke_mol_qmmm_callback()
        assert obj["molecules"] is None
        assert obj["label"] is None
        assert obj["qmmm"] is True

    def test_filenames_and_pubchem_both_specified_raises(self):
        with pytest.raises(ValueError, match="have been specified"):
            _invoke_mol_qmmm_callback(filenames=("a.xyz",), pubchem="water")

    def test_single_filename_loads_qmmm_molecule(
        self, single_molecule_xyz_file
    ):
        obj = _invoke_mol_qmmm_callback(filenames=(single_molecule_xyz_file,))
        assert obj["label"] == "crest_best"
        assert len(obj["molecules"]) == 1

    def test_multiple_filenames_early_return(self):
        obj = _invoke_mol_qmmm_callback(filenames=("a.xyz", "b.xyz"))
        assert obj["molecules"] is None
        assert obj["filenames"] == ("a.xyz", "b.xyz")

    def test_pubchem_success(self):
        with patch(
            "chemsmart.io.molecules.structure.QMMMMolecule.from_pubchem",
            return_value=[MagicMock()],
        ) as mock_from_pubchem:
            obj = _invoke_mol_qmmm_callback(pubchem="water", label="water_mol")
        assert obj["label"] == "water_mol"
        mock_from_pubchem.assert_called_once_with(
            identifier="water", return_list=True
        )

    def test_label_and_append_label_both_given_raises(
        self, single_molecule_xyz_file
    ):
        with pytest.raises(ValueError, match="not both"):
            _invoke_mol_qmmm_callback(
                filenames=(single_molecule_xyz_file,),
                label="x",
                append_label="y",
            )

    def test_append_label_suffix(self, single_molecule_xyz_file):
        obj = _invoke_mol_qmmm_callback(
            filenames=(single_molecule_xyz_file,), append_label="suffix"
        )
        assert obj["label"] == "crest_best_suffix"

    def test_index_selects_specific_structure(
        self, multiple_molecules_xyz_file
    ):
        obj = _invoke_mol_qmmm_callback(
            filenames=(multiple_molecules_xyz_file,), index="2"
        )
        assert len(obj["molecules"]) == 1

    def test_default_index_uses_last_molecule(
        self, multiple_molecules_xyz_file
    ):
        obj = _invoke_mol_qmmm_callback(
            filenames=(multiple_molecules_xyz_file,)
        )
        assert len(obj["molecules"]) == 1

    def test_molecules_converted_to_qmmm_molecule(
        self, single_molecule_xyz_file
    ):
        from chemsmart.io.molecules.structure import QMMMMolecule

        obj = _invoke_mol_qmmm_callback(filenames=(single_molecule_xyz_file,))
        assert all(isinstance(m, QMMMMolecule) for m in obj["molecules"])
