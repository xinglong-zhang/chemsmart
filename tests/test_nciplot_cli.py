"""
Tests for the ``nciplot`` CLI command.

Each test uses :class:`click.testing.CliRunner` to invoke the ``nciplot``
command and :mod:`unittest.mock` to intercept the job constructor so that
the call kwargs can be inspected without running an actual NCIPLOT job.
"""

from unittest.mock import MagicMock, patch

import pytest

from tests.helpers import run_nciplot_and_capture_kwargs, write_text_file


class TestNciplotCLI:
    def test_requires_file_or_pubchem(self):
        with pytest.raises(ValueError, match="Must provide at least one"):
            run_nciplot_and_capture_kwargs([])

    def test_single_file_job_creation_promolecular_label(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_nciplot_and_capture_kwargs(
            ["-f", single_molecule_xyz_file]
        )
        assert result.exit_code == 0, result.output
        assert kwargs is not None, "NCIPLOTJob was never instantiated"
        assert kwargs["label"].endswith("_promolecular")

    def test_custom_label_preserved(self, single_molecule_xyz_file):
        result, kwargs = run_nciplot_and_capture_kwargs(
            ["-f", single_molecule_xyz_file, "-l", "my_label"]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "my_label_promolecular"

    def test_append_label_follows_the_file_name(
        self, single_molecule_xyz_file
    ):
        from pathlib import Path

        result, kwargs = run_nciplot_and_capture_kwargs(
            ["-f", single_molecule_xyz_file, "-a", "nci"]
        )
        assert result.exit_code == 0, result.output
        stem = Path(single_molecule_xyz_file).stem
        assert kwargs["label"] == f"{stem}_nci_promolecular"

    def test_label_and_append_label_are_exclusive(
        self, single_molecule_xyz_file
    ):
        with pytest.raises(ValueError, match="not both"):
            run_nciplot_and_capture_kwargs(
                ["-f", single_molecule_xyz_file, "-l", "a", "-a", "b"]
            )

    def test_multiple_files_label_joined(self, single_molecule_xyz_file):
        result, kwargs = run_nciplot_and_capture_kwargs(
            [
                "-f",
                single_molecule_xyz_file,
                "-f",
                single_molecule_xyz_file,
            ]
        )
        assert result.exit_code == 0, result.output
        assert "_and_" in kwargs["label"]

    def test_fragments_option_parsed(self, single_molecule_xyz_file):
        result, kwargs = run_nciplot_and_capture_kwargs(
            [
                "-f",
                single_molecule_xyz_file,
                "--fragments",
                "{1: [1, 2, 3], 2: [4, 5, 6]}",
            ]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["settings"].fragments == {1: [1, 2, 3], 2: [4, 5, 6]}

    def test_invalid_fragments_option_raises(self, single_molecule_xyz_file):
        result, _ = run_nciplot_and_capture_kwargs(
            [
                "-f",
                single_molecule_xyz_file,
                "--fragments",
                "not-a-literal(",
            ]
        )
        assert result.exit_code != 0

    def test_ranges_option_parsed(self, single_molecule_xyz_file):
        result, kwargs = run_nciplot_and_capture_kwargs(
            [
                "-f",
                single_molecule_xyz_file,
                "--ranges",
                "[[-0.1,-0.02],[-0.02,0.02]]",
            ]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["settings"].ranges == [[-0.1, -0.02], [-0.02, 0.02]]

    def test_invalid_ranges_option_raises(self, single_molecule_xyz_file):
        result, _ = run_nciplot_and_capture_kwargs(
            [
                "-f",
                single_molecule_xyz_file,
                "--ranges",
                "not-a-literal(",
            ]
        )
        assert result.exit_code != 0

    def test_wfn_file_skips_promolecular_suffix(self, tmp_path):
        wfn_file = write_text_file(
            tmp_path / "test.wfn", "dummy wavefunction data"
        )
        result, kwargs = run_nciplot_and_capture_kwargs(["-f", str(wfn_file)])
        assert result.exit_code == 0, result.output
        assert not kwargs["label"].endswith("_promolecular")

    def test_custom_label_already_ending_promolecular_not_duplicated(
        self, single_molecule_xyz_file
    ):
        result, kwargs = run_nciplot_and_capture_kwargs(
            [
                "-f",
                single_molecule_xyz_file,
                "-l",
                "my_label_promolecular",
            ]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "my_label_promolecular"

    def test_pubchem_success_appends_promolecular_suffix(self):
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=MagicMock(),
        ):
            result, kwargs = run_nciplot_and_capture_kwargs(
                ["-P", "water", "-l", "water_label"]
            )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "water_label_promolecular"

    def test_pubchem_label_already_ending_promolecular_not_duplicated(self):
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=MagicMock(),
        ):
            result, kwargs = run_nciplot_and_capture_kwargs(
                ["-P", "water", "-l", "water_promolecular"]
            )
        assert result.exit_code == 0, result.output
        assert kwargs["label"] == "water_promolecular"

    def test_pubchem_requires_label(self):
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=MagicMock(),
        ):
            with pytest.raises(
                AssertionError, match="Label for file is required"
            ):
                run_nciplot_and_capture_kwargs(["-P", "water"])

    def test_pubchem_and_filenames_mutually_exclusive(
        self, single_molecule_xyz_file
    ):
        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=MagicMock(),
        ):
            with pytest.raises(AssertionError, match="Cannot provide both"):
                run_nciplot_and_capture_kwargs(
                    [
                        "-f",
                        single_molecule_xyz_file,
                        "-P",
                        "water",
                        "-l",
                        "water_label",
                    ]
                )


class TestNciplotIndexSelection:
    """``-i`` picks structures from one file, as for every other program."""

    def test_one_index_builds_one_job_on_that_structure(
        self, multiple_molecules_xyz_file
    ):
        from pathlib import Path

        from chemsmart.io.molecules.structure import Molecule

        result, kwargs = run_nciplot_and_capture_kwargs(
            ["-f", multiple_molecules_xyz_file, "-i", "2"]
        )
        assert result.exit_code == 0, result.output
        stem = Path(multiple_molecules_xyz_file).stem
        assert kwargs["label"] == f"{stem}_idx2_promolecular"
        expected = Molecule.from_filepath(
            multiple_molecules_xyz_file, index="2"
        )
        assert list(kwargs["molecule"].symbols) == list(expected.symbols)
        assert "filenames" not in kwargs or kwargs["filenames"] is None

    @pytest.mark.parametrize(
        "extra_args, error",
        [
            (["-f", "other.xyz"], "exactly one file"),
            ([], "wavefunction"),
        ],
    )
    def test_index_needs_one_structure_file(
        self, tmp_path, multiple_molecules_xyz_file, extra_args, error
    ):
        from click.testing import CliRunner

        from chemsmart.cli.nciplot.nciplot import nciplot

        first = (
            multiple_molecules_xyz_file
            if extra_args
            else str(write_text_file(tmp_path / "w.wfn", "wfn"))
        )
        result = CliRunner().invoke(
            nciplot, ["-f", first, *extra_args, "-i", "1"], obj={}
        )
        assert result.exit_code != 0
        assert error in result.output

    @pytest.mark.parametrize(
        "label_options, label_stem",
        [
            ([], "{stem}_idx{n}_promolecular"),
            (["-l", "mine"], "mine_idx{n}_promolecular"),
            (["-a", "nci"], "{stem}_nci_idx{n}_promolecular"),
        ],
    )
    def test_sub_array_tasks_replay_one_structure_each(
        self,
        label_options,
        label_stem,
        multiple_molecules_xyz_file,
        pbs_server,
    ):
        from pathlib import Path

        from click.testing import CliRunner

        from chemsmart.cli.main import entry_point
        from chemsmart.jobs.nciplot.job import NCIPLOTJob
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
                ["sub", "-s", "PBS", "--test", "nciplot"]
                + ["-f", multiple_molecules_xyz_file, "-i", "1,3"]
                + label_options,
                obj={},
                catch_exceptions=False,
            )
        assert result.exit_code == 0, result.output
        children = submit_array.call_args.kwargs["batch_job"].jobs
        tasks = submit_array.call_args.kwargs["cli_args"]
        stem = Path(multiple_molecules_xyz_file).stem
        assert [child.label for child in children] == [
            label_stem.format(stem=stem, n=n) for n in (1, 3)
        ]
        for task_cli, child in zip(tasks, children):
            assert replay_array_task_cli(task_cli, pbs_server, NCIPLOTJob) == [
                child.label
            ]

    def test_batch_rewrites_the_options_after_nciplot(
        self, multiple_molecules_xyz_file
    ):
        from click.testing import CliRunner

        from chemsmart.cli.nciplot.nciplot import nciplot
        from chemsmart.jobs.nciplot.batch import NCIPLOTBatchJob
        from tests.helpers import assert_batch_rewriter_bound_to

        result = CliRunner().invoke(
            nciplot,
            ["-f", multiple_molecules_xyz_file, "-i", "1,3"],
            obj={},
            standalone_mode=False,
        )
        assert result.exit_code == 0, result.output
        batch = result.return_value
        assert isinstance(batch, NCIPLOTBatchJob)
        assert_batch_rewriter_bound_to(
            batch.rewrite_cli, "nciplot", options_follow_token=True
        )
