"""DGL QM9 and revQM9 geometry input."""

import logging
import os
import pickle
import shutil
import sqlite3
from importlib import import_module
from unittest.mock import MagicMock, patch
from zipfile import ZipFile

import numpy as np
import pytest
from ase.units import Hartree
from click.testing import CliRunner
from numpy.lib.format import write_array_header_1_0

from chemsmart.cli.database.assemble import assemble
from chemsmart.database.assemble import NPZAssembler
from chemsmart.database.database import Database
from chemsmart.database.inspect import DatabaseInspector
from chemsmart.io.molecules.structure import Molecule
from chemsmart.io.npz import NPZFile
from tests.helpers import (
    make_cli_ctx_obj,
    npz_test_flaky,
    npz_test_record,
    npz_test_stored,
    write_revqm9_npz,
)


class TestNPZStructures:
    def test_rejects_unknown_dataset(self, io_test_directory):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        with pytest.raises(ValueError, match="Dataset must be"):
            NPZFile(source, dataset="unknown")

    @pytest.mark.parametrize("value", [np.nan, "invalid"])
    def test_rejects_nonfinite_or_nonnumeric_dataset_property(
        self, tmp_path, value
    ):
        source = tmp_path / "invalid.npz"
        np.savez(
            source, coords=np.zeros((1, 1, 3)), charges=[[2]], homo=[value]
        )
        with pytest.raises(ValueError, match="finite"):
            NPZFile(str(source)).get_molecules()

    def test_rejects_unsupported_npy_version(self, tmp_path):
        source = tmp_path / "invalid.npz"
        with ZipFile(source, "w") as archive:
            archive.writestr("coords.npy", b"\x93NUMPY\x03\x00")
            archive.writestr("charges.npy", b"\x93NUMPY\x03\x00")
        with pytest.raises(ValueError, match="Unsupported NPY version"):
            NPZFile(str(source)).get_molecules()

    def test_assemble_rejects_non_npz_file(self, tmp_path):
        source = tmp_path / "molecule.xyz"
        source.write_text("1\nhelium\nHe 0 0 0\n")
        result = CliRunner().invoke(assemble, ["-f", str(source)], obj={})
        assert result.exit_code != 0
        assert "Expected an NPZ file" in result.output

    @pytest.mark.parametrize("option", ["--dataset", "--method", "--basis"])
    def test_assemble_requires_file_for_dataset_options(self, option):
        value = "qm9" if option == "--dataset" else "test"
        result = CliRunner().invoke(assemble, [option, value], obj={})
        assert result.exit_code != 0
        assert "require --file" in result.output

    def test_failed_npz_insert_rolls_back_record(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        db = Database(str(tmp_path / "records.db"))
        db.create()
        with db.get_connection() as conn:
            conn.execute("DROP TABLE dataset_properties")
        records = NPZAssembler(
            str(source), index="1", dataset="revqm9"
        ).assemble()
        assert db.insert_records(records) == 0
        assert db.count_records() == 0

    def test_failed_npz_update_preserves_existing_record(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        db = Database(str(tmp_path / "records.db"))
        db.create()
        assert (
            db.insert_records(
                NPZAssembler(
                    str(source), index="1", dataset="revqm9"
                ).assemble()
            )
            == 1
        )
        with db.get_connection() as conn:
            conn.execute("DROP TABLE dataset_properties")
        records = NPZAssembler(
            str(source), index="1", dataset="revqm9", method="PBE0"
        ).assemble()
        assert db.insert_records(records) == 0
        record = db.get_record(record_index=1)
        assert record["meta"]["method"] == "aPBE0"
        assert len(record["molecules"]) == 1

    def test_npz_reimport_preserves_record_index_and_declared_data(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        output = tmp_path / "records.db"
        base = ["-f", str(source), "-i", "1", "-o", str(output)]

        def run(extra):
            result = CliRunner().invoke(assemble, base + extra, obj={})
            assert result.exit_code == 0, (result.output, result.exception)

        run([])
        db = Database(str(output))
        record = db.get_record(record_index=1)
        assert record["meta"]["method"] is None
        assert record["results"]["total_energy"] == pytest.approx(
            -40.47574250955533
        )
        restored = Molecule.from_filepath(str(output), record_index=1)
        assert restored.energy == pytest.approx(-40.47574250955533)
        run(["--dataset", "revqm9"])
        record = db.get_record(record_index=1)
        assert record["meta"]["method"] == "aPBE0"
        homo = record["results"]["homo_energy"]
        assert homo is not None
        run([])
        record = db.get_record(record_index=1)
        assert db.count_records() == 1
        assert record["meta"]["method"] == "aPBE0"
        assert record["results"]["homo_energy"] == homo
        run(["--dataset", "revqm9", "--method", "PBE0"])
        assert db.get_record(record_index=1)["meta"]["method"] == "PBE0"

    def test_npz_database_cli_metadata_override(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        output = tmp_path / "custom.db"
        result = CliRunner().invoke(
            assemble,
            [
                "-f",
                str(source),
                "--dataset",
                "revqm9",
                "--method",
                "PBE0",
                "--basis",
                "def2-SVP",
                "-i",
                "1",
                "-o",
                str(output),
            ],
            obj={},
        )
        assert result.exit_code == 0, (result.output, result.exception)
        record = Database(str(output)).get_record(record_index=1)
        assert record["meta"]["method"] == "PBE0"
        assert record["meta"]["basis"] == "def2-SVP"

    @pytest.mark.parametrize(
        "dataset,method,basis,expected_source,expected_method,expected_basis",
        [
            (None, None, None, None, None, None),
            ("revqm9", None, None, "revQM9", "aPBE0", "cc-pVTZ"),
            ("qm9", None, None, "qm9_eV", "B3LYP", "6-31G(2df,p)"),
            ("qm9", "PBE0", "def2-SVP", "qm9_eV", "PBE0", "def2-SVP"),
            (
                "revqm9",
                "custom",
                "custom-basis",
                "revQM9",
                "custom",
                "custom-basis",
            ),
        ],
    )
    def test_npz_database_metadata(
        self,
        tmp_path,
        dataset,
        method,
        basis,
        expected_source,
        expected_method,
        expected_basis,
        io_test_directory,
    ):
        filename = (
            "qm9_eV_subset.npz" if dataset == "qm9" else "revQM9_subset.npz"
        )
        source = os.path.join(io_test_directory, filename)
        record = next(
            NPZAssembler(
                source, index="1", dataset=dataset, method=method, basis=basis
            ).assemble()
        )
        assert record.provenance["program"] == expected_source
        assert record.meta["method"] == expected_method
        assert record.meta["basis"] == expected_basis
        if dataset is None:
            properties = record.molecules[0]["dataset_properties"]
            assert properties["homo"]["unit"] is None

    def test_npz_rejects_mismatched_dataset(self, io_test_directory):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        with pytest.raises(ValueError, match="layout does not match"):
            list(NPZAssembler(source, index="1", dataset="qm9").assemble())

    @pytest.mark.parametrize(
        "filename", ["revQM9_subset.npz", "qm9_eV_subset.npz"]
    )
    def test_npz_database_import(self, tmp_path, filename, io_test_directory):
        source = os.path.join(io_test_directory, filename)
        output = tmp_path / "dataset.db"
        dataset = "revqm9" if filename.startswith("rev") else "qm9"
        args = [
            "-f",
            str(source),
            "--dataset",
            dataset,
            "-i",
            "3,1",
            "-o",
            str(output),
        ]
        result = CliRunner().invoke(assemble, args, obj={})
        assert result.exit_code == 0, (result.output, result.exception)
        with sqlite3.connect(output) as conn:
            rows = conn.execute(
                "SELECT r.program, r.total_energy, r.homo_energy, "
                "r.normal_termination, rs.structure_index_in_file, rs.energy "
                "FROM records r JOIN record_structures rs USING (record_id) "
                "ORDER BY r.record_index"
            ).fetchall()
        assert len(rows) == 2
        assert [row[4] for row in rows] == [3, 1]
        assert all(row[3] is None for row in rows)
        record = Database(str(output)).get_record(record_index=2)
        properties = record["molecules"][0]["dataset_properties"]
        restored = Molecule.from_filepath(str(output), record_index=2)
        assert (restored.charge, restored.multiplicity) == (0, 1)
        assert restored.structure_index_in_file == 1
        if filename.startswith("rev"):
            assert rows[1][1] == pytest.approx(-40.47574250955533)
            assert rows[1][5] == pytest.approx(rows[1][1])
            assert restored.energy == pytest.approx(-40.47574250955533)
            assert rows[1][2] == pytest.approx(-0.4093204819908599 * Hartree)
            assert properties["homo"]["value"] == pytest.approx(-0.40932048)
            assert properties["homo"]["unit"] == "Hartree"
            assert restored.homo == pytest.approx(-0.40932048)
            assert restored.atomization == pytest.approx(-0.66538218)
            assert restored.dataset_source == "revQM9"
            assert properties["dipole"]["unit"] == "Debye"
            assert properties["atomization"]["unit"] == "Hartree"
            assert properties["lumo"]["unit"] == "Hartree"
            assert record["molecules"][0][
                "dipole_moment_magnitude"
            ] == pytest.approx(1.2762092032023672e-05)
            assert record["results"]["lumo_energy"] == pytest.approx(
                0.06115874826417237 * Hartree
            )
            detail = DatabaseInspector(
                str(output), index=2
            ).format_record_detail()
            assert "HOMO Energy (eV)" in detail
            assert "LUMO Energy (eV)" in detail
            assert "-11.138" in detail
            assert "1.664" in detail
            assert "α-HOMO Energy" not in detail
            assert properties["atomization"]["value"] == pytest.approx(
                -0.66538218
            )
        else:
            assert rows[1][1] is None
            assert rows[1][2] == pytest.approx(-10.54985436)
            assert properties["U0"]["value"] == pytest.approx(-17.17218053)
            assert properties["U0"]["unit"] == "eV"
            assert restored.U0 == pytest.approx(-17.17218053)
            assert restored.dataset_source == "qm9_eV"

    def test_revqm9_subset_fixture(self, io_test_directory):
        # First five entries from the official revQM9 dataset.
        path = os.path.join(io_test_directory, "revQM9_subset.npz")
        molecules = Molecule.from_filepath(path, index=":", return_list=True)
        assert len(molecules) == 5
        assert [m.empirical_formula for m in molecules[:3]] == [
            "CH4",
            "H3N",
            "H2O",
        ]
        assert molecules[0].energy == pytest.approx(-40.47574250955533)
        assert molecules[0].homo == pytest.approx(-0.40932048)
        assert molecules[0].atomization == pytest.approx(-0.66538218)
        assert molecules[2].structure_index_in_file == 3
        selected = Molecule.from_filepath(path, index="3,1")
        assert [m.empirical_formula for m in selected] == ["H2O", "CH4"]
        assert selected[1].energy == pytest.approx(molecules[0].energy)
        assert selected[1].homo == molecules[0].homo

    def test_dgl_qm9_ev_subset_fixture(self, io_test_directory):
        # First five molecules from DGL's qm9_eV.npz, with original arrays.
        path = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        molecules = Molecule.from_filepath(path, index=":", return_list=True)
        assert len(molecules) == 5
        assert [m.num_atoms for m in molecules] == [5, 4, 3, 4, 3]
        assert [m.empirical_formula for m in molecules[:3]] == [
            "CH4",
            "H3N",
            "H2O",
        ]
        np.testing.assert_allclose(
            molecules[0].positions[0],
            [-0.0126981359, 1.0858041578, 0.0080009958],
        )
        assert molecules[0].structure_index_in_file == 1
        assert molecules[0].energy is None
        assert molecules[0].U0 == pytest.approx(-17.17218053)
        selected = Molecule.from_filepath(path, index="3,1")
        assert [m.empirical_formula for m in selected] == ["H2O", "CH4"]

    def test_rejects_misaligned_properties(self, tmp_path):
        path = tmp_path / "invalid_properties.npz"
        np.savez(
            path, coords=np.zeros((2, 1, 3)), charges=[[1], [8]], homo=[-0.2]
        )
        with pytest.raises(ValueError, match="homo.*one value per molecule"):
            Molecule.from_filepath(path, index=":")

    def test_revqm9_ragged_arrays_and_selection(self, tmp_path):
        path = tmp_path / "revQM9.npz"
        coords = write_revqm9_npz(path)
        molecules = Molecule.from_filepath(path, index=":", return_list=True)
        assert [list(m.symbols) for m in molecules] == [["He"], ["H", "H"]]
        assert [m.structure_index_in_file for m in molecules] == [1, 2]
        assert molecules[0].charge == 0 and molecules[0].multiplicity == 1
        assert molecules[0].energy is None
        np.testing.assert_array_equal(molecules[1].positions, coords[1])
        assert list(Molecule.from_filepath(path, index="-1").symbols) == [
            "H",
            "H",
        ]
        assert [
            m.structure_index_in_file
            for m in Molecule.from_filepath(path, index="2,1")
        ] == [2, 1]
        assert len(Molecule.from_filepath(path, index="1:2")) == 1
        assert (
            len(Molecule.from_filepath(path, index="1", return_list=True)) == 1
        )

    def test_dgl_concatenated_molecules_and_selection(self, tmp_path):
        path = tmp_path / "qm9_eV.npz"
        coords = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]])
        np.savez(path, R=coords, Z=[2, 1, 1, 8], N=[1, 2, 1])
        molecules = Molecule.from_filepath(path, index=":", return_list=True)
        assert [list(m.symbols) for m in molecules] == [
            ["He"],
            ["H", "H"],
            ["O"],
        ]
        assert [m.structure_index_in_file for m in molecules] == [1, 2, 3]
        np.testing.assert_array_equal(molecules[1].positions, coords[1:3])
        assert list(NPZFile(path).molecule.symbols) == ["O"]
        assert [
            m.structure_index_in_file
            for m in Molecule.from_filepath(path, index="3,1-2")
        ] == [3, 1, 2]
        with pytest.raises(ValueError, match="1-based"):
            Molecule.from_filepath(path, index="0")
        with pytest.raises(IndexError):
            Molecule.from_filepath(path, index="4")

    def test_revqm9_reads_total_energy_for_selected_molecules(self, tmp_path):
        path = tmp_path / "revqm9.npz"
        np.savez(
            path,
            coords=np.zeros((2, 1, 3)),
            charges=[[1], [8]],
            energies=[-1.2, -3.4],
        )
        molecules = Molecule.from_filepath(path, index="2,1")
        assert [m.energy for m in molecules] == pytest.approx([-3.4, -1.2])

    def test_dgl_u0_is_not_assigned_as_total_energy(self, tmp_path):
        path = tmp_path / "dgl.npz"
        np.savez(path, R=np.zeros((1, 3)), Z=[1], N=[1], U0=[-1.2])
        assert Molecule.from_filepath(path).energy is None

    @pytest.mark.parametrize(
        "energies", [[1.0], [1.0, float("nan")], [[1.0], [2.0]]]
    )
    def test_npz_rejects_invalid_energy_values(self, tmp_path, energies):
        path = tmp_path / "invalid_energy.npz"
        np.savez(
            path,
            coords=np.zeros((2, 1, 3)),
            charges=[[1], [8]],
            energies=energies,
        )
        with pytest.raises(ValueError, match="energies"):
            Molecule.from_filepath(path, index=":")

    @pytest.mark.parametrize(
        "counts, numbers, message",
        [
            ([1, 1], [1, 1, 1], "sum to the number"),
            ([1, 0, 2], [1, 1, 1], "positive integer"),
            ([1, -1, 3], [1, 1, 1], "positive integer"),
            ([1.0, 2.0], [1, 1, 1], "positive integer"),
            ([[1, 2]], [1, 1, 1], "positive integer"),
            ([1, 2], [1, 0, 1], "zero-padded"),
            ([1, 2], [1, 1], "matching atom counts"),
        ],
    )
    def test_dgl_rejects_invalid_data(
        self, tmp_path, counts, numbers, message
    ):
        path = tmp_path / "invalid.npz"
        np.savez(path, R=np.zeros((3, 3)), Z=numbers, N=counts)
        with pytest.raises(ValueError, match=message):
            Molecule.from_filepath(path, index=":")

    def test_npz_rejects_unsupported_layout_and_nonfinite_coordinates(
        self, tmp_path
    ):
        path = tmp_path / "bad.npz"
        np.savez(path, positions=[[0, 0, 0]], atomic_numbers=[2])
        with pytest.raises(ValueError, match="DGL QM9 fields"):
            Molecule.from_filepath(path)
        np.savez(path, R=[[float("nan"), 0, 0]], Z=[2], N=[1])
        with pytest.raises(ValueError, match="finite"):
            Molecule.from_filepath(path)

    @pytest.mark.parametrize(
        "coords, charges, message",
        [
            (np.zeros((2, 1, 3)), [[1]], "matching molecule counts"),
            (np.empty((0, 1, 3)), np.empty((0, 1)), "no molecular structures"),
            (np.zeros((1, 1, 2)), [[1]], r"coordinates must have shape"),
            (np.zeros((1, 2, 3)), [[1]], "atom and coordinate counts differ"),
            (np.zeros((1, 1, 3)), [[-1]], "invalid atomic numbers"),
            (np.zeros((1, 1, 3)), [[1.5]], "invalid atomic numbers"),
            (np.zeros((1, 1, 3)), [[119]], "invalid atomic numbers"),
            (np.zeros((1, 1, 3)), [[float("nan")]], "invalid atomic numbers"),
        ],
    )
    def test_revqm9_rejects_invalid_structures(
        self, tmp_path, coords, charges, message
    ):
        path = tmp_path / "invalid.npz"
        np.savez(path, coords=coords, charges=charges)
        with pytest.raises(ValueError, match=message):
            Molecule.from_filepath(path, index=":")

    def test_revqm9_rejects_invalid_element_symbol(self, tmp_path):
        path = tmp_path / "invalid_element.npz"
        np.savez(path, coords=[[0, 0, 0]], charges=[1], elements=["Invalid"])
        with pytest.raises(ValueError, match="invalid elements"):
            Molecule.from_filepath(path)

    @pytest.mark.parametrize(
        "extra", [{"elements": ["C"]}, {"atomic_numbers": [6]}]
    )
    def test_npz_rejects_conflicting_atom_identity(self, tmp_path, extra):
        path = tmp_path / "conflict.npz"
        np.savez(path, coords=[[0, 0, 0]], charges=[8], **extra)
        with pytest.raises(ValueError, match="conflicting atomic identities"):
            Molecule.from_filepath(path)

    def test_npz_rejects_mismatched_atom_numbers_and_elements(self, tmp_path):
        path = tmp_path / "conflict.npz"
        np.savez(
            path,
            coords=[[0, 0, 0]],
            charges=[8],
            atomic_numbers=[8],
            elements=["C"],
        )
        with pytest.raises(ValueError, match="conflicting atomic identities"):
            Molecule.from_filepath(path)

    def test_npz_rejects_padded_qm9_arrays(self, tmp_path):
        path = tmp_path / "padded.npz"
        np.savez(
            path, R=np.zeros((2, 3, 3)), Z=[[6, 1, 0], [8, 0, 0]], N=[2, 1]
        )
        with pytest.raises(ValueError, match="must concatenate all atoms"):
            Molecule.from_filepath(path, index=":")

    def test_npz_rejects_padded_qm9_arrays_that_contradict_their_counts(
        self, tmp_path
    ):
        """No zeros reveal the padding, and N disagrees with the atom count."""
        path = tmp_path / "padded.npz"
        np.savez(path, R=np.zeros((2, 2, 3)), Z=[[1, 1], [8, 8]], N=[1, 2])
        with pytest.raises(ValueError, match="must concatenate all atoms"):
            Molecule.from_filepath(path, index=":")

    def test_npz_rejects_arbitrary_pickle_globals(self, tmp_path):
        marker = tmp_path / "unpickled"

        class Payload:
            def __reduce__(self):
                return os.mkdir, (str(marker),)

        path = tmp_path / "untrusted.npz"
        np.savez(
            path, coords=np.array([Payload()], dtype=object), charges=[[1]]
        )
        with pytest.raises(ValueError, match="Disallowed pickle global"):
            Molecule.from_filepath(path)
        assert not marker.exists()

    def test_npz_rejects_pickled_array_header_mismatch(self, tmp_path):
        path = tmp_path / "mismatch.npz"
        with ZipFile(path, "w") as archive:
            with archive.open("coords.npy", "w") as stream:
                write_array_header_1_0(
                    stream,
                    {"descr": "|O", "fortran_order": False, "shape": (2,)},
                )
                pickle.dump(np.array([np.zeros((1, 3))], dtype=object), stream)
            with archive.open("charges.npy", "w") as stream:
                np.lib.format.write_array(stream, np.array([[2]]))
        with pytest.raises(ValueError, match="does not match its NPY header"):
            Molecule.from_filepath(path)

    @pytest.mark.parametrize("selection", ["2", "-1"])
    @pytest.mark.parametrize(
        "backend, project, job_path, subcommand",
        [
            (
                "gaussian",
                "gas_solv",
                "chemsmart.jobs.gaussian.opt.GaussianOptJob",
                "opt",
            ),
            ("orca", "gas_solv", "chemsmart.jobs.orca.opt.ORCAOptJob", "opt"),
            ("xtb", "test", "chemsmart.jobs.xtb.opt.XTBOptJob", "opt"),
            (
                "crest",
                "test",
                "chemsmart.jobs.crest.conformers.CRESTConformerSearchJob",
                "conformers",
            ),
        ],
    )
    def test_cli_selects_npz_molecule(
        self,
        tmp_path,
        backend,
        project,
        job_path,
        subcommand,
        selection,
        gaussian_jobrunner_no_scratch,
    ):
        path = tmp_path / "revQM9.npz"
        write_revqm9_npz(path)
        command = getattr(
            import_module(f"chemsmart.cli.{backend}.{backend}"), backend
        )
        original_reader = NPZFile.get_molecules
        with (
            patch(job_path, return_value=MagicMock()) as job,
            patch.object(
                NPZFile,
                "get_molecules",
                autospec=True,
                side_effect=original_reader,
            ) as reader,
        ):
            ctx_obj = make_cli_ctx_obj(gaussian_jobrunner_no_scratch)
            result = CliRunner().invoke(
                command,
                [
                    "-p",
                    project,
                    "-f",
                    str(path),
                    "-i",
                    selection,
                    "-c",
                    "0",
                    "-m",
                    "1",
                    subcommand,
                ],
                obj=ctx_obj,
            )
        assert result.exit_code == 0, (result.output, result.exception)
        job.assert_called_once()
        assert list(job.call_args.kwargs["molecule"].symbols) == ["H", "H"]
        assert reader.call_args.kwargs["index"] == selection
        assert ctx_obj["molecule_indices"] == [2]

    @pytest.mark.parametrize(
        "backend,project,job_path,subcommand",
        [
            (
                "gaussian",
                "gas_solv",
                "chemsmart.jobs.gaussian.opt.GaussianOptJob",
                "opt",
            ),
            (
                "orca",
                "gas_solv",
                "chemsmart.jobs.orca.opt.ORCAOptJob",
                "opt",
            ),
            ("xtb", "test", "chemsmart.jobs.xtb.opt.XTBOptJob", "opt"),
            (
                "crest",
                "test",
                "chemsmart.jobs.crest.conformers.CRESTConformerSearchJob",
                "conformers",
            ),
        ],
    )
    def test_cli_npz_preserves_selected_order(
        self,
        tmp_path,
        backend,
        project,
        job_path,
        subcommand,
        gaussian_jobrunner_no_scratch,
    ):
        path = tmp_path / "revQM9.npz"
        write_revqm9_npz(path)
        command = getattr(
            import_module(f"chemsmart.cli.{backend}.{backend}"), backend
        )
        ctx_obj = make_cli_ctx_obj(gaussian_jobrunner_no_scratch)
        with patch(job_path, return_value=MagicMock()) as job:
            result = CliRunner().invoke(
                command,
                [
                    "-p",
                    project,
                    "-f",
                    str(path),
                    "-i",
                    "2,1",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    subcommand,
                ],
                obj=ctx_obj,
            )
        assert result.exit_code == 0, (result.output, result.exception)
        assert ctx_obj["molecule_indices"] == [2, 1]
        assert job.call_count == 2
        passed_formulas = [
            call.kwargs["molecule"].chemical_symbols
            for call in job.call_args_list
        ]
        assert passed_formulas == [["H", "H"], ["He"]]

    @pytest.mark.parametrize(
        "extra",
        [["-d", "."], ["-t", "log"], ["-p", "orca"], ["--include-failed"]],
    )
    def test_npz_import_rejects_directory_options(self, tmp_path, extra):
        source = tmp_path / "input.npz"
        write_revqm9_npz(source)
        output = tmp_path / "output.db"
        result = CliRunner().invoke(
            assemble, ["-f", str(source), "-o", str(output), *extra], obj={}
        )
        assert result.exit_code != 0
        assert "cannot be combined" in result.output
        assert not output.exists()

    def test_dipole_magnitude_does_not_need_a_declared_dataset(
        self, io_test_directory
    ):
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        for dataset in ("qm9", None):
            record = next(
                NPZAssembler(source, index="2", dataset=dataset).assemble()
            )
            molecule = record.molecules[0]
            assert molecule["dipole_moment_magnitude"] == pytest.approx(1.6256)


class TestNPZImportRobustness:
    """Long imports must keep their progress and report what they skipped."""

    @pytest.mark.parametrize("invalid_field", ["coords", "energies", "homo"])
    def test_invalid_structure_is_skipped_but_valid_records_are_saved(
        self, tmp_path, invalid_field
    ):
        source = tmp_path / "mixed.npz"
        coords = np.zeros((3, 1, 3))
        energies = np.array([-1.0, -2.0, -3.0])
        homo = np.array([-0.1, -0.2, -0.3])
        if invalid_field == "coords":
            coords[1, 0, 0] = np.nan
        elif invalid_field == "energies":
            energies[1] = np.nan
        else:
            homo[1] = np.nan
        np.savez(
            source,
            coords=coords,
            charges=np.full((3, 1), 2),
            energies=energies,
            homo=homo,
        )
        db = Database(str(tmp_path / "records.db"))
        db.create()
        assembler = NPZAssembler(str(source), dataset="revqm9")
        assert db.insert_records(assembler.assemble()) == 2
        assert db.count_records() == 2
        assert list(assembler.failed_structures) == [2]

    def test_failed_structures_are_reset_on_retry(self, io_test_directory):
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        assembler = NPZAssembler(source, index="1", dataset="qm9")
        with npz_test_flaky(fails_on=1):
            assert list(assembler.assemble()) == []
        assert assembler.failed_structures
        assert len(list(assembler.assemble())) == 1
        assert assembler.failed_structures == {}

    def test_failed_structure_is_skipped_and_reported(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        db = Database(str(tmp_path / "records.db"))
        db.create()
        assembler = NPZAssembler(source, dataset="qm9")
        with npz_test_flaky(fails_on=4):
            assert db.insert_records(assembler.assemble()) == 4
        assert db.count_records() == 4
        assert assembler.failed_structures == {4: "perception failed"}

    def test_missing_dependency_stops_the_import(
        self, tmp_path, io_test_directory
    ):
        """It would fail every structure, so skipping each hides the cause."""
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        db = Database(str(tmp_path / "records.db"))
        db.create()
        assembler = NPZAssembler(source, dataset="qm9")
        with npz_test_flaky(fails_on=2, error=ImportError("needs Open Babel")):
            with pytest.raises(ImportError, match="Open Babel"):
                db.insert_records(assembler.assemble())
        assert db.count_records() == 1

    def test_failing_record_source_keeps_earlier_records(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        db = Database(str(tmp_path / "records.db"))
        db.create()
        records = NPZAssembler(source, dataset="qm9").assemble()

        def stops_early():
            yield next(records)
            yield next(records)
            raise RuntimeError("source stopped")

        with pytest.raises(RuntimeError, match="source stopped"):
            db.insert_records(stops_early())
        assert db.count_records() == 2

    def test_progress_is_committed_in_batches(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        output = tmp_path / "records.db"
        db = Database(str(output))
        db.create()
        records = NPZAssembler(source, dataset="qm9").assemble()
        seen_by_another_connection = []

        def observing():
            for record in records:
                with sqlite3.connect(output) as other:
                    seen_by_another_connection.append(
                        other.execute(
                            "SELECT COUNT(*) FROM records"
                        ).fetchone()[0]
                    )
                yield record

        with patch("chemsmart.database.database.COMMIT_BATCH_SIZE", 2):
            db.insert_records(observing())
        assert seen_by_another_connection == [0, 0, 2, 2, 4]

    def test_undeclared_import_warns_about_assumed_units(
        self, tmp_path, io_test_directory, caplog
    ):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        with caplog.at_level(logging.WARNING):
            list(NPZAssembler(source, index="1").assemble())
        assert "--dataset revqm9" in caplog.text

    def test_declared_import_does_not_warn(self, io_test_directory, caplog):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        with caplog.at_level(logging.WARNING):
            list(NPZAssembler(source, index="1", dataset="revqm9").assemble())
        assert "--dataset" not in caplog.text

    def test_cli_stores_an_absolute_source_path(
        self, tmp_path, io_test_directory, monkeypatch
    ):
        shutil.copy(
            os.path.join(io_test_directory, "qm9_eV_subset.npz"),
            tmp_path / "input.npz",
        )
        monkeypatch.chdir(tmp_path)
        result = CliRunner().invoke(
            assemble, ["-f", "input.npz", "-i", "1", "-o", "x.db"], obj={}
        )
        assert result.exit_code == 0, (result.output, result.exception)
        record = Database(str(tmp_path / "x.db")).get_record(record_index=1)
        assert os.path.isabs(record["provenance"]["source"])

    def test_cli_reports_skipped_structures(
        self, tmp_path, io_test_directory, caplog
    ):
        source = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        with npz_test_flaky(fails_on=2), caplog.at_level(logging.WARNING):
            result = CliRunner().invoke(
                assemble, ["-f", source, "-o", str(tmp_path / "x.db")], obj={}
            )
        assert result.exit_code == 0, (result.output, result.exception)
        assert "Skipped 1 structure(s)" in caplog.text


class TestNPZDatasetSourceRoundTrip:
    @pytest.mark.parametrize(
        ("filename", "dataset", "source"),
        [
            ("revQM9_subset.npz", None, "revQM9"),
            ("revQM9_subset.npz", "revqm9", "revQM9"),
            ("qm9_eV_subset.npz", None, "qm9_eV"),
            ("qm9_eV_subset.npz", "qm9", "qm9_eV"),
        ],
    )
    def test_source_survives_the_database(
        self, tmp_path, io_test_directory, filename, dataset, source
    ):
        path = os.path.join(io_test_directory, filename)
        output = tmp_path / "records.db"
        db = Database(str(output))
        db.create()
        db.insert_records(
            NPZAssembler(path, index="1", dataset=dataset).assemble()
        )
        direct = Molecule.from_filepath(path, index="1", dataset=dataset)
        restored = Molecule.from_filepath(str(output), record_index=1)
        assert direct.dataset_source == restored.dataset_source == source

    def test_coordinates_only_archive_keeps_its_source(self, tmp_path):
        path = tmp_path / "input.npz"
        np.savez(path, coords=np.zeros((1, 1, 3)), charges=[[2]])
        output = tmp_path / "records.db"
        db = Database(str(output))
        db.create()
        assert db.insert_records(NPZAssembler(str(path)).assemble()) == 1
        restored = Molecule.from_filepath(str(output), record_index=1)
        assert restored.dataset_source == "revQM9"


class TestNPZSelection:
    @pytest.mark.parametrize("index", ["10:12", "99", "1,99"])
    def test_selection_outside_the_file_is_explained(
        self, io_test_directory, index
    ):
        path = os.path.join(io_test_directory, "revQM9_subset.npz")
        with pytest.raises(IndexError, match="selects no structures"):
            Molecule.from_filepath(path, index=index)

    def test_selection_error_names_the_file_size(self, io_test_directory):
        path = os.path.join(io_test_directory, "revQM9_subset.npz")
        with pytest.raises(IndexError, match="which has 5"):
            Molecule.from_filepath(path, index="99")

    def test_indices_are_the_positions_in_the_file(self, io_test_directory):
        path = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        molecules, indices = Molecule.from_filepath_with_indices(path, "3,1")
        assert indices == [3, 1]
        assert [m.chemical_formula for m in molecules] == ["H2O", "CH4"]

    @pytest.mark.parametrize("index", ["2,2", "5,-1"])
    def test_duplicate_job_indices_are_rejected(
        self, io_test_directory, index
    ):
        path = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        with pytest.raises(ValueError, match="Duplicate structure indices"):
            Molecule.from_filepath_with_indices(path, index)

    def test_no_index_reports_no_positions(self, io_test_directory):
        path = os.path.join(io_test_directory, "qm9_eV_subset.npz")
        molecules, indices = Molecule.from_filepath_with_indices(path)
        assert len(molecules) == 5
        assert indices is None

    def test_other_formats_report_positions_too(
        self, multiple_molecules_xyz_file
    ):
        molecules, indices = Molecule.from_filepath_with_indices(
            multiple_molecules_xyz_file, "2"
        )
        assert len(molecules) == 1
        assert indices == [2]

    def test_negative_slice_reports_positions_in_the_file(
        self, multiple_molecules_xyz_file
    ):
        # crest_conformers.xyz holds 18 structures; these indices label the
        # submitted jobs (<label>_idx<N>), so they must be the real positions.
        molecules, indices = Molecule.from_filepath_with_indices(
            multiple_molecules_xyz_file, "-2:"
        )
        assert indices == [17, 18]
        assert [m.structure_index_in_file for m in molecules] == indices


class TestNPZEnergiesWithoutADeclaredDataset:
    """Energies are recorded either way, in each column's fixed unit."""

    def test_revqm9_energies_match_a_declared_import(self, io_test_directory):
        undeclared = npz_test_record(io_test_directory, "revQM9_subset.npz")
        declared = npz_test_record(
            io_test_directory, "revQM9_subset.npz", "revqm9"
        )
        assert undeclared.results == declared.results
        assert undeclared.molecules[0]["energy"] == pytest.approx(
            -40.47574250955533
        )

    def test_revqm9_total_energy_stays_in_hartree_and_orbitals_in_ev(
        self, io_test_directory
    ):
        results = npz_test_record(
            io_test_directory, "revQM9_subset.npz"
        ).results
        assert results["total_energy"] == pytest.approx(-40.47574250955533)
        assert results["homo_energy"] == pytest.approx(
            -0.4093204819908599 * Hartree
        )
        assert results["fmo_gap"] == pytest.approx(
            (0.06115874826417237 + 0.4093204819908599) * Hartree
        )

    def test_qm9_orbital_energies_are_recorded(self, io_test_directory):
        results = npz_test_record(
            io_test_directory, "qm9_eV_subset.npz"
        ).results
        assert results["homo_energy"] == pytest.approx(-10.54985436)
        # U0 is atom-reference-adjusted, so it is not a total energy.
        assert results["total_energy"] is None

    def test_declaring_still_adds_what_it_alone_can_state(
        self, io_test_directory
    ):
        undeclared = npz_test_record(io_test_directory, "revQM9_subset.npz")
        declared = npz_test_record(
            io_test_directory, "revQM9_subset.npz", "revqm9"
        )
        assert undeclared.provenance["program"] is None
        assert undeclared.meta["method"] is None
        assert (
            undeclared.molecules[0]["dataset_properties"]["homo"]["unit"]
            is None
        )
        assert declared.provenance["program"] == "revQM9"
        assert declared.meta["method"] == "aPBE0"
        assert (
            declared.molecules[0]["dataset_properties"]["homo"]["unit"]
            == "Hartree"
        )

    def test_values_reach_the_database_and_export(
        self, tmp_path, io_test_directory
    ):
        source = os.path.join(io_test_directory, "revQM9_subset.npz")
        output = tmp_path / "records.db"
        result = CliRunner().invoke(
            assemble, ["-f", source, "-o", str(output)], obj={}
        )
        assert result.exit_code == 0, (result.output, result.exception)
        record = Database(str(output)).get_record(record_index=1)
        assert record["results"]["total_energy"] == pytest.approx(
            -40.47574250955533
        )
        assert record["results"]["lumo_energy"] == pytest.approx(
            0.06115874826417237 * Hartree
        )


class TestNPZValuesInDatabaseColumns:
    """Calculated values go in the column with the same meaning and unit."""

    @pytest.mark.parametrize("options", [[], ["--dataset", "qm9"]])
    def test_qm9_zero_point_energy_is_in_hartree(
        self, tmp_path, io_test_directory, options
    ):
        record = npz_test_stored(
            tmp_path, io_test_directory, "qm9_eV_subset.npz", *options
        )
        # Methane's zero-point energy is about 28 kcal/mol.
        assert record["results"]["zero_point_energy"] == pytest.approx(
            0.04475, abs=1e-5
        )

    @pytest.mark.parametrize("options", [[], ["--dataset", "qm9"]])
    def test_qm9_rotational_constants_are_in_hz(
        self, tmp_path, io_test_directory, options
    ):
        record = npz_test_stored(
            tmp_path, io_test_directory, "qm9_eV_subset.npz", *options
        )
        expected = [157.7118e9, 157.70997e9, 157.70699e9]
        assert record["results"][
            "rotational_constants_in_Hz"
        ] == pytest.approx(expected, rel=1e-5)
        assert record["molecules"][0]["rotational_constants"] == pytest.approx(
            expected, rel=1e-5
        )

    def test_atom_referenced_energies_stay_out_of_absolute_columns(
        self, tmp_path, io_test_directory
    ):
        record = npz_test_stored(
            tmp_path,
            io_test_directory,
            "qm9_eV_subset.npz",
            "--dataset",
            "qm9",
        )
        for column in ("internal_energy", "enthalpy", "gibbs_free_energy"):
            assert record["results"].get(column) is None
        properties = record["molecules"][0]["dataset_properties"]
        assert properties["U0"]["value"] == pytest.approx(-17.17218053)
        assert properties["G"]["value"] == pytest.approx(-16.15192, abs=1e-4)

    @pytest.mark.parametrize(
        ("filename", "fields"),
        [
            (
                "qm9_eV_subset.npz",
                {
                    "id",
                    "A",
                    "B",
                    "C",
                    "mu",
                    "alpha",
                    "homo",
                    "lumo",
                    "gap",
                    "r2",
                    "zpve",
                    "U0",
                    "U",
                    "H",
                    "G",
                    "Cv",
                },
            ),
            (
                "revQM9_subset.npz",
                {"inds", "atomization", "homo", "lumo", "dipole"},
            ),
        ],
    )
    def test_every_per_molecule_value_is_kept(
        self, tmp_path, io_test_directory, filename, fields
    ):
        record = npz_test_stored(tmp_path, io_test_directory, filename)
        assert set(record["molecules"][0]["dataset_properties"]) == fields

    def test_revqm9_has_no_values_for_qm9_only_columns(
        self, tmp_path, io_test_directory
    ):
        record = npz_test_stored(
            tmp_path,
            io_test_directory,
            "revQM9_subset.npz",
            "--dataset",
            "revqm9",
        )
        assert record["results"].get("zero_point_energy") is None
        assert record["results"].get("rotational_constants_in_Hz") is None
        assert record["molecules"][0][
            "dipole_moment_magnitude"
        ] == pytest.approx(1.2762092032023672e-05)


class TestNPZAdditionalCoverage:
    def test_iter_molecule_results_isolates_per_structure_errors(
        self, tmp_path
    ):
        path = tmp_path / "mixed_ragged.npz"
        coords = np.array(
            [
                np.array([[0.0, 0.0, 0.0]]),
                np.array([[np.nan, 0.0, 0.0]]),
                np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]),
            ],
            dtype=object,
        )
        charges = np.array(
            [
                np.array([2]),
                np.array([1]),
                np.array([1, 1]),
            ],
            dtype=object,
        )
        np.savez(path, coords=coords, charges=charges)
        results = list(NPZFile(str(path)).iter_molecule_results(":"))
        assert [idx for idx, _, _ in results] == [1, 2, 3]
        assert results[0][1] is not None and results[0][2] is None
        assert results[1][1] is None and results[1][2] is not None
        assert results[2][1] is not None and results[2][2] is None

    def test_iter_molecule_results_raises_on_invalid_index_or_schema(
        self, tmp_path
    ):
        bad_schema = tmp_path / "bad.npz"
        np.savez(bad_schema, foo=np.array([1, 2, 3]))
        with pytest.raises(ValueError):
            list(NPZFile(str(bad_schema)).iter_molecule_results(":"))

        good = tmp_path / "good.npz"
        write_revqm9_npz(good)
        with pytest.raises(IndexError):
            list(NPZFile(str(good)).iter_molecule_results("1,99"))

    def test_single_molecule_2d_coords_and_matching_identities_happy_path(
        self, tmp_path
    ):
        path = tmp_path / "single2d.npz"
        np.savez(
            path,
            coords=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]),
            charges=np.array([1, 1]),
            elements=np.array(["H", "H"]),
            energies=np.array([-1.17]),
        )
        molecules = NPZFile(str(path)).get_molecules(return_list=True)
        assert len(molecules) == 1
        assert molecules[0].chemical_symbols == ["H", "H"]
        assert molecules[0].energy == pytest.approx(-1.17)

    def test_matching_elements_and_atomic_numbers_multi_molecule(
        self, tmp_path
    ):
        path = tmp_path / "matched.npz"
        np.savez(
            path,
            coords=np.array(
                [
                    [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]],
                    [[0.0, 0.0, 0.0], [0.0, 0.0, 1.1]],
                ]
            ),
            charges=np.array([[1, 1], [6, 8]]),
            elements=np.array([["H", "H"], ["C", "O"]]),
            atomic_numbers=np.array([[1, 1], [6, 8]]),
        )
        molecules = NPZFile(str(path)).get_molecules(return_list=True)
        assert [m.chemical_symbols for m in molecules] == [
            ["H", "H"],
            ["C", "O"],
        ]

    def test_infinite_coordinates_rejected(self, tmp_path):
        path = tmp_path / "inf.npz"
        np.savez(
            path,
            coords=np.array([[[np.inf, 0.0, 0.0]]]),
            charges=np.array([[1]]),
        )
        with pytest.raises(ValueError, match="finite"):
            NPZFile(str(path)).get_molecules(return_list=True)

    def test_from_filepath_with_indices_xyz_missing_and_single_npz(
        self, tmp_path
    ):
        xyz = tmp_path / "three.xyz"
        xyz.write_text("1\na\nH 0 0 0\n1\nb\nHe 0 0 1\n1\nc\nLi 0 0 2\n")
        mols, indices = Molecule.from_filepath_with_indices(
            str(xyz), index="3,1"
        )
        assert indices == [3, 1]
        assert [m.chemical_symbols for m in mols] == [["Li"], ["H"]]

        mols_none, idx_none = Molecule.from_filepath_with_indices(
            str(xyz), index=None
        )
        assert len(mols_none) == 3
        assert idx_none is None

        with pytest.raises(FileNotFoundError):
            Molecule.from_filepath_with_indices(
                str(tmp_path / "missing.xyz"), index="1"
            )

        npz_path = tmp_path / "rev.npz"
        write_revqm9_npz(npz_path)
        single_mols, single_idx = Molecule.from_filepath_with_indices(
            str(npz_path), index="2"
        )
        assert single_idx == [2]
        assert len(single_mols) == 1
        assert single_mols[0].chemical_symbols == ["H", "H"]

    def test_npz_molecule_constructs_real_gaussian_orca_xtb_inputs(
        self, tmp_path, io_test_directory, gaussian_jobrunner_no_scratch
    ):
        from pathlib import Path

        from chemsmart.jobs.gaussian.settings import GaussianJobSettings
        from chemsmart.jobs.gaussian.singlepoint import GaussianSinglePointJob
        from chemsmart.jobs.gaussian.writer import GaussianInputWriter
        from chemsmart.jobs.orca.settings import ORCAJobSettings
        from chemsmart.jobs.orca.singlepoint import ORCASinglePointJob
        from chemsmart.jobs.orca.writer import ORCAInputWriter

        npz_path = Path(io_test_directory) / "revQM9_subset.npz"
        mol = Molecule.from_filepath(str(npz_path), index="1")
        mol.charge = 0
        mol.multiplicity = 1

        g_settings = GaussianJobSettings(
            functional="B3LYP",
            basis="def2-SVP",
            charge=0,
            multiplicity=1,
            jobtype="sp",
        )
        g_job = GaussianSinglePointJob(
            molecule=mol,
            settings=g_settings,
            label="npz_g",
            jobrunner=gaussian_jobrunner_no_scratch,
        )
        GaussianInputWriter(job=g_job).write(target_directory=str(tmp_path))
        g_text = (tmp_path / "npz_g.com").read_text()
        assert "0 1" in g_text
        assert mol.chemical_symbols[0] in g_text

        o_settings = ORCAJobSettings(
            functional="B3LYP",
            basis="def2-SVP",
            charge=0,
            multiplicity=1,
            jobtype="sp",
        )
        o_job = ORCASinglePointJob(
            molecule=mol,
            settings=o_settings,
            label="npz_o",
            jobrunner=gaussian_jobrunner_no_scratch,
        )
        ORCAInputWriter(job=o_job).write(target_directory=str(tmp_path))
        o_text = (tmp_path / "npz_o.inp").read_text()
        assert "* xyz 0 1" in o_text
        assert mol.chemical_symbols[0] in o_text

        xyz_out = tmp_path / "mol.xyz"
        mol.write_xyz(str(xyz_out), mode="w")
        roundtrip = Molecule.from_filepath(str(xyz_out))
        assert roundtrip.chemical_symbols == mol.chemical_symbols
        np.testing.assert_allclose(roundtrip.positions, mol.positions)
