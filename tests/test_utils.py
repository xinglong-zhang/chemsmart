import os
import shlex
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import numpy as np
import pytest

from chemsmart.cli.utils import build_jobs, freeze_atoms_on_copy
from chemsmart.io.gaussian.input import Gaussian16Input
from chemsmart.io.molecules.structure import CoordinateBlock, Molecule
from chemsmart.utils.io import (
    clean_duplicate_structure,
    clean_label,
    convert_string_indices_to_pymol_id_indices,
    create_molecule_list,
    line_of_all_integers,
    line_of_integer_followed_by_floats,
)
from chemsmart.utils.labels import JobLabel
from chemsmart.utils.utils import (
    OrderedSet,
    check_charge_and_multiplicity,
    cmp_with_ignore,
    content_blocks_by_paragraph,
    convert_list_to_gaussian_frozen_list,
    convert_list_to_orca_frozen_list,
    convert_modred_list_to_string,
    convert_string_index_from_1_based_to_0_based,
    deduplicate_string_keywords,
    extract_number,
    file_cache,
    get_key_by_value_and_number,
    get_list_from_string_range,
    get_prepend_string_for_modred,
    get_prepend_string_list_from_modred_free_format,
    get_range_from_list,
    get_value_by_number,
    is_float,
    is_int,
    is_number,
    iterative_compare,
    kabsch_align,
    kabsch_align2,
    naturally_sorted,
    parse_qmmm_scale_factors,
    positive_int_or_none,
    prune_list_of_elements,
    return_objects_and_indices_from_string_index,
    return_objects_from_string_index,
    run_command,
    sdf2molecule,
    str_indices_range_to_list,
    string2index_1based,
    strip_out_comments,
    sum_time_hours,
    two_files_have_similar_contents,
    two_lists_have_similar_contents,
    update_dict_with_existing_keys,
    write_list_of_lists_as_a_string_with_empty_line_between_lists,
)
from tests.helpers import (
    make_cli_ctx,
    make_executable_file,
    make_formaldehyde_molecule,
    write_text_file,
)


class TestUtils:
    def test_is_float(self):
        assert is_float("-1.0")
        assert is_float("1.9")
        assert is_float("-0.1")
        assert not is_float("-1")
        assert not is_float("1")
        assert not is_float("abc")

    def test_content_blocking(self, gaussian_opt_inputfile):
        g16_input = Gaussian16Input(filename=gaussian_opt_inputfile)
        content_blocks = content_blocks_by_paragraph(g16_input.contents)
        assert len(content_blocks) == 3
        cb_string = "\n".join(content_blocks[2])
        cb = CoordinateBlock(coordinate_block=cb_string)
        assert cb.molecule.empirical_formula == "C7H5ClO"
        assert cb.molecule.translation_vectors is None
        assert all(
            np.isclose(
                cb.molecule.positions[0],
                [-0.544821, -1.169457, 0.000127],
                atol=1e-4,
            )
        )

    def test_cmp_with_ignore_string(
        self,
        gaussian_written_sp_from_nhc_singlet_log_with_custom_basis_from_api_file,
        gaussian_written_sp_from_nhc_singlet_log_with_custom_basis_from_api_file_v2,
    ):
        assert cmp_with_ignore(
            gaussian_written_sp_from_nhc_singlet_log_with_custom_basis_from_api_file,
            gaussian_written_sp_from_nhc_singlet_log_with_custom_basis_from_api_file_v2,
            ignore_string="Version",
        )

    def test_cmp_with_ignore_list(
        self,
        gaussian_written_opt_file,
        gaussian_written_opt_file_with_route,
    ):
        assert cmp_with_ignore(
            gaussian_written_opt_file,
            gaussian_written_opt_file_with_route,
            ignore_string=["#", "job"],
        )

    def test_cmp_with_ignore_invalid_type_raises_value_error(
        self, write_tmp_file
    ):
        f1 = write_tmp_file("a.txt", "line1\n")
        f2 = write_tmp_file("b.txt", "line1\n")
        with pytest.raises(ValueError, match="string or a list of strings"):
            cmp_with_ignore(f1, f2, ignore_string=123)

    def test_cmp_with_ignore_detects_real_difference(self, write_tmp_file):
        f1 = write_tmp_file("a.txt", "line1\nline2\n")
        f2 = write_tmp_file("b.txt", "line1\nDIFFERENT\n")
        assert cmp_with_ignore(f1, f2) is False

    def test_get_list_from_string_range(self):
        s1 = "1-3"
        s2 = "1,3"
        s3 = "1,2,3"
        s4 = "1-3,5"
        s5 = "1-3,5-7"
        s6 = "1-3,5-7,10"
        s7 = "1,2,3,5-7,10"
        s8 = "[1-3,28-31,34-41]"
        s9 = "1-3,28-31,34-41"
        assert get_list_from_string_range(s1) == [1, 2, 3]
        assert get_list_from_string_range(s2) == [1, 3]
        assert get_list_from_string_range(s3) == [1, 2, 3]
        assert get_list_from_string_range(s4) == [1, 2, 3, 5]
        assert get_list_from_string_range(s5) == [1, 2, 3, 5, 6, 7]
        assert get_list_from_string_range(s6) == [1, 2, 3, 5, 6, 7, 10]
        assert get_list_from_string_range(s7) == [1, 2, 3, 5, 6, 7, 10]
        assert get_list_from_string_range(s8) == [
            1,
            2,
            3,
            28,
            29,
            30,
            31,
            34,
            35,
            36,
            37,
            38,
            39,
            40,
            41,
        ]
        assert get_list_from_string_range(s9) == [
            1,
            2,
            3,
            28,
            29,
            30,
            31,
            34,
            35,
            36,
            37,
            38,
            39,
            40,
            41,
        ]

    def test_get_indices_from_string(self):
        """Test the conversion of string indices
        to a list of integers; 1-based indices."""
        objects = ["a", "b", "c", "d", "e", "f", "g", "h"]
        s1 = "1:3"  # standard python slicing
        s2 = "1,2,4"
        s3 = "1-3"  # user-defined slicing, 1-3 inclusive
        s4 = "[1-3]"  # user-defined slicing, 1-3 inclusive
        s5 = "2:3"  # standard python slicing
        s6 = "1"  # single string index
        s7 = "-1"  # single python last index
        s8 = "0"  # this will raise an error, as 1-based indices are expected
        assert objects[convert_string_index_from_1_based_to_0_based(s1)] == [
            "a",
            "b",
        ]
        assert [
            objects[i]
            for i in convert_string_index_from_1_based_to_0_based(s2)
        ] == ["a", "b", "d"]
        assert [
            objects[i]
            for i in convert_string_index_from_1_based_to_0_based(s3)
        ] == ["a", "b", "c"]
        assert [
            objects[i]
            for i in convert_string_index_from_1_based_to_0_based(s4)
        ] == ["a", "b", "c"]
        assert objects[convert_string_index_from_1_based_to_0_based(s5)] == [
            "b"
        ]
        assert [objects[convert_string_index_from_1_based_to_0_based(s6)]] == [
            "a"
        ]
        assert [objects[convert_string_index_from_1_based_to_0_based(s7)]] == [
            "h"
        ]
        with pytest.raises(ValueError):
            convert_string_index_from_1_based_to_0_based(s8)

    def test_iterative_compare_list_of_elements(self):
        list1 = [1, 2, 3, 4, 5]
        unique_list1 = iterative_compare(list1)
        assert unique_list1 == list1

        list2 = [1, 2, 3, 4, 5, 1, 2, 3, 4, 5]
        unique_list2 = iterative_compare(list2)
        assert unique_list2 == list1

        list3 = [1, 2, 3, 4, 5, 1, 2, 3, 4, 5, 1, 2, 3, 4, 5]
        unique_list3 = iterative_compare(list3)
        assert unique_list3 == list1

    def test_iterative_compare_list_of_lists(self):
        list1 = [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
        unique_list1 = iterative_compare(list1)
        assert unique_list1 == list1

        list2 = [
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
        ]
        unique_list2 = iterative_compare(list2)
        assert unique_list2 == list1

        list3 = [
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
        ]
        unique_list3 = iterative_compare(list3)
        assert unique_list3 == list1

    def test_iterative_compare_list_of_tuples(self):
        list1 = [(1, 2, 3), (4, 5, 6), (7, 8, 9)]
        unique_list1 = iterative_compare(list1)
        assert unique_list1 == list1

        list2 = [
            (1, 2, 3),
            (4, 5, 6),
            (7, 8, 9),
            (1, 2, 3),
            (4, 5, 6),
            (7, 8, 9),
        ]
        unique_list2 = iterative_compare(list2)
        assert unique_list2 == list1

        list3 = [
            (1, 2, 3),
            (4, 5, 6),
            (7, 8, 9),
            (1, 2, 3),
            (4, 5, 6),
            (7, 8, 9),
            (1, 2, 3),
            (4, 5, 6),
            (7, 8, 9),
        ]
        unique_list3 = iterative_compare(list3)
        assert unique_list3 == list1

    def test_iterative_compare_list_of_string(self):
        list1 = ["a", "b", "c", "d", "e"]
        unique_list1 = iterative_compare(list1)
        assert unique_list1 == list1

        list2 = ["a", "b", "c", "d", "e", "a", "b", "c", "d", "e"]
        unique_list2 = iterative_compare(list2)
        assert unique_list2 == list1

        list3 = [
            "a",
            "b",
            "c",
            "d",
            "e",
            "a",
            "b",
            "c",
            "d",
            "e",
            "a",
            "b",
            "c",
            "d",
            "e",
        ]
        unique_list3 = iterative_compare(list3)
        assert unique_list3 == list1

    def test_iterative_compare_list_of_dicts(self):
        dict1 = {"a": 1, "b": 2, "c": 3}
        dict2 = {"d": 4, "e": 5, "f": 6}
        dict3 = {"g": 7, "h": 8, "i": 9}
        list1 = [dict1, dict2, dict3]
        unique_list1 = iterative_compare(list1)
        assert unique_list1 == list1

        dict4 = {"a": 1, "b": 2, "c": 3}
        dict5 = {"d": 4, "e": 5, "f": 6}
        dict6 = {"g": 7, "h": 8, "i": 9}
        list2 = [dict4, dict5, dict6, dict1, dict2, dict3]
        unique_list2 = iterative_compare(list2)
        assert unique_list2 == list1

        dict7 = {"a": 1, "b": 2, "c": 3}
        dict8 = {"d": 4, "e": 5, "f": 6}
        dict9 = {"g": 7, "h": 8, "i": 9}
        list3 = [dict7, dict8, dict9, dict1, dict2, dict3, dict4, dict5, dict6]
        unique_list3 = iterative_compare(list3)
        assert unique_list3 == list1

        dict11 = {"a": 11, "b": 12, "c": 13}
        dict12 = {"d": 14, "e": 15, "f": 16}
        dict13 = {"g": 17, "h": 18, "i": 19}
        list4 = [dict11, dict12, dict13, dict1, dict2, dict3]
        unique_list4 = iterative_compare(list4)
        assert len(unique_list4) == 6

        list5 = [dict1, dict11]
        unique_list5 = iterative_compare(list5)
        assert len(unique_list5) == 2

        list6 = [dict1, dict11, dict1]
        unique_list6 = iterative_compare(list6)
        assert len(unique_list6) == 2

    def test_get_range_from_list(self):
        s1 = [1, 2, 3, 5, 6, 7]
        range = get_range_from_list(s1)
        assert range == ["1-3", "5-7"]

        s2 = [1, 34, 45, 46, 48, 50]
        range = get_range_from_list(s2)
        assert range == ["1", "34", "45-46", "48", "50"]

        s3 = [28, 45, 60, 89]
        range = get_range_from_list(s3)
        assert range == ["28", "45", "60", "89"]

        s4 = [
            18,
            19,
            20,
            21,
            23,
            25,
            27,
            29,
            30,
            31,
            33,
            35,
            37,
            39,
            41,
            43,
            46,
            47,
            48,
            49,
            51,
            53,
            55,
            57,
            61,
            62,
            63,
            64,
            66,
            68,
            70,
            72,
        ]
        range = get_range_from_list(s4)
        assert range == [
            "18-21",
            "23",
            "25",
            "27",
            "29-31",
            "33",
            "35",
            "37",
            "39",
            "41",
            "43",
            "46-49",
            "51",
            "53",
            "55",
            "57",
            "61-64",
            "66",
            "68",
            "70",
            "72",
        ]


class TestBuildJobsSingleMolecule:
    def test_single_molecule_returns_one_job_not_a_list(self):
        molecule = MagicMock(name="molecule")
        ctx = make_cli_ctx([molecule], None, "mylabel")
        job_cls = MagicMock(name="job_cls")

        result = build_jobs(ctx, job_cls, "settings", True, {})

        job_cls.assert_called_once_with(
            molecule=molecule,
            settings="settings",
            label="mylabel",
            jobrunner=ctx.obj["jobrunner"],
            skip_completed=True,
        )
        assert result is job_cls.return_value

    def test_multiple_molecules_with_no_indices_uses_last_molecule(self):
        mol_a = MagicMock(name="mol_a")
        mol_b = MagicMock(name="mol_b")
        ctx = make_cli_ctx([mol_a, mol_b], None, "mylabel")
        job_cls = MagicMock(name="job_cls")

        result = build_jobs(ctx, job_cls, "settings", False, {})

        job_cls.assert_called_once_with(
            molecule=mol_b,
            settings="settings",
            label="mylabel",
            jobrunner=ctx.obj["jobrunner"],
            skip_completed=False,
        )
        assert result is job_cls.return_value

    def test_extra_kwargs_are_forwarded_to_job_cls(self):
        molecule = MagicMock(name="molecule")
        ctx = make_cli_ctx([molecule], None, "mylabel")
        job_cls = MagicMock(name="job_cls")

        build_jobs(ctx, job_cls, "settings", True, {"gfn_version": "gfn2"})

        job_cls.assert_called_once_with(
            molecule=molecule,
            settings="settings",
            label="mylabel",
            jobrunner=ctx.obj["jobrunner"],
            skip_completed=True,
            gfn_version="gfn2",
        )


class TestBuildJobsMultipleMolecules:
    def test_multiple_molecules_with_indices_returns_list_of_jobs(self):
        mol_a = MagicMock(name="mol_a")
        mol_b = MagicMock(name="mol_b")
        ctx = make_cli_ctx([mol_a, mol_b], [1, 3], "mylabel")
        job_a = MagicMock(name="job_a")
        job_b = MagicMock(name="job_b")
        job_cls = MagicMock(name="job_cls", side_effect=[job_a, job_b])

        result = build_jobs(ctx, job_cls, "settings", True, {})

        assert result == [job_a, job_b]
        assert job_cls.call_count == 2
        job_cls.assert_any_call(
            molecule=mol_a,
            settings="settings",
            label="mylabel_idx1",
            jobrunner=ctx.obj["jobrunner"],
            skip_completed=True,
        )
        job_cls.assert_any_call(
            molecule=mol_b,
            settings="settings",
            label="mylabel_idx3",
            jobrunner=ctx.obj["jobrunner"],
            skip_completed=True,
        )

    def test_multiple_molecules_with_indices_forwards_kwargs_to_each_job(self):
        mol_a = MagicMock(name="mol_a")
        mol_b = MagicMock(name="mol_b")
        ctx = make_cli_ctx([mol_a, mol_b], [0, 1], "mylabel")
        job_cls = MagicMock(name="job_cls")

        build_jobs(ctx, job_cls, "settings", False, {"nprocs": 4})

        for call in job_cls.call_args_list:
            assert call.kwargs["nprocs"] == 4

    def test_indices_shorter_than_molecules_zips_to_shortest(self):
        # zip() stops at the shorter iterable, so a mismatched
        # molecule_indices list silently caps the number of jobs built
        # rather than raising.
        mol_a = MagicMock(name="mol_a")
        mol_b = MagicMock(name="mol_b")
        ctx = make_cli_ctx([mol_a, mol_b], [5], "mylabel")
        job_cls = MagicMock(name="job_cls")

        result = build_jobs(ctx, job_cls, "settings", True, {})

        assert len(result) == 1
        job_cls.assert_called_once_with(
            molecule=mol_a,
            settings="settings",
            label="mylabel_idx5",
            jobrunner=ctx.obj["jobrunner"],
            skip_completed=True,
        )


class TestBuildJobsHooks:
    def test_prepare_molecule_gives_each_job_its_prepared_structure(self):
        mol_a = MagicMock(name="mol_a")
        mol_b = MagicMock(name="mol_b")
        ctx = make_cli_ctx([mol_a, mol_b], [1, 3], "mylabel")
        job_cls = MagicMock(name="job_cls")

        build_jobs(
            ctx,
            job_cls,
            "settings",
            True,
            {},
            prepare_molecule=lambda molecule: ("prepared", molecule),
        )

        assert [c.kwargs["molecule"] for c in job_cls.call_args_list] == [
            ("prepared", mol_a),
            ("prepared", mol_b),
        ]

    def test_prepare_molecule_applies_to_a_single_structure(self):
        molecule = MagicMock(name="molecule")
        ctx = make_cli_ctx([molecule], None, "mylabel")
        job_cls = MagicMock(name="job_cls")

        build_jobs(
            ctx,
            job_cls,
            "settings",
            True,
            {},
            prepare_molecule=lambda m: ("prepared", m),
        )

        assert job_cls.call_args.kwargs["molecule"] == ("prepared", molecule)

    def test_jobs_and_batch_are_named_from_the_finalized_label(self):
        ctx = make_cli_ctx(
            [MagicMock(), MagicMock()],
            [1, 3],
            JobLabel(base="mols", subcommand="sp"),
            info_name="sp",
        )
        job_cls = MagicMock(
            name="job_cls",
            side_effect=lambda **kwargs: MagicMock(label=kwargs["label"]),
        )
        batch_cls = MagicMock(name="batch_cls")

        build_jobs(
            ctx,
            job_cls,
            "settings",
            True,
            {},
            batch_cls=batch_cls,
            finalize_label=lambda label: label.qualified("gas_phase"),
        )

        batch_kwargs = batch_cls.call_args.kwargs
        assert [job.label for job in batch_kwargs["jobs"]] == [
            "mols_idx1_sp_gas_phase",
            "mols_idx3_sp_gas_phase",
        ]
        # Gas-phase and solvated batches from one file need distinct names.
        assert batch_kwargs["label"] == "mols_sp_gas_phase_batch"
        # Each task keeps the label options; -i <N> rebuilds its label.
        assert all(
            "label" not in job.batch_entry for job in batch_kwargs["jobs"]
        )

    def test_jobrunner_is_optional(self):
        # `run` and `sub` attach the runner to the returned job afterwards.
        ctx = make_cli_ctx([MagicMock(name="molecule")], None, "mylabel")
        del ctx.obj["jobrunner"]
        job_cls = MagicMock(name="job_cls")

        build_jobs(ctx, job_cls, "settings", True, {})

        assert job_cls.call_args.kwargs["jobrunner"] is None


class TestFreezeAtomsOnCopy:
    def test_freezes_listed_atoms_on_a_copy(self):
        molecule = make_formaldehyde_molecule()

        prepared = freeze_atoms_on_copy("1,3")(molecule)

        assert prepared is not molecule
        assert list(prepared.frozen_atoms) == [-1, 0, -1, 0]
        # The selected structure may be shared, so it stays unfrozen.
        assert molecule.frozen_atoms is None

    def test_without_atoms_gives_an_unfrozen_copy(self):
        molecule = make_formaldehyde_molecule()

        prepared = freeze_atoms_on_copy(None)(molecule)

        assert prepared is not molecule
        assert prepared.frozen_atoms is None

    def test_mask_matches_each_structure_size(self):
        prepare_molecule = freeze_atoms_on_copy("1-2")
        hydrogen = Molecule(
            symbols=["H", "H"], positions=np.array([[0.0] * 3, [0.74, 0, 0]])
        )

        assert list(
            prepare_molecule(make_formaldehyde_molecule()).frozen_atoms
        ) == [-1, -1, 0, 0]
        assert list(prepare_molecule(hydrogen).frozen_atoms) == [-1, -1]


class TestGetListFromStringRange:
    def test_get_list_from_string_range(self):
        s1 = "[1-3,28-31,34-41]"
        s1_list = get_list_from_string_range(string_of_range=s1)
        assert s1_list == [
            1,
            2,
            3,
            28,
            29,
            30,
            31,
            34,
            35,
            36,
            37,
            38,
            39,
            40,
            41,
        ]

        s2 = "1-3,28-31,34-41"
        s2_list = get_list_from_string_range(string_of_range=s2)
        assert s2_list == [
            1,
            2,
            3,
            28,
            29,
            30,
            31,
            34,
            35,
            36,
            37,
            38,
            39,
            40,
            41,
        ]

        s3 = "1,3,33,37,42,43,44,45"
        s3_list = get_list_from_string_range(string_of_range=s3)
        assert s3_list == [1, 3, 33, 37, 42, 43, 44, 45]

    def test_get_list_from_string(self):
        s1 = "1:9"
        s1_list = str_indices_range_to_list(str_indices=s1)
        assert s1_list == [1, 2, 3, 4, 5, 6, 7, 8]

        s2 = "1,2,4"
        s2_list = str_indices_range_to_list(str_indices=s2)
        assert s2_list == [1, 2, 4]

        s3 = "1-9"
        s3_list = str_indices_range_to_list(str_indices=s3)
        assert s3_list == [1, 2, 3, 4, 5, 6, 7, 8, 9]

        s4 = "[1-9]"
        s4_list = str_indices_range_to_list(str_indices=s4)
        assert s4_list == [1, 2, 3, 4, 5, 6, 7, 8, 9]

        s6 = "2:3"
        s6_list = str_indices_range_to_list(str_indices=s6)
        assert s6_list == [2]

    def test_comma_separated_list_with_a_range_part(self):
        assert str_indices_range_to_list("1-3,7") == [1, 2, 3, 7]

    def test_comma_separated_list_skips_empty_parts(self):
        assert str_indices_range_to_list("1,,3") == [1, 3]

    def test_bare_colon_returns_empty_list(self):
        assert str_indices_range_to_list(":") == []

    def test_open_ended_slice_returns_empty_list(self):
        assert str_indices_range_to_list("5:") == []

    def test_single_negative_index(self):
        assert str_indices_range_to_list("-1") == [-1]

    def test_comma_separated_negative_index(self):
        assert str_indices_range_to_list("1,-1") == [1, -1]

    def test_empty_string_returns_empty_list(self):
        """No comma, no colon, no hyphen -- falls into the "single
        index" branch, but the "if str_indices:" guard is False for
        an empty string, so nothing is appended."""
        assert str_indices_range_to_list("") == []

    def test_simple_range(self):
        """Test simple range string."""
        result = get_list_from_string_range("1-3")
        assert result == [1, 2, 3]

    def test_comma_separated(self):
        """Test comma-separated values."""
        result = get_list_from_string_range("1,3,5")
        assert result == [1, 3, 5]

    def test_mixed_range_and_values(self):
        """Test mixed ranges and values."""
        result = get_list_from_string_range("1-3,5,7-9")
        assert result == [1, 2, 3, 5, 7, 8, 9]

    def test_with_brackets(self):
        """Test range with brackets."""
        result = get_list_from_string_range("[1-3,5]")
        assert result == [1, 2, 3, 5]

    def test_colon_and_whitespace(self):
        """Test documented colon-range and space-separated form."""
        result = get_list_from_string_range("1:15 20")
        assert result == list(range(1, 16)) + [20]

    def test_unicode_en_dash(self):
        """Test typographic en-dash ranges copied from documents."""
        result = get_list_from_string_range("397–469")
        assert result == list(range(397, 470))

    def test_unicode_em_dash_and_spaced_hyphen(self):
        """Em-dash and spaced hyphens normalize to hyphen ranges."""
        assert get_list_from_string_range("1—3") == [1, 2, 3]
        assert get_list_from_string_range("1 - 3") == [1, 2, 3]
        assert get_list_from_string_range("1−3") == [1, 2, 3]

    def test_empty_string_raises(self):
        """Empty string should raise a clear ValueError."""
        with pytest.raises(ValueError, match="empty string"):
            get_list_from_string_range("")

    def test_invalid_token_raises(self):
        """Non-numeric tokens should raise a clear ValueError."""
        with pytest.raises(ValueError, match="Invalid atom index token"):
            get_list_from_string_range("1-3,abc")

    @pytest.mark.parametrize("value", ["0", "-1", "3-1", "5:2"])
    def test_invalid_atom_indices_raise(self, value):
        """Zero, negative, and reversed ranges are rejected."""
        with pytest.raises(ValueError, match="Invalid atom index token"):
            get_list_from_string_range(value)

    def test_none_raises(self):
        """None input should raise a clear ValueError."""
        with pytest.raises(ValueError, match="None"):
            get_list_from_string_range(None)

    def test_non_string_raises(self):
        """Non-string input should raise TypeError."""
        with pytest.raises(TypeError, match="Expected a string"):
            get_list_from_string_range(123)

    def test_empty_tokens_and_empty_result(self):
        """Blank tokens are skipped; all-blank token strings raise."""
        assert get_list_from_string_range("1,,3") == [1, 3]
        with pytest.raises(ValueError, match="Could not parse atom indices"):
            get_list_from_string_range(",,")


class TestSdf2Molecule:
    _sdf_lines = [
        "",
        "  Some header",
        "",
        "  2  1  0  0  0  0  0  0  0  0999 V2000",
        "    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0",
        "    0.0000    0.0000    0.9600 H   0  0  0  0  0  0  0  0  0  0  0  0",
        "M  END",
    ]

    def test_accepts_list_of_lines(self):
        molecule = sdf2molecule(self._sdf_lines)
        assert molecule.chemical_symbols == ["O", "H"]
        assert molecule.positions[1][2] == pytest.approx(0.96)

    def test_accepts_newline_joined_string(self):
        molecule = sdf2molecule("\n".join(self._sdf_lines))
        assert molecule.chemical_symbols == ["O", "H"]

    def test_invalid_type_crashes_with_unboundlocalerror(self):
        """Documents BUGS_FOUND.md #50: neither the list nor str branch
        matches, so line_elements is never assigned."""
        with pytest.raises(UnboundLocalError):
            sdf2molecule(12345)


class TestPruneListOfElements:
    def test_returns_only_elements_present_in_molecule(self):
        from types import SimpleNamespace

        molecule = SimpleNamespace(chemical_symbols=["Pd", "C", "H"])
        assert prune_list_of_elements(["Pd", "Ag", "Au"], molecule) == ["Pd"]

    def test_returns_empty_when_no_overlap(self):
        from types import SimpleNamespace

        molecule = SimpleNamespace(chemical_symbols=["C", "H"])
        assert prune_list_of_elements(["Pd", "Ag"], molecule) == []


class TestCheckChargeAndMultiplicity:
    def test_passes_when_both_set(self):
        from types import SimpleNamespace

        check_charge_and_multiplicity(
            SimpleNamespace(charge=0, multiplicity=1)
        )

    def test_raises_when_charge_missing(self):
        from types import SimpleNamespace

        with pytest.raises(ValueError, match="must be set"):
            check_charge_and_multiplicity(
                SimpleNamespace(charge=None, multiplicity=1)
            )

    def test_raises_when_multiplicity_missing(self):
        from types import SimpleNamespace

        with pytest.raises(ValueError, match="must be set"):
            check_charge_and_multiplicity(
                SimpleNamespace(charge=0, multiplicity=None)
            )

    def test_raises_when_missing(self):
        with pytest.raises(ValueError, match="Charge and multiplicity"):
            check_charge_and_multiplicity(
                SimpleNamespace(charge=None, multiplicity=1)
            )


class TestString2Index1Based:
    def test_single_integer(self):
        assert string2index_1based("1") == 0  # 1-based -> 0-based
        assert string2index_1based("5") == 4  # 1-based -> 0-based
        assert string2index_1based("10") == 9  # 1-based -> 0-based

    def test_slice(self):
        result = string2index_1based("1:5")
        assert isinstance(result, slice)
        list1 = list(range(5))
        assert list1[result] == [0, 1, 2, 3]
        assert result.start == 0  # 1-based start -> 0-based
        assert result.stop == 4  # 1-based stop remains same
        assert result.step is None

        result = string2index_1based("3:10")
        assert isinstance(result, slice)
        assert result.start == 2  # 1-based start -> 0-based
        assert result.stop == 9
        assert result.step is None

    def test_slice_with_step(self):
        result = string2index_1based("1:10:2")
        assert isinstance(result, slice)
        assert result.start == 0  # 1-based -> 0-based
        assert result.stop == 9
        assert result.step == 2

        result = string2index_1based("2:8:3")
        assert isinstance(result, slice)
        assert result.start == 1  # 1-based -> 0-based
        assert result.stop == 7
        assert result.step == 3

    def test_open_ended_slice(self):
        result = string2index_1based("5:")
        assert isinstance(result, slice)
        assert result.start == 4  # 1-based -> 0-based
        assert result.stop is None
        assert result.step is None

        result = string2index_1based(":5")
        assert isinstance(result, slice)
        assert result.start is None
        assert result.stop == 4  # 1-based stop remains same
        assert result.step is None

        result = string2index_1based(":")
        assert isinstance(result, slice)
        assert result.start is None
        assert result.stop is None
        assert result.step is None

    def test_invalid_inputs(self):
        # Invalid integer
        with pytest.raises(ValueError):
            string2index_1based("invalid")

        # Slice with non-integer values
        with pytest.raises(ValueError):
            string2index_1based("a:b")

        # Mixed invalid formats
        with pytest.raises(ValueError):
            string2index_1based("1:x:2")

    def test_negative_index_returned_as_is(self):
        # negative indices are already 0-based-compatible from the end
        assert string2index_1based("-1") == -1
        assert string2index_1based("-3") == -3

    def test_non_integer_numeric_string_returned_as_is(self):
        """A unicode numeral that isnumeric() accepts but int() can't
        parse (e.g. superscript two) falls back to being returned
        unconverted rather than raising."""
        assert string2index_1based("²") == "²"

    def test_zero_start_slice_left_unadjusted(self):
        """A slice starting at 0 isn't shifted to 0-based (0 is not >
        0), unlike a plain "0" index which would raise via
        adjust_to_0based."""
        result = string2index_1based("0:5")
        assert isinstance(result, slice)
        assert result.start == 0
        assert result.stop == 4

    def test_zero_index_converts_to_negative_one(self):
        """Test that zero index converts to -1 (0-1=-1)."""
        # The function converts 0 to -1 (0-based conversion)
        result = string2index_1based("0")
        assert result == -1


class TestParseIndexSpecification:
    """Tests for the new unified parse_index_specification function."""

    def test_ase_style_single_indices(self):
        """Test ASE-style single index specifications."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1") == 0
        assert parse_index_specification("5") == 4
        assert parse_index_specification("-1") == -1
        assert parse_index_specification("-2") == -2

    def test_ase_style_slices(self):
        """Test ASE-style slice specifications."""
        from chemsmart.utils.utils import parse_index_specification

        # Basic slices
        result = parse_index_specification("1:5")
        assert isinstance(result, slice)
        assert result == slice(0, 4)

        # All items
        result = parse_index_specification(":")
        assert isinstance(result, slice)
        assert result == slice(None, None)

        # Open-ended slices
        result = parse_index_specification("5:")
        assert result == slice(4, None)

        result = parse_index_specification(":5")
        assert result == slice(None, 4)

        # With step
        result = parse_index_specification("::2")
        assert result == slice(None, None, 2)

        result = parse_index_specification("1:10:2")
        assert result == slice(0, 9, 2)

    def test_free_format_comma_separated(self):
        """Test free-format comma-separated specifications."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1,3,5") == [0, 2, 4]
        assert parse_index_specification("1,2,4") == [0, 1, 3]

    def test_free_format_with_negative_indices(self):
        """Test free-format with negative indices."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1,-1") == [0, -1]
        assert parse_index_specification("1,3,-1") == [0, 2, -1]
        assert parse_index_specification("2,-2") == [1, -2]
        assert parse_index_specification("-1,-2") == [-1, -2]

    def test_free_format_hyphen_ranges(self):
        """Test free-format hyphen-based range specifications."""
        from chemsmart.utils.utils import parse_index_specification

        # Simple range (inclusive)
        assert parse_index_specification("1-5") == [0, 1, 2, 3, 4]
        assert parse_index_specification("2-4") == [1, 2, 3]

        # Range with brackets
        assert parse_index_specification("[1-5]") == [0, 1, 2, 3, 4]

    def test_free_format_mixed(self):
        """Test free-format mixed specifications."""
        from chemsmart.utils.utils import parse_index_specification

        # Mix of ranges and individual indices
        assert parse_index_specification("1-3,5") == [0, 1, 2, 4]
        assert parse_index_specification("1-3,5,7-9") == [0, 1, 2, 4, 6, 7, 8]

        # Mix with negative indices
        assert parse_index_specification("1-2,-1") == [0, 1, -1]
        assert parse_index_specification("1,3-5,-1") == [0, 2, 3, 4, -1]

    def test_invalid_inputs(self):
        """Test that invalid inputs raise ValueError."""
        from chemsmart.utils.utils import parse_index_specification

        # Index 0 is not allowed (1-based indexing)
        with pytest.raises(ValueError):
            parse_index_specification("0")

        with pytest.raises(ValueError):
            parse_index_specification("1,0,3")

    def test_with_actual_lists(self):
        """Test parse_index_specification with actual list indexing."""
        from chemsmart.utils.utils import parse_index_specification

        objects = ["a", "b", "c", "d", "e", "f", "g", "h"]

        # Single index
        idx = parse_index_specification("1")
        assert objects[idx] == "a"

        # Negative index
        idx = parse_index_specification("-1")
        assert objects[idx] == "h"

        # Slice
        idx = parse_index_specification("1:4")
        assert objects[idx] == ["a", "b", "c"]

        idx = parse_index_specification("1:7:2")
        assert objects[idx] == ["a", "c", "e"]

        idx = parse_index_specification("1:8:2")
        assert objects[idx] == ["a", "c", "e", "g"]

        idx = parse_index_specification("::2")
        assert objects[idx] == ["a", "c", "e", "g"]

        # All
        idx = parse_index_specification(":")
        assert objects[idx] == objects

        # Comma-separated
        idx = parse_index_specification("1,3,5")
        assert [objects[i] for i in idx] == ["a", "c", "e"]

        # Range
        idx = parse_index_specification("1-3")
        assert [objects[i] for i in idx] == ["a", "b", "c"]

        # Mixed with negative
        idx = parse_index_specification("1,-1")
        assert [objects[i] for i in idx] == ["a", "h"]

        idx = parse_index_specification("1,3,-1")
        assert [objects[i] for i in idx] == ["a", "c", "h"]

    def test_duplicate_detection_enabled(self):
        """Test duplicate detection when allow_duplicates=False."""
        from chemsmart.utils.utils import parse_index_specification

        # Test explicit duplicates should fail
        with pytest.raises(ValueError, match="Index overlap detected"):
            parse_index_specification(
                "5,-1", total_count=5, allow_duplicates=False
            )

    def test_boundary_checking_enabled(self):
        """Test boundary checking when allow_out_of_range=False."""
        from chemsmart.utils.utils import parse_index_specification

        # Test out of range should fail (10
        # structures, index 11 is out of range)
        with pytest.raises(
            ValueError, match="Index 11 is out of range.*10 structures"
        ):
            parse_index_specification(
                "11", total_count=10, allow_out_of_range=False
            )

        # Test negative out of range should fail (-11 with 10 structures)
        with pytest.raises(
            ValueError,
            match="Negative index -11 is out of range.*10 structures",
        ):
            parse_index_specification(
                "-11", total_count=10, allow_out_of_range=False
            )

        # Test range extending beyond bounds (8-11 with 10 structures)
        with pytest.raises(
            ValueError, match="Index 11 is out of range.*10 structures"
        ):
            parse_index_specification(
                "8-11", total_count=10, allow_out_of_range=False
            )

    def test_parse_index_duplicate_detection_disabled(self):
        """Test duplicate detection when allow_duplicates=False."""
        from chemsmart.utils.utils import parse_index_specification

        # Test explicit duplicates should fail
        with pytest.raises(ValueError, match="Index overlap detected"):
            parse_index_specification(
                "1,4,-2", total_count=5, allow_duplicates=False
            )

        # Test negative and positive indices pointing to same structure
        with pytest.raises(ValueError, match="Index overlap detected"):
            parse_index_specification(
                "1,-5", total_count=5, allow_duplicates=False
            )

    def test_parse_index_duplicate_detection_enabled(self):
        """Test duplicate detection when allow_duplicates=True."""
        from chemsmart.utils.utils import parse_index_specification

        # Test duplicates are allowed - should return all indices normalized
        result = parse_index_specification(
            "1,4,-2", total_count=5, allow_duplicates=True
        )
        # After normalization: [1-1=0, 4-1=3, 5+(-2)=3]
        assert result == [0, 3, 3]

        # Test negative and positive indices
        # pointing to same structure are allowed
        result = parse_index_specification(
            "1,-5", total_count=5, allow_duplicates=True
        )
        # After normalization: [1-1=0, 5+(-5)=0]
        assert result == [0, 0]

    def test_non_string_input_raises_value_error(self):
        from chemsmart.utils.utils import parse_index_specification

        with pytest.raises(ValueError, match="must be a string"):
            parse_index_specification(1)

    def test_comma_list_skips_empty_parts(self):
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1,,3") == [0, 2]

    def test_comma_list_range_part_with_zero_raises(self):
        from chemsmart.utils.utils import parse_index_specification

        with pytest.raises(ValueError, match="cannot be 0"):
            parse_index_specification("1,0-5")

    def test_comma_list_range_part_mixed_sign(self):
        """A range part like "1--1" (1 to -1) inside a comma list
        appends the start and end separately rather than expanding a
        range, since one side is negative."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1,1--1") == [0, 0, -1]

    def test_comma_list_invalid_range_format_reraised(self):
        from chemsmart.utils.utils import parse_index_specification

        with pytest.raises(ValueError, match="Invalid range format: 1-abc"):
            parse_index_specification("1,1-abc")

    def test_comma_list_with_total_count_and_boundary_disabled(self):
        """total_count set with allow_out_of_range=False and every
        index actually in range skips the filter step but still
        normalizes negative indices."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification(
            "1,3", total_count=5, allow_out_of_range=False
        ) == [0, 2]

    def test_hyphen_range_with_total_count_and_boundary_disabled(self):
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification(
            "1-3", total_count=5, allow_out_of_range=False
        ) == [0, 1, 2]

    def test_hyphen_range_start_zero_raises(self):
        from chemsmart.utils.utils import parse_index_specification

        with pytest.raises(ValueError, match="cannot be 0"):
            parse_index_specification("0-5")

    def test_hyphen_range_end_zero_raises(self):
        from chemsmart.utils.utils import parse_index_specification

        with pytest.raises(ValueError, match="cannot be 0"):
            parse_index_specification("1-0")

    def test_standalone_hyphen_range_mixed_sign_without_total_count(self):
        """ "1--2" (1 to -2), with no commas, exercises the standalone
        hyphen-range branch's mixed positive/negative sub-case
        directly rather than via the comma-list parser."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1--2") == [0, -2]

    def test_standalone_hyphen_range_mixed_sign_with_total_count(self):
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("1--2", total_count=5) == [0, 3]

    def test_standalone_hyphen_range_mixed_sign_boundary_disabled(self):
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification(
            "1--2", total_count=5, allow_out_of_range=False
        ) == [0, 3]

    def test_single_index_with_total_count_normalizes(self):
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification("3", total_count=5) == 2

    def test_hyphen_range_fully_out_of_range_raises_even_when_allowed(self):
        """allow_out_of_range=True filters *some* out-of-range indices,
        but if every index in the range is out of bounds there is
        nothing left, so this still raises."""
        from chemsmart.utils.utils import parse_index_specification

        with pytest.raises(ValueError, match="out of range"):
            parse_index_specification(
                "100-101", total_count=10, allow_out_of_range=True
            )

    def test_parse_index_boundary_detection_disabled(self):
        """Test boundary detection when allow_out_of_range=False."""
        from chemsmart.utils.utils import parse_index_specification

        # Test out-of-range positive index should fail
        with pytest.raises(ValueError, match="out of range"):
            parse_index_specification(
                "8", total_count=5, allow_out_of_range=False
            )

        # Test out-of-range negative index should fail
        with pytest.raises(ValueError, match="out of range"):
            parse_index_specification(
                "-6", total_count=5, allow_out_of_range=False
            )

        # Test range with out-of-bounds indices should fail
        with pytest.raises(ValueError, match="out of range"):
            parse_index_specification(
                "3-8", total_count=5, allow_out_of_range=False
            )

    def test_parse_index_boundary_detection_enabled(self):
        """Test boundary detection when allow_out_of_range=True."""
        from chemsmart.utils.utils import parse_index_specification

        # Test out-of-range indices are filtered out, valid ones remain
        result = parse_index_specification(
            "3,8,2", total_count=5, allow_out_of_range=True
        )
        assert result == [
            2,
            1,
        ]  # Only indices 3 and 2 (0-based: 2, 1) are valid, 8 is filtered

        # Test all out-of-range should raise error
        with pytest.raises(
            ValueError, match="All specified indices are out of range"
        ):
            parse_index_specification(
                "8,9,10", total_count=5, allow_out_of_range=True
            )

    def test_duplicate_check_passes_when_no_duplicates_present(self):
        """allow_duplicates=False with a genuinely duplicate-free list
        should not raise -- exercises the "no duplicates found" arm of
        the duplicate-detection block."""
        from chemsmart.utils.utils import parse_index_specification

        assert parse_index_specification(
            "1,3", total_count=5, allow_duplicates=False
        ) == [0, 2]


class TestIndexValidationHelpers:
    """Direct coverage for the private index-validation helpers behind
    parse_index_specification: _validate_parsed_indices,
    _filter_out_of_range_indices, _is_index_in_bounds,
    _normalize_negative_indices, and _validate_single_index_bounds.
    Some branches (e.g. the single-int path of
    _filter_out_of_range_indices) are never reached through the public
    parse_index_specification API, which always calls it with a list,
    so they're exercised directly here."""

    def test_validate_parsed_indices_int_branch_skips_when_allowed(self):
        from chemsmart.utils.utils import _validate_parsed_indices

        # allow_out_of_range=True means the int branch's bounds check
        # is never invoked, regardless of whether idx is in range
        _validate_parsed_indices(999, 5, True, True)

    def test_validate_parsed_indices_non_list_non_int_is_noop(self):
        """Neither the list nor the int branch matches (e.g. a slice),
        so validation is a no-op -- slices are handled gracefully by
        Python itself, per the function's own comment."""
        from chemsmart.utils.utils import _validate_parsed_indices

        assert _validate_parsed_indices(slice(1, 2), 5, True, False) is None

    def test_validate_parsed_indices_int_branch_raises_when_disallowed(self):
        from chemsmart.utils.utils import _validate_parsed_indices

        with pytest.raises(ValueError, match="out of range"):
            _validate_parsed_indices(999, 5, True, False)

    def test_filter_out_of_range_indices_single_index_in_bounds(self):
        from chemsmart.utils.utils import _filter_out_of_range_indices

        assert _filter_out_of_range_indices(2, 5) == 2

    def test_filter_out_of_range_indices_single_index_out_of_bounds(self):
        from chemsmart.utils.utils import _filter_out_of_range_indices

        with pytest.raises(ValueError, match="Index is out of range"):
            _filter_out_of_range_indices(10, 5)

    def test_is_index_in_bounds_non_int_always_valid(self):
        from chemsmart.utils.utils import _is_index_in_bounds

        assert _is_index_in_bounds(slice(1, 2), 5) is True
        assert _is_index_in_bounds("not-an-int", 5) is True

    def test_normalize_negative_indices_single_int(self):
        from chemsmart.utils.utils import _normalize_negative_indices

        assert _normalize_negative_indices(-1, 5) == 4
        assert _normalize_negative_indices(2, 5) == 2

    def test_normalize_negative_indices_slice_passthrough(self):
        from chemsmart.utils.utils import _normalize_negative_indices

        s = slice(1, 2)
        assert _normalize_negative_indices(s, 5) is s

    def test_validate_single_index_bounds_non_int_is_noop(self):
        from chemsmart.utils.utils import _validate_single_index_bounds

        # Should not raise for a non-int value
        assert _validate_single_index_bounds("not-an-int", 5) is None


class TestIOUtilities:
    def test_clean_duplicate_structure(self):
        orientations = [
            np.array([1, 2, 3]),
            np.array([4, 5, 6]),
            np.array([4, 5, 6]),
        ]
        clean_duplicate_structure(orientations)
        assert len(orientations) == 2  # Should remove the duplicate

    def test_create_molecule_list(self):
        orientations = [np.array([[0, 0, 0]]), np.array([[1, 1, 1]])]
        orientations_pbc = [None, None]
        energies = [1.0, 2.0]
        forces = [[np.array([0, 0, 0])], [np.array([0, 0, 0])]]
        symbols = ["H"]
        charge = 0
        multiplicity = 1
        frozen_atoms = None
        pbc_conditions = [False]
        molecules = create_molecule_list(
            orientations,
            orientations_pbc,
            energies,
            forces,
            symbols,
            charge,
            multiplicity,
            frozen_atoms,
            pbc_conditions,
        )

        assert len(molecules) == 2
        assert isinstance(molecules[0], Molecule)
        assert isinstance(molecules[1], Molecule)
        assert molecules[0].energy == 1.0
        assert molecules[1].energy == 2.0

    @pytest.mark.parametrize(
        "line,allow_sign,expected",
        [
            ("0", True, True),
            ("1 2 3", True, True),
            ("+1 -2 +003 0", True, True),
            ("   10    20   30   ", True, True),
            ("+0 -0 0", True, True),
            ("+1 -2", False, False),  # signs not allowed
            ("1 2 3", False, True),
            ("001 0002 3", False, True),
            ("", True, False),  # empty
            ("   ", True, False),  # whitespace only
            ("1.0 2 3", True, False),  # float present
            ("1e3 2 3", True, False),  # scientific notation is not int()
            ("1 two 3", True, False),  # non-numeric
        ],
    )
    def test_line_of_all_integers(self, line, allow_sign, expected):
        assert line_of_all_integers(line, allow_sign=allow_sign) is expected

    @pytest.mark.parametrize(
        "line,expected",
        [
            # Valid: first token int; remaining are
            # proper floats (decimal or exponent)
            ("3 1.0 -2.3 4e-2", True),
            ("0 .5 5. 5.0 -0.3E+2", True),
            ("-1 +.3 -0.5e2", True),
            ("+4  .7", True),
            # Invalid: remaining tokens are plain integers (assuming
            # your float pattern requires decimal/exponent)
            ("3 1 2 3", False),
            # Invalid: not enough floats (only an
            # integer). Recommended behavior = False.
            ("+4", False),
            ("7   ", False),
            # Invalid: bad first token or malformed floats
            ("3.0 1.0 2.0", False),  # first token is not an integer
            ("x 1.0 2.0", False),  # first token non-numeric
            ("2 1.0 nope", False),  # invalid float token
            ("2 1.0 2.0e", False),  # malformed exponent
            # Whitespace / empty
            ("   ", False),
            ("", False),
        ],
    )
    def test_line_of_integer_followed_by_floats(self, line, expected):
        assert line_of_integer_followed_by_floats(line) is expected

    def test_header_like_then_data_like(self):
        # Typical ORCA header/data pattern
        header = "0 1 2 3 4 5"
        data = "0   0.123   -0.456   7.89   1e-2   .3"
        assert line_of_all_integers(header) is True
        assert line_of_integer_followed_by_floats(data) is True

    def test_trailing_and_leading_spaces(self):
        assert line_of_all_integers("   1   2   3   ") is True
        assert (
            line_of_integer_followed_by_floats("   5    1.0   2e0   .3   ")
            is True
        )

    def test_reject_plain_ints_as_floats(self):
        # Ensures your float regex isn't too permissive
        assert line_of_integer_followed_by_floats("2 3") is False
        assert (
            line_of_integer_followed_by_floats("2 3.") is True
        )  # decimal present
        assert (
            line_of_integer_followed_by_floats("2 3e0") is True
        )  # exponent present

    def test_clean_label(self):
        # spaces -> "_"
        assert clean_label("label with space") == "label_with_space"

        # commas -> "_"
        assert clean_label("label,with,comma") == "label_with_comma"

        # periods and parentheses -> "_"
        assert clean_label("Fig. 1(a)") == "Fig_1_a"

        # apostrophe -> "_prime_"
        assert clean_label("O'Hara") == "O_prime_Hara"

        # asterisk -> "_star_"
        assert clean_label("label*") == "label_star"

        # combination of several special characters
        assert (
            clean_label("O'Hara* test, v1.0") == "O_prime_Hara_star_test_v1_0"
        )

        # --- edge cases around underscore collapsing/stripping ---
        # 1) Empty string input
        assert clean_label("") == ""

        # 2) String with only special characters
        # "***" -> "_star__star__star_" -> collapse + strip -> "star_star_star"
        assert clean_label("***") == "star_star_star"

        # 3) Leading/trailing underscores after conversion
        # "*label*" -> "_star_label_star_" ->
        # collapse + strip -> "star_label_star"
        assert clean_label("*label*") == "star_label_star"

        # 4) Multiple consecutive special characters
        # "label...test" -> "label___test" -> collapse -> "label_test"
        assert clean_label("label...test") == "label_test"

    @pytest.mark.parametrize(
        "input_str, expected",
        [
            ("1-10", "id 1-10"),
            ("11", "id 11"),
            ("1-10,11", "id 1-10 or id 11"),
            ("1-10,11,14,19-30", "id 1-10 or id 11 or id 14 or id 19-30"),
        ],
    )
    def test_basic_conversion(self, input_str, expected):
        assert (
            convert_string_indices_to_pymol_id_indices(input_str) == expected
        )

    def test_conversion_strips_whitespace(self):
        input_str = " 1-10,  11 ,14 ,  19-30  "
        expected = "id 1-10 or id 11 or id 14 or id 19-30"
        assert (
            convert_string_indices_to_pymol_id_indices(input_str) == expected
        )

    def test_trailing_comma_is_ignored(self):
        input_str = "1-10,"
        expected = "id 1-10"
        assert (
            convert_string_indices_to_pymol_id_indices(input_str) == expected
        )

    @pytest.mark.parametrize("bad_input", ["", "   ", ",,,", ",  ,"])
    def test_raises_value_error_on_empty_or_invalid_input(self, bad_input):
        with pytest.raises(ValueError):
            convert_string_indices_to_pymol_id_indices(bad_input)


class TestNaturallySorted:
    def test_empty_list(self):
        """Test sorting an empty list."""
        assert naturally_sorted([]) == []

    def test_single_item(self):
        """Test sorting a list with one item."""
        assert naturally_sorted(["item1"]) == ["item1"]

    def test_numeric_order(self):
        """Test sorting strings with numbers in natural order."""
        input_list = ["z10", "z2", "z1"]
        expected = ["z1", "z2", "z10"]
        assert naturally_sorted(input_list) == expected

    def test_mixed_case(self):
        """Test sorting with mixed case letters."""
        input_list = ["Z1", "z2", "Z10", "z1"]
        expected = ["Z1", "z1", "z2", "Z10"]
        assert naturally_sorted(input_list) == expected

    def test_alphanumeric(self):
        """Test sorting alphanumeric strings."""
        input_list = ["a11", "a1", "b2", "b10"]
        expected = ["a1", "a11", "b2", "b10"]
        assert naturally_sorted(input_list) == expected

    def test_file_names(self):
        """Test sorting typical file names."""
        input_list = ["file10.txt", "file2.txt", "file1.txt"]
        expected = ["file1.txt", "file2.txt", "file10.txt"]
        assert naturally_sorted(input_list) == expected

    def test_special_characters(self):
        """Test sorting with special characters."""
        input_list = ["item-2", "item_10", "item_1"]
        expected = ["item-2", "item_1", "item_10"]
        assert naturally_sorted(input_list) == expected

    def test_mixed_types(self):
        """Test sorting with mixed formats
        (numbers, letters, and empty strings)."""
        input_list = ["100", "2", "abc", "", "Z", "z1"]
        expected = ["", "2", "100", "abc", "Z", "z1"]
        assert naturally_sorted(input_list) == expected

    def test_large_numbers(self):
        """Test sorting with large numbers."""
        input_list = ["item1000", "item999", "item10000"]
        expected = ["item999", "item1000", "item10000"]
        assert naturally_sorted(input_list) == expected

    def test_no_numbers(self):
        """Test sorting strings without numbers."""
        input_list = ["zebra", "Apple", "banana"]
        expected = ["Apple", "banana", "zebra"]
        assert naturally_sorted(input_list) == expected


class TestRunCommand:
    """Tests for the run_command utility function."""

    def test_list_command_success(self, mock_popen):
        """Test running a command provided as
        a list with successful execution."""
        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ("dir contents\n", "")
        mock_process.returncode = 0

        result = run_command(["ls", "-l"])
        assert result == "dir contents"
        mock_popen.assert_called_once_with(
            ["ls", "-l"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

    def test_string_command_success(self, mock_popen):
        """Test running a command provided as
        a string with successful execution."""
        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ("dir contents\n", "")
        mock_process.returncode = 0

        result = run_command("ls -l")
        assert result == "dir contents"
        mock_popen.assert_called_once_with(
            ["ls", "-l"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

    def test_string_command_with_quotes(self, mock_popen):
        """Test running a string command with quoted arguments."""
        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ("committed\n", "")
        mock_process.returncode = 0

        result = run_command("git commit -m 'initial commit'")
        assert result == "committed"
        mock_popen.assert_called_once_with(
            ["git", "commit", "-m", "initial commit"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

    def test_command_failure(self, mock_popen, capture_log):
        """Test running a command that fails with non-zero return code."""
        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ("", "command not found")
        mock_process.returncode = 1

        result = run_command(["invalid_cmd"])
        assert result is None
        assert (
            "Error running ['invalid_cmd']: command not found"
            in capture_log.text
        )

    def test_command_exception(self, mock_popen, capture_log):
        """Test handling an exception during command execution."""
        mock_popen.side_effect = OSError("Permission denied")

        result = run_command(["ls", "-l"])
        assert result is None
        assert (
            "Exception while running ['ls', '-l']: Permission denied"
            in capture_log.text
        )

    def test_invalid_input_type(self, capture_log):
        """Test handling invalid input type (neither string nor list)."""
        result = run_command(123)
        assert result is None
        assert (
            "Invalid command type: <class 'int'>. Expected str or list."
            in capture_log.text
        )


class TestQuotePath:
    """quote_path had no test coverage at all."""

    def test_non_windows_uses_shlex_quote(self, monkeypatch):
        from chemsmart.utils.utils import quote_path

        monkeypatch.setattr(sys, "platform", "linux")
        assert quote_path("/some/plain/path") == "/some/plain/path"
        assert quote_path("/a path/with space.txt") == shlex.quote(
            "/a path/with space.txt"
        )

    def test_windows_double_quotes_posix_path(self, monkeypatch):
        from chemsmart.utils.utils import quote_path

        monkeypatch.setattr(sys, "platform", "win32")
        assert quote_path("C:/some path/file.txt") == '"C:/some path/file.txt"'


class TestReturnObjectsAndIndicesFromStringIndex:
    """Tests for the return_objects_and_indices_from_string_index
    utility function."""

    def test_single_index_string(self):
        """Test single index as a string (1-based)."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1")
        )
        assert result_objects == "a"
        assert result_indices == 1

    def test_single_index_middle(self):
        """Test single index in middle of list."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "3")
        )
        assert result_objects == "c"
        assert result_indices == 3

    def test_single_index_last(self):
        """Test single index at end of list."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "5")
        )
        assert result_objects == "e"
        assert result_indices == 5

    def test_single_negative_index(self):
        """Test negative index (last item)."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "-1")
        )
        assert result_objects == "e"
        assert result_indices == 5

    def test_slice_range(self):
        """Test slice with start and stop (1-based, exclusive stop)."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "2:4")
        )
        assert result_objects == ["b", "c"]
        assert result_indices == [2, 3]

    def test_slice_from_start(self):
        """Test slice from beginning."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1:3")
        )
        assert result_objects == ["a", "b"]
        assert result_indices == [1, 2]

    def test_slice_to_end(self):
        """Test slice to end using open-ended slice."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "3:")
        )
        assert result_objects == ["c", "d", "e"]
        assert result_indices == [3, 4, 5]

    def test_slice_from_beginning(self):
        """Test slice from beginning to index."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, ":3")
        )
        assert result_objects == ["a", "b"]
        assert result_indices == [1, 2]

    def test_slice_all(self):
        """Test slice selecting all elements using ':'."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, ":")
        )
        assert result_objects == ["a", "b", "c", "d", "e"]
        assert result_indices == [1, 2, 3, 4, 5]

    def test_slice_with_step(self):
        """Test slice with step parameter."""
        objects = ["a", "b", "c", "d", "e", "f", "g", "h"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1:8:2")
        )
        assert result_objects == ["a", "c", "e", "g"]
        assert result_indices == [1, 3, 5, 7]

    def test_slice_on_non_list_sequence_reports_each_position(self):
        """Slicing a non-list sequence (e.g. a tuple) reports one index per
        selected item, as for a list."""
        objects = ("a", "b", "c", "d")
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "2:4")
        )
        assert result_objects == ("b", "c")
        assert result_indices == [2, 3]

    def test_user_defined_range(self):
        """Test user-defined range format (comma-separated)."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1,3,5")
        )
        assert result_objects == ["a", "c", "e"]
        assert result_indices == [1, 3, 5]

    def test_user_defined_range_with_hyphen(self):
        """Test user-defined range with hyphen notation."""
        objects = ["a", "b", "c", "d", "e", "f", "g", "h"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1-3")
        )
        assert result_objects == ["a", "b", "c"]
        assert result_indices == [1, 2, 3]

    def test_user_defined_range_complex(self):
        """Test complex user-defined range."""
        objects = ["a", "b", "c", "d", "e", "f", "g", "h"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1-3,5,7-8")
        )
        assert result_objects == ["a", "b", "c", "e", "g", "h"]
        assert result_indices == [1, 2, 3, 5, 7, 8]

    def test_range_with_brackets(self):
        """Test user-defined range with brackets."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "[1-3]")
        )
        assert result_objects == ["a", "b", "c"]
        assert result_indices == [1, 2, 3]

    def test_with_integer_objects(self):
        """Test with list of integers as objects."""
        objects = [10, 20, 30, 40, 50]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "2:4")
        )
        assert result_objects == [20, 30]
        assert result_indices == [2, 3]

    def test_with_mixed_objects(self):
        """Test with list of mixed types as objects."""
        objects = [1, "two", 3.0, [4], {"five": 5}]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1,3,5")
        )
        assert result_objects == [1, 3.0, {"five": 5}]
        assert result_indices == [1, 3, 5]

    def test_specified_indices_5_to_8(self):
        """Test that specified indices are preserved
        (e.g., 5:8 gives indices 5,6,7)."""
        objects = ["a", "b", "c", "d", "e", "f", "g", "h", "i", "j"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "5:8")
        )
        assert result_objects == ["e", "f", "g"]
        assert result_indices == [5, 6, 7]

    @pytest.mark.parametrize(
        "index, expected_objects, expected_indices",
        [
            ("-2:", ["e", "f"], [5, 6]),
            ("-3:-1", ["d", "e"], [4, 5]),
            (":-2", ["a", "b", "c", "d"], [1, 2, 3, 4]),
            ("-4::2", ["c", "e"], [3, 5]),
        ],
    )
    def test_negative_slice_indices_match_selected_objects(
        self, index, expected_objects, expected_indices
    ):
        """Negative slice bounds resolve to the real 1-based positions."""
        objects = ["a", "b", "c", "d", "e", "f"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, index)
        )
        assert result_objects == expected_objects
        assert result_indices == expected_indices

    def test_slice_past_the_end_reports_only_existing_positions(self):
        """A slice beyond the list reports one index per selected object."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "5:8")
        )
        assert result_objects == ["e"]
        assert result_indices == [5]

    def test_negative_entry_in_index_list_resolves_to_position(self):
        """A negative entry in a comma list reports its real position."""
        objects = ["a", "b", "c", "d", "e"]
        result_objects, result_indices = (
            return_objects_and_indices_from_string_index(objects, "1,-1")
        )
        assert result_objects == ["a", "e"]
        assert result_indices == [1, 5]

    def test_empty_list_raises_index_error(self):
        """Test that accessing empty list raises IndexError."""
        objects = []
        with pytest.raises(IndexError):
            return_objects_and_indices_from_string_index(objects, "1")

    def test_index_zero_raises_value_error(self):
        """Test that index 0 raises ValueError (1-based indexing required)."""
        objects = ["a", "b", "c"]
        with pytest.raises(ValueError):
            return_objects_and_indices_from_string_index(objects, "0")

    def test_out_of_range_raises_index_error(self):
        """Test that out-of-range index raises IndexError."""
        objects = ["a", "b", "c"]
        with pytest.raises(IndexError):
            return_objects_and_indices_from_string_index(objects, "10")


class TestDeduplicateStringKeywords:
    """Tests for deduplicate_string_keywords utility function."""

    def test_empty_route_string_returns_unchanged(self):
        """Empty route string is returned as-is regardless of keywords."""
        assert deduplicate_string_keywords("", "cosmors") == ""

    def test_none_route_string_returns_unchanged(self):
        """None route string is returned as-is."""
        assert deduplicate_string_keywords(None, "cosmors") is None

    def test_empty_keywords_returns_unchanged(self):
        """Route string is returned unchanged when keywords is empty."""
        route = "! m062x def2-tzvp cosmors"
        assert deduplicate_string_keywords(route, "") == route

    def test_empty_keywords_list_returns_unchanged(self):
        """Route string is returned unchanged when keywords is an empty list."""
        route = "! m062x def2-tzvp cosmors"
        assert deduplicate_string_keywords(route, []) == route

    def test_no_duplicates_returns_unchanged(self):
        """Route string without duplicates is returned unchanged."""
        route = "! m062x def2-tzvp COSMORS(water)"
        assert deduplicate_string_keywords(route, "cosmors") == route

    def test_bare_keyword_duplicate_keeps_first(self):
        """When a bare keyword appears twice, the first occurrence is kept."""
        route = "! m062x cosmors def2-tzvp cosmors"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! m062x cosmors def2-tzvp"

    def test_bare_and_args_keyword_keeps_args_form(self):
        """When bare keyword and keyword(args) both appear, keyword(args) is kept."""
        route = "! m062x def2-tzvp cosmors defgrid2 COSMORS(water)"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! m062x def2-tzvp defgrid2 COSMORS(water)"

    def test_args_and_bare_keyword_keeps_args_form(self):
        """When keyword(args) appears before the bare keyword, keyword(args) is kept."""
        route = "! m062x COSMORS(water) def2-tzvp cosmors"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! m062x COSMORS(water) def2-tzvp"

    def test_case_insensitive_matching(self):
        """Matching is case-insensitive."""
        route = "! m062x CoSmOrS def2-tzvp COSMORS(water)"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! m062x def2-tzvp COSMORS(water)"

    def test_keyword_as_string(self):
        """A single keyword can be passed as a string."""
        route = "! m062x smd def2-tzvp SMD(water)"
        result = deduplicate_string_keywords(route, "smd")
        assert result == "! m062x def2-tzvp SMD(water)"

    def test_keyword_as_list(self):
        """Keywords can be passed as a list."""
        route = "! m062x smd def2-tzvp SMD(water)"
        result = deduplicate_string_keywords(route, ["smd"])
        assert result == "! m062x def2-tzvp SMD(water)"

    def test_keyword_as_tuple(self):
        """Keywords can be passed as a tuple."""
        route = "! m062x smd def2-tzvp SMD(water)"
        result = deduplicate_string_keywords(route, ("smd",))
        assert result == "! m062x def2-tzvp SMD(water)"

    def test_multiple_keywords_deduplicated(self):
        """Multiple keywords are all deduplicated in one pass."""
        route = "! m062x smd cosmors def2-tzvp SMD(water) COSMORS(methanol)"
        result = deduplicate_string_keywords(route, ["smd", "cosmors"])
        assert result == "! m062x def2-tzvp SMD(water) COSMORS(methanol)"

    def test_unrelated_tokens_preserved(self):
        """Tokens not in the keyword list are always preserved."""
        route = "! m062x def2-tzvp defgrid2 COSMORS(water)"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == route

    def test_keyword_with_longer_args_preferred_over_shorter(self):
        """When keyword appears twice with args, the longer args form is kept."""
        route = "! COSMORS(water) def2-tzvp COSMORS(water_long)"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! def2-tzvp COSMORS(water_long)"

    def test_docstring_example(self):
        """Reproduce the example given in the docstring."""
        route = "! m062x def2-tzvp cosmors defgrid2 COSMORS(water)"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! m062x def2-tzvp defgrid2 COSMORS(water)"

    def test_keyword_not_present_returns_unchanged(self):
        """Route string is returned unchanged when the keyword is not present."""
        route = "! m062x def2-tzvp defgrid2"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == route

    def test_three_bare_duplicates_keeps_first(self):
        """When a bare keyword appears three times, only the first is kept."""
        route = "! m062x cosmors def2-tzvp cosmors defgrid2 cosmors"
        result = deduplicate_string_keywords(route, "cosmors")
        assert result == "! m062x cosmors def2-tzvp defgrid2"

    def test_mixed_case_keyword_argument(self):
        """The keyword argument itself is matched case-insensitively."""
        route = "! m062x cosmors def2-tzvp COSMORS"
        result = deduplicate_string_keywords(route, "COSMORS")
        assert result == "! m062x cosmors def2-tzvp"


class TestPKaTableParsing:
    """Tests for the pKa table parsing utility functions."""

    def test_parse_pka_table_txt(self, write_tmp_file):
        """Test parsing a whitespace-delimited .txt table file."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "molecules.txt",
            "# filepath proton_index charge multiplicity\n"
            "filepath proton_index charge multiplicity\n"  # header row
            "mol1.xyz 10 0 1\n"
            "mol2.xyz 15 1 2\n"
            "mol3.xyz 8 -1 1\n",
        )

        entries = PKaTableEntry.parse_pka_table(table_file)
        assert len(entries) == 3
        assert entries[0].filepath == "mol1.xyz"
        assert entries[0].proton_index == 10
        assert entries[0].charge == 0
        assert entries[0].multiplicity == 1
        assert entries[1].filepath == "mol2.xyz"
        assert entries[1].proton_index == 15
        assert entries[1].charge == 1
        assert entries[1].multiplicity == 2
        assert entries[2].filepath == "mol3.xyz"
        assert entries[2].proton_index == 8
        assert entries[2].charge == -1
        assert entries[2].multiplicity == 1

    def test_parse_pka_table_csv(self, write_tmp_file):
        """Test parsing a comma-delimited .csv table file."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "molecules.csv",
            "filepath,proton_index,charge,multiplicity\n"
            "path/to/mol1.xyz,5,0,1\n"
            "path/to/mol2.xyz,12,-2,3\n",
        )

        entries = PKaTableEntry.parse_pka_table(table_file)
        assert len(entries) == 2
        assert entries[0].filepath == "path/to/mol1.xyz"
        assert entries[0].proton_index == 5
        assert entries[0].charge == 0
        assert entries[0].multiplicity == 1
        assert entries[1].filepath == "path/to/mol2.xyz"
        assert entries[1].proton_index == 12
        assert entries[1].charge == -2
        assert entries[1].multiplicity == 3

    def test_parse_pka_table_skip_comments_and_empty_lines(
        self, write_tmp_file
    ):
        """Test that comments and empty lines are skipped."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "molecules.txt",
            "# This is a comment\n"
            "filepath proton_index charge multiplicity\n"
            "\n"
            "mol1.xyz 1 0 1\n"
            "# Another comment\n"
            "\n"
            "mol2.xyz 2 0 1\n",
        )

        entries = PKaTableEntry.parse_pka_table(table_file)
        assert len(entries) == 2

    def test_parse_pka_table_invalid_column_count(self, write_tmp_file):
        """Test that invalid column count raises ValueError."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "bad.txt",
            "filepath proton_index charge\n"  # header
            "mol1.xyz 10 0\n",  # missing multiplicity
        )

        with pytest.raises(ValueError, match="expected 4 columns"):
            PKaTableEntry.parse_pka_table(table_file)

    def test_parse_pka_table_invalid_integer(self, write_tmp_file):
        """Test that invalid integer values raise ValueError."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "bad.txt",
            "filepath proton_index charge multiplicity\n"
            "mol1.xyz abc 0 1\n",  # invalid proton_index
        )

        with pytest.raises(ValueError, match="not an integer"):
            PKaTableEntry.parse_pka_table(table_file)

    def test_parse_pka_table_invalid_charge(self, write_tmp_file):
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "bad_charge.txt",
            "filepath proton_index charge multiplicity\nmol1.xyz 1 abc 1\n",
        )
        with pytest.raises(ValueError, match="Invalid charge"):
            PKaTableEntry.parse_pka_table(table_file)

    def test_parse_pka_table_invalid_multiplicity(self, write_tmp_file):
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "bad_mult.txt",
            "filepath proton_index charge multiplicity\nmol1.xyz 1 0 abc\n",
        )
        with pytest.raises(ValueError, match="Invalid multiplicity"):
            PKaTableEntry.parse_pka_table(table_file)

    def test_parse_pka_table_blank_proton_index_for_cdxml(
        self, colored_proton_cdxml_file, write_tmp_file
    ):
        """Blank proton_index is allowed for single-molecule CDXML table rows."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "table.csv",
            "filepath,proton_index,charge,multiplicity\n"
            f"{colored_proton_cdxml_file},,0,1\n",
        )

        entries = PKaTableEntry.parse_pka_table(table_file)
        assert len(entries) == 1
        assert entries[0].proton_index is None
        entries[0].validate()

    def test_parse_pka_table_blank_proton_index_for_xyz_raises(
        self, write_tmp_file
    ):
        """Blank proton_index is rejected for non-CDXML table rows."""
        from chemsmart.utils.datasets import PKaTableEntry

        xyz_file = write_tmp_file("acid.xyz", "2\nacid\nC 0 0 0\nH 0 0 1\n")
        table_file = write_tmp_file(
            "table.csv",
            f"filepath,proton_index,charge,multiplicity\n{xyz_file},,0,1\n",
        )

        with pytest.raises(ValueError, match="Missing proton_index"):
            PKaTableEntry.parse_pka_table(table_file)

    def test_parse_pka_table_empty_raises(self, write_tmp_file):
        """Test that empty table raises ValueError."""
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file("empty.txt", "# Only comments\n")

        with pytest.raises(ValueError, match="No valid entries"):
            PKaTableEntry.parse_pka_table(table_file)

    def test_parse_pka_table_file_not_found(self):
        """Test that missing file raises FileNotFoundError."""
        from chemsmart.utils.datasets import PKaTableEntry

        with pytest.raises(FileNotFoundError):
            PKaTableEntry.parse_pka_table("/nonexistent/path/molecules.txt")

    def test_pka_table_entry_validate_missing_file(self):
        """Test PKaTableEntry validation catches missing files."""
        from chemsmart.utils.datasets import PKaTableEntry

        entry = PKaTableEntry(
            filepath="/nonexistent/file.xyz",
            proton_index=10,
            charge=0,
            multiplicity=1,
            row_number=1,
        )

        with pytest.raises(ValueError, match="File not found"):
            entry.validate()

    def test_pka_table_entry_validate_invalid_proton_index(
        self, write_tmp_file
    ):
        """Test PKaTableEntry validation catches invalid proton_index."""
        from chemsmart.utils.datasets import PKaTableEntry

        # Create a real file for this test
        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")

        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=0,  # Invalid: must be >= 1
            charge=0,
            multiplicity=1,
        )

        with pytest.raises(ValueError, match="proton_index must be >= 1"):
            entry.validate()

    def test_pka_table_entry_validate_invalid_multiplicity(
        self, write_tmp_file
    ):
        """Test PKaTableEntry validation catches invalid multiplicity."""
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")

        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=1,
            charge=0,
            multiplicity=0,  # Invalid: must be >= 1
        )

        with pytest.raises(ValueError, match="multiplicity must be >= 1"):
            entry.validate()

    def test_pka_table_entry_validate_empty_filepath(self):
        from chemsmart.utils.datasets import PKaTableEntry

        entry = PKaTableEntry(
            filepath=None, proton_index=1, charge=0, multiplicity=1
        )
        with pytest.raises(ValueError, match="Empty filepath"):
            entry.validate()

    def test_pka_table_entry_validate_missing_proton_index_non_cdxml(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")
        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=None,
            charge=0,
            multiplicity=1,
        )
        with pytest.raises(ValueError, match="Missing proton_index"):
            entry.validate()

    def test_pka_table_entry_validate_non_convertible_proton_index(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")
        entry = PKaTableEntry(
            filepath=test_file,
            proton_index="abc",
            charge=0,
            multiplicity=1,
        )
        with pytest.raises(ValueError, match="Invalid proton_index"):
            entry.validate()

    def test_pka_table_entry_validate_missing_charge(self, write_tmp_file):
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")
        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=1,
            charge=None,
            multiplicity=1,
        )
        with pytest.raises(ValueError, match="Missing charge"):
            entry.validate()

    def test_pka_table_entry_validate_non_convertible_charge(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")
        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=1,
            charge="abc",
            multiplicity=1,
        )
        with pytest.raises(ValueError, match="Invalid charge"):
            entry.validate()

    def test_pka_table_entry_validate_missing_multiplicity(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")
        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=1,
            charge=0,
            multiplicity=None,
        )
        with pytest.raises(ValueError, match="Missing multiplicity"):
            entry.validate()

    def test_pka_table_entry_validate_non_convertible_multiplicity(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")
        entry = PKaTableEntry(
            filepath=test_file,
            proton_index=1,
            charge=0,
            multiplicity="abc",
        )
        with pytest.raises(ValueError, match="Invalid multiplicity"):
            entry.validate()

    def test_validate_pka_table_entries(self, write_tmp_file):
        """Test batch validation of PKaTableEntry list."""
        from chemsmart.utils.datasets import PKaOutputTable, PKaTableEntry

        # Create test files
        file1 = write_tmp_file("mol1.xyz", "1\n\nH 0 0 0\n")
        file2 = write_tmp_file("mol2.xyz", "1\n\nH 0 0 0\n")

        entries = [
            PKaTableEntry(file1, 1, 0, 1),
            PKaTableEntry(file2, 2, -1, 2),
        ]

        # Should not raise
        result = PKaOutputTable.validate_pka_table_entries(
            entries, check_file_exists=True
        )
        assert result == entries

    def test_validate_pka_table_entries_without_file_check_success(self):
        """check_file_exists=False skips actual file existence checks and
        instead re-validates proton_index/charge/multiplicity directly
        (no files need to exist for this to pass)."""
        from chemsmart.utils.datasets import PKaOutputTable, PKaTableEntry

        entries = [
            PKaTableEntry("does_not_exist.xyz", 1, 0, 1),
            PKaTableEntry("also_missing.xyz", 2, -1, 2),
        ]
        result = PKaOutputTable.validate_pka_table_entries(
            entries, check_file_exists=False
        )
        assert result == entries

    def test_validate_pka_table_entries_without_file_check_cdxml_allows_none_proton_index(
        self,
    ):
        """A None proton_index is only an error for non-CDXML filepaths;
        CDXML entries are allowed to omit it (auto-detected later)."""
        from chemsmart.utils.datasets import PKaOutputTable, PKaTableEntry

        entries = [PKaTableEntry("mol.cdxml", None, 0, 1)]
        result = PKaOutputTable.validate_pka_table_entries(
            entries, check_file_exists=False
        )
        assert result == entries

    def test_validate_pka_table_entries_without_file_check_aggregates_errors(
        self,
    ):
        from chemsmart.utils.datasets import PKaOutputTable, PKaTableEntry

        entries = [
            PKaTableEntry("a.xyz", None, 0, 1),  # missing proton_index
            PKaTableEntry("b.xyz", 0, 0, 1),  # invalid proton_index (< 1)
            PKaTableEntry("c.xyz", 1, None, 1),  # missing charge
            PKaTableEntry("d.xyz", 1, 0, 0),  # invalid multiplicity (< 1)
        ]
        with pytest.raises(ValueError, match="pKa table validation failed"):
            PKaOutputTable.validate_pka_table_entries(
                entries, check_file_exists=False
            )

    def test_pka_output_table_validate_aggregates_entry_errors(self):
        from chemsmart.utils.datasets import (
            PKaOutputTable,
            PKaOutputTableEntry,
        )

        good_entry = PKaOutputTableEntry(
            {
                "basename": "sys1",
                "ha_gas": "a.log",
                "a_gas": "b.log",
                "href_gas": "c.log",
                "ref_gas": "d.log",
                "ha_sp": "e.log",
                "a_sp": "f.log",
                "href_sp": "g.log",
                "ref_sp": "h.log",
                "pka_ref": 6.75,
            },
            row_number=2,
        )
        bad_entry = PKaOutputTableEntry({"basename": ""}, row_number=3)
        table = PKaOutputTable(
            entries=[good_entry, bad_entry], source_path="table.csv"
        )
        with pytest.raises(ValueError, match="Output table validation failed"):
            table.validate(check_file_exists=False)

    def test_normalize_table_cell_pandas_na_and_whitespace(self):
        """normalize_table_cell had no direct coverage for pandas.NA,
        NaN, whitespace-only strings, or plain pass-through values."""
        import pandas as pd

        from chemsmart.utils.datasets import normalize_table_cell

        assert normalize_table_cell(pd.NA) is None
        assert normalize_table_cell(float("nan")) is None
        assert normalize_table_cell(None) is None
        assert normalize_table_cell("   ") is None
        assert normalize_table_cell("  hi  ") == "hi"
        assert normalize_table_cell(5) == 5

    def test_normalize_table_cell_pandas_isna_type_error_falls_through(self):
        """If pd.isna() itself raises (e.g. unsupported pandas
        version/type), the exception is swallowed and processing
        continues to the plain-value branches."""
        from unittest.mock import patch

        from chemsmart.utils.datasets import normalize_table_cell

        with patch("pandas.isna", side_effect=TypeError("boom")):
            assert normalize_table_cell("hello") == "hello"

    def test_resolve_column_optional_and_required_branches(self):
        from chemsmart.utils.datasets import PKaTableEntry

        assert (
            PKaTableEntry.resolve_column(
                ["Total Energy"], ["energy", "total_energy"]
            )
            == "Total Energy"
        )
        assert (
            PKaTableEntry.resolve_column(["a"], ["missing"], required=False)
            is None
        )
        with pytest.raises(ValueError, match="Could not resolve"):
            PKaTableEntry.resolve_column(["a"], ["missing"])

    def test_parse_table_shim_delegates_to_tabular_dataset(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaTableEntry

        csv_path = write_tmp_file(
            "data.csv",
            "filepath,proton_index,charge,multiplicity\nmol.xyz,1,0,1\n",
        )
        dataset = PKaTableEntry.parse_table(csv_path)
        assert dataset.columns == [
            "filepath",
            "proton_index",
            "charge",
            "multiplicity",
        ]

    def test_constructor_rejects_invalid_positional_args(self):
        from chemsmart.utils.datasets import PKaTableEntry

        with pytest.raises(TypeError, match="accepts either"):
            PKaTableEntry(1, 2, 3)

    def test_from_headers_and_row_length_mismatch_raises(self):
        from chemsmart.utils.datasets import PKaTableEntry

        with pytest.raises(ValueError, match="Header/value length mismatch"):
            PKaTableEntry.from_headers_and_row(["a", "b"], [1])

    def test_dict_like_interface(self):
        """__getitem__/__contains__/get/get_canonical/keys/items/values
        had no direct coverage at all."""
        from chemsmart.utils.datasets import PKaTableEntry

        entry = PKaTableEntry(
            {
                "filepath": "mol.xyz",
                "charge": 0,
                "multiplicity": 1,
                "extra": "x",
            }
        )

        # __getitem__
        assert entry["filepath"] == "mol.xyz"
        assert entry["q"] == 0  # alias resolves to canonical "charge"
        with pytest.raises(KeyError):
            entry["nonexistent"]

        # __contains__
        assert "filepath" in entry
        assert "q" in entry  # alias
        assert "nonexistent" not in entry

        # get
        assert entry.get("filepath") == "mol.xyz"
        assert entry.get("q") == 0
        assert entry.get("nonexistent", "default") == "default"

        # get_canonical
        assert entry.get_canonical("filepath") == "mol.xyz"
        assert entry.get_canonical("proton_index", default="none") == "none"
        assert entry.get_canonical("charge") == 0
        assert entry.get_canonical("multiplicity") == 1
        assert entry.get_canonical("extra") == "x"

        # keys/items/values
        assert set(entry.keys()) == {
            "filepath",
            "charge",
            "multiplicity",
            "extra",
        }
        assert dict(entry.items())["extra"] == "x"
        assert "x" in list(entry.values())

    def test_pka_table_entry_repr(self):
        """Test PKaTableEntry string representation."""
        from chemsmart.utils.datasets import PKaTableEntry

        entry = PKaTableEntry(
            filepath="mol.xyz",
            proton_index=10,
            charge=0,
            multiplicity=1,
        )

        repr_str = repr(entry)
        assert "PKaTableEntry" in repr_str
        assert "mol.xyz" in repr_str
        assert "'proton_index': 10" in repr_str
        assert "'charge': 0" in repr_str
        assert "'multiplicity': 1" in repr_str

    def test_constructor_skips_row_number_key_inside_data_dict(self):
        """row_number embedded in the data dict itself (as opposed to
        the separate row_number= kwarg) is skipped, not stored as an
        extra field."""
        from chemsmart.utils.datasets import PKaTableEntry

        entry = PKaTableEntry(
            {
                "row_number": 99,
                "filepath": "x.xyz",
                "charge": 0,
                "multiplicity": 1,
            }
        )
        assert entry.row_number is None
        assert "row_number" not in entry._data

    def test_pka_table_entry_from_headers_and_row_dynamic(self):
        from chemsmart.utils.datasets import PKaTableEntry

        headers = ["ha_file", "proton_index", "charge", "mult", "route"]
        row = ["mol.xyz", "10", "0", "1", "opt freq"]

        entry = PKaTableEntry.from_headers_and_row(
            headers, row, row_number=2
        )._data

        assert entry["filepath"] == "mol.xyz"
        assert entry["proton_index"] == "10"  # raw row value preserved
        assert entry["charge"] == "0"
        assert entry["multiplicity"] == "1"
        assert entry["route"] == "opt freq"

    def test_pka_table_entry_dict_and_kwargs_helpers(self):
        """to_dict/to_kwargs should support forwarding to downstream settings."""
        from chemsmart.utils.datasets import PKaTableEntry

        entry = PKaTableEntry(
            {
                "filepath": "mol.xyz",
                "charge": 0,
                "multiplicity": 1,
                "extra": None,
            }
        )

        data = entry.to_dict()
        assert data["filepath"] == "mol.xyz"
        assert data["charge"] == 0

        forwarded = entry.to_kwargs(rename_map={"filepath": "filename"})
        assert "filename" in forwarded
        assert forwarded["filename"] == "mol.xyz"

        forwarded_no_none = entry.to_kwargs(drop_none=True)
        assert "extra" not in forwarded_no_none

    def test_pka_table_entry_alias_resolution(self, write_tmp_file):
        """Alias resolution should keep backward-compatible attribute access."""
        from chemsmart.utils.datasets import PKaTableEntry

        test_file = write_tmp_file("test.xyz", "1\n\nH 0 0 0\n")

        entry = PKaTableEntry(
            {
                "ha_file": test_file,
                "pi": 1,
                "q": 0,
                "mult": 1,
            }
        )

        # canonical access via aliases
        assert entry.filepath == test_file
        assert entry.proton_index == 1
        assert entry.charge == 0
        assert entry.multiplicity == 1

        # and validation still passes
        entry.validate()

    # Tests for the pKa output-table parsing utilities (--output-table).

    def test_parse_pka_output_table_csv(self, tmp_path, write_tmp_file):
        """Test parsing a CSV output table with canonical column names."""
        from chemsmart.utils.datasets import parse_pka_output_table

        # Create dummy output files
        for name in [
            "acid_opt.log",
            "base_opt.log",
            "ref_opt.log",
            "refbase_opt.log",
            "acid_sp.log",
            "base_sp.log",
            "ref_sp.log",
            "refbase_sp.log",
        ]:
            (tmp_path / name).write_text("dummy", encoding="utf-8")

        table_file = write_tmp_file(
            "outputs.csv",
            "basename,ha_gas,a_gas,hb_gas,b_gas,ha_sp,a_sp,hb_sp,b_sp,pka_ref\n"
            f"system1,{tmp_path}/acid_opt.log,{tmp_path}/base_opt.log,"
            f"{tmp_path}/ref_opt.log,{tmp_path}/refbase_opt.log,"
            f"{tmp_path}/acid_sp.log,{tmp_path}/base_sp.log,"
            f"{tmp_path}/ref_sp.log,{tmp_path}/refbase_sp.log,6.75\n",
        )

        entries = parse_pka_output_table(table_file)
        assert len(entries) == 1
        assert entries[0].basename == "system1"
        assert entries[0]["ha_gas"] == f"{tmp_path}/acid_opt.log"
        assert entries[0]["pka_ref"] == 6.75

    def test_parse_pka_output_table_alias_columns(
        self, tmp_path, write_tmp_file
    ):
        """Test that aliased column names (e.g., HA_optimization_output) work."""
        from chemsmart.utils.datasets import parse_pka_output_table

        for name in [
            "a.log",
            "b.log",
            "c.log",
            "d.log",
            "e.log",
            "f.log",
            "g.log",
            "h.log",
        ]:
            (tmp_path / name).write_text("dummy", encoding="utf-8")

        table_file = write_tmp_file(
            "outputs.csv",
            "basename,HA_optimization_output,A_optimization_output,"
            "HB_optimization_output,B_optimization_output,"
            "HA_single_point_output,A_single_point_output,"
            "HB_single_point_output,B_single_point_output,reference_pka\n"
            f"sys1,{tmp_path}/a.log,{tmp_path}/b.log,"
            f"{tmp_path}/c.log,{tmp_path}/d.log,"
            f"{tmp_path}/e.log,{tmp_path}/f.log,"
            f"{tmp_path}/g.log,{tmp_path}/h.log,14.0\n",
        )

        entries = parse_pka_output_table(table_file)
        assert len(entries) == 1
        assert entries[0].basename == "sys1"
        assert entries[0]["ha_gas"] == f"{tmp_path}/a.log"
        assert entries[0]["pka_ref"] == 14.0

    def test_parse_pka_output_table_empty_cells_become_none(
        self, write_tmp_file
    ):
        """Blank CSV cells must not remain as float NaN in parsed entries."""
        from chemsmart.utils.datasets import parse_pka_output_table

        ref_log = write_tmp_file("ref_HA_opt.log", "dummy")

        table_file = write_tmp_file(
            "outputs.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"system1,,,,,{ref_log},{ref_log},,,10.6\n",
        )

        entries = parse_pka_output_table(table_file)
        assert entries[0].ha_gas is None
        assert entries[0].href_gas == ref_log

    def test_parse_pka_output_table_empty(self, write_tmp_file):
        """Test that an empty output table raises ValueError."""
        from chemsmart.utils.datasets import parse_pka_output_table

        table_file = write_tmp_file("empty.csv", "# comment only\n")

        with pytest.raises(ValueError, match="No valid entries"):
            parse_pka_output_table(table_file)

    def test_parse_pka_output_table_file_not_found(self):
        """Test that a missing table file raises FileNotFoundError."""
        from chemsmart.utils.datasets import parse_pka_output_table

        with pytest.raises(FileNotFoundError):
            parse_pka_output_table("/nonexistent/path.csv")

    def test_resolve_pka_output_references_carry_forward(self):
        """Test that blank reference cells are filled from the previous row."""
        from chemsmart.utils.datasets import (
            PKaOutputTableEntry,
            resolve_pka_output_references,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "sys1",
                    "ha_gas": "a1.log",
                    "a_gas": "b1.log",
                    "href_gas": "ref.log",
                    "ref_gas": "refbase.log",
                    "ha_sp": "a1_sp.log",
                    "a_sp": "b1_sp.log",
                    "href_sp": "ref_sp.log",
                    "ref_sp": "refbase_sp.log",
                    "pka_ref": 6.75,
                },
                row_number=2,
            ),
            PKaOutputTableEntry(
                {
                    "basename": "sys2",
                    "ha_gas": "a2.log",
                    "a_gas": "b2.log",
                    "href_gas": None,
                    "ref_gas": None,
                    "ha_sp": "a2_sp.log",
                    "a_sp": "b2_sp.log",
                    "href_sp": None,
                    "ref_sp": None,
                    "pka_ref": None,
                },
                row_number=3,
            ),
        ]

        resolve_pka_output_references(entries)

        # Second row should have inherited reference from first row
        assert entries[1]["href_gas"] == "ref.log"
        assert entries[1]["ref_gas"] == "refbase.log"
        assert entries[1]["href_sp"] == "ref_sp.log"
        assert entries[1]["ref_sp"] == "refbase_sp.log"
        assert entries[1]["pka_ref"] == 6.75

    def test_resolve_pka_output_references_first_row_blank_raises(self):
        """Test that blank reference in first row raises ValueError."""
        from chemsmart.utils.datasets import (
            PKaOutputTableEntry,
            resolve_pka_output_references,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "sys1",
                    "ha_gas": "a.log",
                    "a_gas": "b.log",
                    "href_gas": None,
                    "ref_gas": None,
                    "ha_sp": "a_sp.log",
                    "a_sp": "b_sp.log",
                    "href_sp": None,
                    "ref_sp": None,
                    "pka_ref": None,
                },
                row_number=2,
            ),
        ]

        with pytest.raises(ValueError, match="blank in row 2"):
            resolve_pka_output_references(entries)

    def test_resolve_pka_output_references_partial_carry_forward(self):
        """Test carry-forward when only some ref columns are blank."""
        from chemsmart.utils.datasets import (
            PKaOutputTableEntry,
            resolve_pka_output_references,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "sys1",
                    "ha_gas": "a.log",
                    "a_gas": "b.log",
                    "href_gas": "ref1.log",
                    "ref_gas": "refbase1.log",
                    "ha_sp": "a_sp.log",
                    "a_sp": "b_sp.log",
                    "href_sp": "ref1_sp.log",
                    "ref_sp": "refbase1_sp.log",
                    "pka_ref": 6.75,
                },
                row_number=2,
            ),
            PKaOutputTableEntry(
                {
                    "basename": "sys2",
                    "ha_gas": "a2.log",
                    "a_gas": "b2.log",
                    "href_gas": "ref2.log",
                    "ref_gas": None,  # partially blank
                    "ha_sp": "a2_sp.log",
                    "a_sp": "b2_sp.log",
                    "href_sp": None,
                    "ref_sp": None,
                    "pka_ref": 4.5,  # new pka_ref
                },
                row_number=3,
            ),
        ]

        resolve_pka_output_references(entries)

        assert entries[1]["href_gas"] == "ref2.log"  # kept own value
        assert entries[1]["ref_gas"] == "refbase1.log"  # carried forward
        assert entries[1]["href_sp"] == "ref1_sp.log"  # carried forward
        assert entries[1]["ref_sp"] == "refbase1_sp.log"  # carried forward
        assert entries[1]["pka_ref"] == 4.5  # kept own value

    def test_discover_pka_target_companion_outputs_matches_batch_suffixes(
        self, tmp_path
    ):
        """analyze auto-discovery should use the same suffixes as batch-analyze."""
        from chemsmart.utils.io import discover_pka_target_companion_outputs

        for name in (
            "acid1_pka_HA_opt.log",
            "acid1_pka_A_opt.log",
            "acid1_pka_HA_sp.log",
            "acid1_pka_A_sp.log",
        ):
            (tmp_path / name).write_text("Gaussian, Inc.\n", encoding="utf-8")

        ha_gas = tmp_path / "acid1_pka_HA_opt.log"
        discovered = discover_pka_target_companion_outputs(str(ha_gas))

        assert discovered["a"] == str(tmp_path / "acid1_pka_A_opt.log")
        assert discovered["ha_solv"] == str(tmp_path / "acid1_pka_HA_sp.log")
        assert discovered["a_solv"] == str(tmp_path / "acid1_pka_A_sp.log")

    def test_discover_pka_reference_companion_outputs(self, tmp_path):
        """analyze should discover HRef companion files from the HRef gas output."""
        from chemsmart.utils.datasets import (
            discover_pka_reference_companion_outputs,
        )

        for name in (
            "collidine_pka_HRef_opt.log",
            "collidine_pka_Ref_opt.log",
            "collidine_pka_HRef_sp.log",
            "collidine_pka_Ref_sp.log",
        ):
            (tmp_path / name).write_text("Gaussian, Inc.\n", encoding="utf-8")

        href_gas = tmp_path / "collidine_pka_HRef_opt.log"
        discovered = discover_pka_reference_companion_outputs(str(href_gas))

        assert discovered["ref"] == str(tmp_path / "collidine_pka_Ref_opt.log")
        assert discovered["href_solv"] == str(
            tmp_path / "collidine_pka_HRef_sp.log"
        )
        assert discovered["ref_solv"] == str(
            tmp_path / "collidine_pka_Ref_sp.log"
        )

    def test_discover_pka_reference_companion_outputs_explicit_program(
        self, write_tmp_file
    ):
        """Passing program explicitly skips the auto-detection branch."""
        from chemsmart.utils.datasets import (
            discover_pka_reference_companion_outputs,
        )

        href_gas = write_tmp_file(
            "collidine_pka_HRef_opt.log", "Gaussian, Inc.\n"
        )

        discovered = discover_pka_reference_companion_outputs(
            href_gas, program="gaussian"
        )
        assert discovered["ref"].endswith("collidine_pka_Ref_opt.log")

    def test_discover_orca_reference_outputs_use_the_opt_suffix(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import (
            discover_pka_reference_companion_outputs,
        )

        for name in (
            "ref_acid_opt.out",
            "ref_acid_cb_opt.out",
            "ref_acid_sp_smd_water.out",
            "ref_acid_cb_sp_smd_water.out",
        ):
            (tmp_path / name).write_text(
                "* O   R   C   A *\n", encoding="utf-8"
            )

        discovered = discover_pka_reference_companion_outputs(
            str(tmp_path / "ref_acid_opt.out"), program="orca"
        )
        assert discovered["ref"] == str(tmp_path / "ref_acid_cb_opt.out")
        assert discovered["href_solv"] == str(
            tmp_path / "ref_acid_sp_smd_water.out"
        )
        assert discovered["ref_solv"] == str(
            tmp_path / "ref_acid_cb_sp_smd_water.out"
        )

    def test_discover_orca_reference_outputs_still_finds_the_unsuffixed_opt(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import (
            discover_pka_reference_companion_outputs,
        )

        for name in (
            "ref_acid.out",
            "ref_acid_cb.out",
            "ref_acid_sp.out",
            "ref_acid_cb_sp.out",
        ):
            (tmp_path / name).write_text(
                "* O   R   C   A *\n", encoding="utf-8"
            )

        discovered = discover_pka_reference_companion_outputs(
            str(tmp_path / "ref_acid.out"), program="orca"
        )
        assert discovered["ref"] == str(tmp_path / "ref_acid_cb.out")
        assert discovered["href_solv"] == str(tmp_path / "ref_acid_sp.out")
        assert discovered["ref_solv"] == str(tmp_path / "ref_acid_cb_sp.out")

    def test_pka_output_basename_from_path_matches_later_suffix(self):
        """A filename that doesn't match the first candidate suffix but
        does match a later one exercises the loop's continue arc."""
        from chemsmart.utils.datasets import pka_output_basename_from_path

        # "mol_pka_HA" doesn't end with "_HA_opt" but does end with "_HA".
        assert (
            pka_output_basename_from_path("mol_pka_HA.log", "ha_gas")
            == "mol_pka"
        )

    @pytest.mark.parametrize(
        ("name", "suffix", "expected"),
        [
            ("mol_pka", "_HA_opt", "mol_pka_HA_opt"),
            # a structure index is part of the name and stays where it is
            ("mol_idx2_pka", "_HA_opt", "mol_idx2_pka_HA_opt"),
            ("mol_idx12", "_pka_A_sp", "mol_idx12_pka_A_sp"),
            ("mol_idx", "_pka", "mol_idx_pka"),
            # a suffix without its leading underscore gets one
            ("mol_pka", "HA_opt", "mol_pka_HA_opt"),
        ],
    )
    def test_pka_output_name_appends_the_suffix(self, name, suffix, expected):
        from chemsmart.utils.datasets import pka_output_name

        assert pka_output_name(name, suffix) == expected

    def test_regular_output_suffix_matches_a_normal_single_point(self):
        from types import SimpleNamespace

        from chemsmart.utils.datasets import (
            pka_output_name,
            regular_output_suffix,
        )

        solvent = SimpleNamespace(
            solvent_model="smd", solvent_id="water", custom_solvent=None
        )
        bare = SimpleNamespace(
            solvent_model=None, solvent_id=None, custom_solvent=None
        )

        assert regular_output_suffix("opt", solvent) == "opt"
        assert regular_output_suffix("sp", solvent) == "sp_smd_water"
        assert regular_output_suffix("sp", bare) == "sp"
        assert (
            pka_output_name("acids_idx1_pka", "_HA_sp_smd_water")
            == "acids_idx1_pka_HA_sp_smd_water"
        )

    def test_discover_pka_output_path_finds_the_solvent_suffix(self, tmp_path):
        from chemsmart.utils.datasets import (
            discover_pka_output_path,
            pka_output_basename_from_path,
        )

        (tmp_path / "acids_idx1_pka_HA_sp_smd_water.log").touch()
        (tmp_path / "acids_idx1_pka_A_sp_smd_water.log").touch()
        basename = pka_output_basename_from_path(
            "acids_idx1_pka_HA_opt.log", "ha_gas"
        )

        assert basename == "acids_idx1_pka"
        assert discover_pka_output_path(
            basename, str(tmp_path), "ha_sp", program="gaussian"
        ) == str(tmp_path / "acids_idx1_pka_HA_sp_smd_water.log")
        assert discover_pka_output_path(
            basename, str(tmp_path), "a_sp", program="gaussian"
        ) == str(tmp_path / "acids_idx1_pka_A_sp_smd_water.log")

    def test_discover_pka_output_path_leaves_two_solvents_unmatched(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import discover_pka_output_path

        (tmp_path / "acids_idx1_pka_HA_sp_smd_water.log").touch()
        (tmp_path / "acids_idx1_pka_HA_sp_smd_toluene.log").touch()

        found = discover_pka_output_path(
            "acids_idx1_pka", str(tmp_path), "ha_sp", program="gaussian"
        )

        assert found == str(tmp_path / "acids_idx1_pka_HA_sp.log")

    def test_pka_output_basename_from_path_keeps_the_structure_index(self):
        from chemsmart.utils.datasets import pka_output_basename_from_path

        assert (
            pka_output_basename_from_path("mol_idx2_pka_HA_opt.log", "ha_gas")
            == "mol_idx2_pka"
        )
        assert (
            pka_output_basename_from_path("acids_idx1_pka_A_opt.log", "a_gas")
            == "acids_idx1_pka"
        )

    def test_discover_pka_output_path_finds_a_label_that_only_looks_indexed(
        self, tmp_path
    ):
        """A single-structure job labelled ``mol_idx3`` writes
        ``mol_idx3_pka_A_opt``: the index is part of the name, not last."""
        from chemsmart.utils.datasets import (
            discover_pka_output_path,
            pka_output_basename_from_path,
        )

        (tmp_path / "mol_idx3_pka_A_opt.log").touch()
        basename = pka_output_basename_from_path(
            "mol_idx3_pka_HA_opt.log", "ha_gas"
        )

        assert discover_pka_output_path(
            basename, str(tmp_path), "a_gas", program="gaussian"
        ) == str(tmp_path / "mol_idx3_pka_A_opt.log")

    def test_discover_pka_output_path_matches_the_basename_suffix(
        self, tmp_path
    ):
        """Companions share the basename. A different index placement is
        a different file."""
        from chemsmart.utils.datasets import (
            discover_pka_output_path,
            pka_output_basename_from_path,
        )

        (tmp_path / "acids_idx1_pka_A_opt.log").touch()
        (tmp_path / "acids_pka_idx1_A_opt.log").touch()
        basename = pka_output_basename_from_path(
            "acids_idx1_pka_HA_opt.log", "ha_gas"
        )

        assert basename == "acids_idx1_pka"
        assert discover_pka_output_path(
            basename, str(tmp_path), "a_gas", program="gaussian"
        ) == str(tmp_path / "acids_idx1_pka_A_opt.log")

    def test_pka_output_basename_from_path_no_suffix_match(self):
        from chemsmart.utils.datasets import pka_output_basename_from_path

        assert (
            pka_output_basename_from_path("random_name.log", "ha_gas")
            == "random_name"
        )

    def test_pka_output_basename_from_path_strips_a_solvent_qualified_sp(
        self,
    ):
        """The species suffix sits before the solvent qualifier, so it is
        found in the middle of the stem rather than at its end."""
        from chemsmart.utils.datasets import pka_output_basename_from_path

        assert (
            pka_output_basename_from_path(
                "acids_idx1_pka_HA_sp_smd_water.log", "ha_sp"
            )
            == "acids_idx1_pka"
        )

    def test_pka_analysis_finds_a_user_label_that_looks_indexed(
        self, tmp_path
    ):
        """``-l acids_idx1`` on one structure and ``-l acids -i 1,2`` both
        write ``acids_idx1_pka_*``: the name is the basename plus the
        suffix, never a guess about where an index belongs."""
        from chemsmart.utils.datasets import discover_pka_output_path

        (tmp_path / "acids_idx1_pka_A_opt.log").touch()

        assert discover_pka_output_path(
            "acids_idx1_pka", str(tmp_path), "a_gas", program="gaussian"
        ) == str(tmp_path / "acids_idx1_pka_A_opt.log")

    def test_regular_output_suffix_keeps_sp_for_a_partial_solvent(self):
        """A solvent model without a solvent id adds no qualifier."""
        from types import SimpleNamespace

        from chemsmart.utils.datasets import regular_output_suffix

        model_only = SimpleNamespace(
            solvent_model="smd", solvent_id=None, custom_solvent=None
        )

        assert regular_output_suffix("sp", model_only) == "sp"

    def test_find_pka_output_file_returns_none_for_a_missing_directory(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import find_pka_output_file

        assert (
            find_pka_output_file(
                str(tmp_path / "missing"), "acids_pka_HA_sp", (".log",)
            )
            is None
        )

    def test_find_pka_output_file_tries_each_extension_for_a_solvent_match(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import find_pka_output_file

        (tmp_path / "acids_pka_HA_sp_smd_water.out").touch()

        assert find_pka_output_file(
            str(tmp_path), "acids_pka_HA_sp", (".log", ".out")
        ) == str(tmp_path / "acids_pka_HA_sp_smd_water.out")

    def test_find_pka_output_file_ignores_a_directory_with_an_output_name(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import find_pka_output_file

        (tmp_path / "acids_pka_HA_sp_smd_water.log").mkdir()

        assert (
            find_pka_output_file(str(tmp_path), "acids_pka_HA_sp", (".log",))
            is None
        )

    def test_discover_pka_output_path_uses_filepath_hint_for_detection(
        self, tmp_path, write_tmp_file
    ):
        from chemsmart.utils.datasets import discover_pka_output_path

        hint_file = write_tmp_file("hint.log", "Gaussian, Inc.\n")
        write_tmp_file("mol_pka_A_opt.log", "Gaussian, Inc.\n")

        result = discover_pka_output_path(
            "mol_pka", str(tmp_path), "a_gas", filepath_hint=hint_file
        )
        assert result == str(tmp_path / "mol_pka_A_opt.log")

    def test_discover_pka_output_path_falls_back_when_nothing_found(
        self, tmp_path
    ):
        from chemsmart.utils.datasets import discover_pka_output_path

        result = discover_pka_output_path(
            "mol_pka", str(tmp_path), "a_gas", program="gaussian"
        )
        assert result == str(tmp_path / "mol_pka_A_opt.log")

    def test_pka_output_table_entry_resolve_filenames_gaussian_log(
        self, tmp_path, monkeypatch
    ):
        """Blank result-file cells resolve to Gaussian <basename>_<suffix>.log files."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        monkeypatch.chdir(tmp_path)
        for name in [
            "pka_scale_frag3_pka_HA_opt.log",
            "pka_scale_frag3_pka_A_opt.log",
            "pka_scale_frag3_pka_HA_sp.log",
            "pka_scale_frag3_pka_A_sp.log",
        ]:
            (tmp_path / name).write_text(
                "Entering Gaussian System\n", encoding="utf-8"
            )

        entry = PKaOutputTableEntry(
            {
                "basename": "pka_scale_frag3",
                "ha_gas": None,
                "a_gas": None,
                "ha_sp": None,
                "a_sp": None,
            },
            row_number=4,
        )
        entry.validate(check_file_exists=True, scheme="direct")

        assert entry["ha_gas"] == "pka_scale_frag3_pka_HA_opt.log"
        assert entry["a_gas"] == "pka_scale_frag3_pka_A_opt.log"
        assert entry["ha_sp"] == "pka_scale_frag3_pka_HA_sp.log"
        assert entry["a_sp"] == "pka_scale_frag3_pka_A_sp.log"

    def test_pka_output_table_entry_resolve_filenames_orca_out(
        self, tmp_path, monkeypatch
    ):
        """Blank result-file cells resolve to ORCA <basename>_<suffix>.out files."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        monkeypatch.chdir(tmp_path)
        for name in [
            "pka_scale_frag3_pka_HA_opt.out",
            "pka_scale_frag3_pka_A_opt.out",
            "pka_scale_frag3_pka_HA_sp.out",
            "pka_scale_frag3_pka_A_sp.out",
        ]:
            (tmp_path / name).write_text(
                "* O   R   C   A *\n", encoding="utf-8"
            )

        entry = PKaOutputTableEntry(
            {
                "basename": "pka_scale_frag3",
                "ha_gas": None,
                "a_gas": None,
                "ha_sp": None,
                "a_sp": None,
            },
            row_number=4,
        )
        entry.validate(check_file_exists=True, scheme="direct")

        assert entry["ha_gas"] == "pka_scale_frag3_pka_HA_opt.out"
        assert entry["a_gas"] == "pka_scale_frag3_pka_A_opt.out"
        assert entry["ha_sp"] == "pka_scale_frag3_pka_HA_sp.out"
        assert entry["a_sp"] == "pka_scale_frag3_pka_A_sp.out"

    def test_pka_output_table_entry_resolve_filenames_orca_default_extension(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """ORCA reference paths default missing basename outputs to .out."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        monkeypatch.chdir(tmp_path)
        write_tmp_file("6a_HA_opt.out", "* O   R   C   A *\n")

        entry = PKaOutputTableEntry(
            {
                "basename": "pka_scale_frag3",
                "ha_gas": None,
                "a_gas": None,
                "ha_sp": None,
                "a_sp": None,
                "href_gas": "6a_HA_opt.out",
            },
            row_number=4,
        )
        entry._resolve_filenames()

        assert entry["ha_gas"] == "pka_scale_frag3_pka_HA_opt.out"
        assert entry["a_gas"] == "pka_scale_frag3_pka_A_opt.out"
        assert entry["ha_sp"] == "pka_scale_frag3_pka_HA_sp.out"
        assert entry["a_sp"] == "pka_scale_frag3_pka_A_sp.out"

    def test_pka_output_table_prepare_autodetects_files_and_inherits_references(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """prepare() auto-discovers output files and carries forward references."""
        from chemsmart.utils.datasets import PKaOutputTable

        monkeypatch.chdir(tmp_path)
        for basename in ("pka_scale_frag1", "pka_scale_frag2"):
            for suffix in (
                "_pka_HA_opt",
                "_pka_A_opt",
                "_pka_HA_sp",
                "_pka_A_sp",
            ):
                write_tmp_file(
                    f"{basename}{suffix}.log", "Entering Gaussian System\n"
                )
        for name in (
            "6a_HA_opt.log",
            "6a_A_opt.log",
            "6a_HA_sp.log",
            "6a_A_sp.log",
        ):
            (tmp_path / name).write_text(
                "Entering Gaussian System\n", encoding="utf-8"
            )

        table_file = write_tmp_file(
            "pka_output.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            "pka_scale_frag1,,,,,6a_HA_opt.log,6a_A_opt.log,6a_HA_sp.log,6a_A_sp.log,10.6\n"
            "pka_scale_frag2,,,,,,,,,\n",
        )

        pka_table = PKaOutputTable.from_file(table_file)
        pka_table.prepare(check_file_exists=True, scheme="proton exchange")

        for entry in pka_table.entries:
            assert entry["ha_gas"] == f"{entry.basename}_pka_HA_opt.log"
            assert entry["a_gas"] == f"{entry.basename}_pka_A_opt.log"
            assert entry["ha_sp"] == f"{entry.basename}_pka_HA_sp.log"
            assert entry["a_sp"] == f"{entry.basename}_pka_A_sp.log"
            assert entry["href_gas"] == "6a_HA_opt.log"
            assert entry["ref_gas"] == "6a_A_opt.log"
            assert entry["href_sp"] == "6a_HA_sp.log"
            assert entry["ref_sp"] == "6a_A_sp.log"
            assert entry["pka_ref"] == 10.6

    def test_pka_output_table_entry_validate_valid(self, tmp_path):
        """Test validation passes for a complete, valid entry."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        for name in [
            "a.log",
            "b.log",
            "c.log",
            "d.log",
            "e.log",
            "f.log",
            "g.log",
            "h.log",
        ]:
            (tmp_path / name).write_text("dummy", encoding="utf-8")

        entry = PKaOutputTableEntry(
            {
                "basename": "test",
                "ha_gas": str(tmp_path / "a.log"),
                "a_gas": str(tmp_path / "b.log"),
                "href_gas": str(tmp_path / "c.log"),
                "ref_gas": str(tmp_path / "d.log"),
                "ha_sp": str(tmp_path / "e.log"),
                "a_sp": str(tmp_path / "f.log"),
                "href_sp": str(tmp_path / "g.log"),
                "ref_sp": str(tmp_path / "h.log"),
                "pka_ref": 6.75,
            },
            row_number=2,
        )

        # Should not raise
        entry.validate(check_file_exists=True)

    def test_pka_output_table_entry_validate_missing_file(self):
        """Test validation catches missing files."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry(
            {
                "basename": "test",
                "ha_gas": "/nonexistent/file.log",
                "a_gas": "/nonexistent/file2.log",
                "href_gas": "/nonexistent/file3.log",
                "ref_gas": "/nonexistent/file4.log",
                "ha_sp": "/nonexistent/file5.log",
                "a_sp": "/nonexistent/file6.log",
                "href_sp": "/nonexistent/file7.log",
                "ref_sp": "/nonexistent/file8.log",
                "pka_ref": 6.75,
            },
            row_number=2,
        )

        with pytest.raises(ValueError, match="File not found"):
            entry.validate(check_file_exists=True)

    def test_pka_output_table_entry_validate_missing_basename(self):
        """Test validation catches missing basename."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry(
            {
                "basename": "",
                "ha_gas": "a.log",
                "a_gas": "b.log",
                "href_gas": "c.log",
                "ref_gas": "d.log",
                "ha_sp": "e.log",
                "a_sp": "f.log",
                "href_sp": "g.log",
                "ref_sp": "h.log",
                "pka_ref": 6.75,
            },
            row_number=1,
        )

        with pytest.raises(ValueError, match="Missing basename"):
            entry.validate(check_file_exists=False)

    def test_pka_output_table_entry_validate_unsupported_scheme(self):
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry(
            {"basename": "test", "pka_ref": 6.75}, row_number=1
        )
        with pytest.raises(ValueError, match="Unsupported pKa analysis"):
            entry.validate(check_file_exists=False, scheme="bogus")

    def test_pka_output_table_entry_validate_direct_scheme_missing_files(
        self,
    ):
        """Direct scheme requires only the 4 direct-comparison files.
        (basename left unset so _resolve_filenames doesn't auto-fill
        the required fields with guessed paths.)"""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry({}, row_number=1)
        with pytest.raises(ValueError, match="Missing ha_gas"):
            entry.validate(check_file_exists=False, scheme="direct")

    def test_pka_output_table_entry_validate_missing_pka_ref(
        self, tmp_path, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaOutputTableEntry

        for name in ["a", "b", "c", "d", "e", "f", "g", "h"]:
            write_tmp_file(f"{name}.log", "dummy")

        entry = PKaOutputTableEntry(
            {
                "basename": "test",
                "ha_gas": str(tmp_path / "a.log"),
                "a_gas": str(tmp_path / "b.log"),
                "href_gas": str(tmp_path / "c.log"),
                "ref_gas": str(tmp_path / "d.log"),
                "ha_sp": str(tmp_path / "e.log"),
                "a_sp": str(tmp_path / "f.log"),
                "href_sp": str(tmp_path / "g.log"),
                "ref_sp": str(tmp_path / "h.log"),
                "pka_ref": None,
            },
            row_number=2,
        )
        with pytest.raises(ValueError, match="Missing pka_ref"):
            entry.validate(check_file_exists=True)

    def test_pka_output_table_entry_validate_invalid_pka_ref(
        self, tmp_path, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaOutputTableEntry

        for name in ["a", "b", "c", "d", "e", "f", "g", "h"]:
            write_tmp_file(f"{name}.log", "dummy")

        entry = PKaOutputTableEntry(
            {
                "basename": "test",
                "ha_gas": str(tmp_path / "a.log"),
                "a_gas": str(tmp_path / "b.log"),
                "href_gas": str(tmp_path / "c.log"),
                "ref_gas": str(tmp_path / "d.log"),
                "ha_sp": str(tmp_path / "e.log"),
                "a_sp": str(tmp_path / "f.log"),
                "href_sp": str(tmp_path / "g.log"),
                "ref_sp": str(tmp_path / "h.log"),
                "pka_ref": "not-a-number",
            },
            row_number=2,
        )
        with pytest.raises(ValueError, match="Invalid pka_ref"):
            entry.validate(check_file_exists=True)

    def test_pka_output_table_entry_detect_output_program_skips_unsupported(
        self, write_tmp_file
    ):
        """A single consistently-detected program that isn't gaussian or
        orca (e.g. xtb) is skipped by _detect_output_program, falling
        through to the next path_group / eventually None."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        xtb_file = write_tmp_file("a.log", "xtb version 6.6.0\n")

        entry = PKaOutputTableEntry(
            {"basename": "test", "ha_gas": xtb_file}, row_number=1
        )
        suffix_candidates = {
            key: PKaOutputTableEntry._OUTPUT_SUFFIX_CANDIDATES[key]
            for key in PKaOutputTableEntry._TARGET_AUTO_DISCOVER_FIELDS
        }
        assert entry._detect_output_program(suffix_candidates) is None

    def test_pka_output_table_entry_ignores_row_number_key_in_data(self):
        """A "row_number" key inside the data dict itself (as opposed to
        the separate row_number= constructor kwarg) is skipped, not
        treated as a regular field."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry(
            {"basename": "sys1", "row_number": 999}, row_number=3
        )
        assert entry.row_number == 3
        assert "row_number" not in entry.to_dict()

    def test_pka_output_table_entry_repr(self):
        """Test PKaOutputTableEntry string representation."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry(
            {"basename": "my_system", "ha_gas": "a.log"},
            row_number=5,
        )

        repr_str = repr(entry)
        assert "PKaOutputTableEntry" in repr_str
        assert "my_system" in repr_str
        assert "5" in repr_str

    def test_pka_output_table_entry_to_dict(self):
        """Test to_dict returns all stored data."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        data = {"basename": "sys", "ha_gas": "a.log", "pka_ref": 6.75}
        entry = PKaOutputTableEntry(data)
        d = entry.to_dict()
        assert d["basename"] == "sys"
        assert d["ha_gas"] == "a.log"
        assert d["pka_ref"] == 6.75

    def test_pka_output_table_entry_dict_like_interface(self):
        """__getitem__/__setitem__/__contains__/get/keys/items for
        PKaOutputTableEntry had no direct coverage beyond canonical-key
        __getitem__ lookups elsewhere in this file."""
        from chemsmart.utils.datasets import PKaOutputTableEntry

        entry = PKaOutputTableEntry(
            {"basename": "mol", "ha_gas": "mol_HA.log", "extra_col": "x"}
        )

        # __getitem__: canonical, alias, and missing
        assert entry["ha_gas"] == "mol_HA.log"
        assert entry["ha_opt"] == "mol_HA.log"  # alias for ha_gas
        with pytest.raises(KeyError):
            entry["nonexistent"]

        # __contains__: canonical, alias, and missing
        assert "ha_gas" in entry
        assert "ha_opt" in entry
        assert "nonexistent" not in entry

        # __setitem__ updates both the attribute and derived fields
        entry["a_gas"] = "mol_A.log"
        assert entry.a_gas == "mol_A.log"
        assert entry["a_gas"] == "mol_A.log"

        # get: canonical, alias, default
        assert entry.get("ha_gas") == "mol_HA.log"
        assert entry.get("ha_opt") == "mol_HA.log"
        assert entry.get("nonexistent", "default") == "default"

        # keys/items
        assert "extra_col" in entry.keys()
        assert dict(entry.items())["extra_col"] == "x"

    def test_export_pka_results_table_matches_stdout_format(self, tmp_path):
        """-O output should match the formatted batch table printed to stdout."""
        from chemsmart.utils.datasets import (
            PKaOutputTable,
            PKaOutputTableEntry,
            export_pka_results_table,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "sys1",
                    "ha_gas": "a.log",
                    "a_gas": "b.log",
                    "href_gas": "c.log",
                    "ref_gas": "d.log",
                    "ha_sp": "e.log",
                    "a_sp": "f.log",
                    "href_sp": "g.log",
                    "ref_sp": "h.log",
                    "pka_ref": 6.75,
                }
            ),
        ]
        results = [
            {"pKa": 12.34, "delta_G_soln_kcal_mol": 7.89, "basename": "sys1"},
        ]

        expected = PKaOutputTable.format_pka_batch_results_table(
            entries,
            results,
            temperature=333.15,
            pressure=1.0,
            scheme="proton exchange",
        )

        out_path = tmp_path / "results.dat"
        export_pka_results_table(
            entries,
            results,
            str(out_path),
            scheme="proton exchange",
            temperature=333.15,
            pressure=1.0,
        )

        assert out_path.read_text(encoding="utf-8").rstrip("\n") == expected
        assert "Batch pKa Results (Dual-level Proton Exchange)" in expected
        assert "sys1" in expected
        assert "12.34" in expected
        assert "7.8900" in expected

    def test_export_pka_results_table_direct_scheme(self, tmp_path):
        """Direct-cycle export uses the ΔG_diss column label."""
        from chemsmart.utils.datasets import (
            PKaOutputTableEntry,
            export_pka_results_table,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "sys1",
                    "ha_gas": "a.log",
                    "a_gas": "b.log",
                    "ha_sp": "e.log",
                    "a_sp": "f.log",
                }
            ),
        ]
        results = [
            {
                "pKa": 4.5,
                "scheme": "direct",
                "delta_G_diss_kcal_mol": 6.1,
                "delta_G_soln_kcal_mol": 6.1,
                "basename": "sys1",
            }
        ]

        out_path = tmp_path / "results_direct.dat"
        export_pka_results_table(
            entries, results, str(out_path), scheme="direct"
        )

        text = out_path.read_text(encoding="utf-8")
        assert "Batch pKa Results (Direct Dissociation)" in text
        assert "ΔG_diss (kcal/mol)" in text
        assert "6.1000" in text

    def test_echo_pka_output_table_results_writes_same_table_to_file(
        self, tmp_path
    ):
        """batch-analyze -O should write the same table echoed to stdout."""
        from chemsmart.utils.datasets import (
            PKaOutputTable,
            PKaOutputTableEntry,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "phenol",
                    "ha_gas": "a.log",
                    "a_gas": "b.log",
                    "href_gas": "c.log",
                    "ref_gas": "d.log",
                    "ha_sp": "e.log",
                    "a_sp": "f.log",
                    "href_sp": "g.log",
                    "ref_sp": "h.log",
                    "pka_ref": 6.75,
                }
            ),
        ]
        results = [
            {
                "pKa": 10.12,
                "delta_G_soln_kcal_mol": 13.4567,
                "basename": "phenol",
            },
        ]
        table = PKaOutputTable(entries)
        out_path = tmp_path / "output.dat"

        stdout_text = table.echo_pka_output_table_results(
            results=results,
            output_results=str(out_path),
            temperature=298.15,
            pressure=1.0,
            scheme="proton exchange",
        )

        assert stdout_text == out_path.read_text(encoding="utf-8").rstrip("\n")
        assert "phenol" in stdout_text
        assert "10.12" in stdout_text

    def test_echo_pka_output_table_results_without_output_file(self):
        """output_results=None skips the export_results() file-writing
        step entirely, only returning the formatted table text."""
        from chemsmart.utils.datasets import (
            PKaOutputTable,
            PKaOutputTableEntry,
        )

        entries = [
            PKaOutputTableEntry(
                {
                    "basename": "phenol",
                    "ha_gas": "a.log",
                    "a_gas": "b.log",
                    "href_gas": "c.log",
                    "ref_gas": "d.log",
                    "ha_sp": "e.log",
                    "a_sp": "f.log",
                    "href_sp": "g.log",
                    "ref_sp": "h.log",
                    "pka_ref": 6.75,
                }
            ),
        ]
        results = [
            {
                "pKa": 10.12,
                "delta_G_soln_kcal_mol": 13.4567,
                "basename": "phenol",
            },
        ]
        table = PKaOutputTable(entries)

        stdout_text = table.echo_pka_output_table_results(
            results=results,
            output_results=None,
            temperature=298.15,
            pressure=1.0,
            scheme="proton exchange",
        )

        assert "phenol" in stdout_text

    def test_parse_and_resolve_multi_row_table(self, tmp_path, write_tmp_file):
        """End-to-end test: parse → resolve → validate on a multi-row table."""
        from chemsmart.utils.datasets import (
            parse_pka_output_table,
            resolve_pka_output_references,
        )

        # Create dummy files
        for name in [
            "a1.log",
            "b1.log",
            "a2.log",
            "b2.log",
            "a1_sp.log",
            "b1_sp.log",
            "a2_sp.log",
            "b2_sp.log",
            "ref.log",
            "refbase.log",
            "ref_sp.log",
            "refbase_sp.log",
        ]:
            (tmp_path / name).write_text("dummy", encoding="utf-8")

        table_file = write_tmp_file(
            "outputs.csv",
            "basename,ha_gas,a_gas,href_gas,ref_gas,ha_sp,a_sp,href_sp,ref_sp,pka_ref\n"
            f"sys1,{tmp_path}/a1.log,{tmp_path}/b1.log,"
            f"{tmp_path}/ref.log,{tmp_path}/refbase.log,"
            f"{tmp_path}/a1_sp.log,{tmp_path}/b1_sp.log,"
            f"{tmp_path}/ref_sp.log,{tmp_path}/refbase_sp.log,6.75\n"
            f"sys2,{tmp_path}/a2.log,{tmp_path}/b2.log,"
            f",,"
            f"{tmp_path}/a2_sp.log,{tmp_path}/b2_sp.log,"
            f",,\n",
        )

        entries = parse_pka_output_table(table_file)
        assert len(entries) == 2

        resolve_pka_output_references(entries)

        # Second row should have inherited reference from first
        assert entries[1]["href_gas"] == f"{tmp_path}/ref.log"
        assert entries[1]["ref_gas"] == f"{tmp_path}/refbase.log"
        assert entries[1]["href_sp"] == f"{tmp_path}/ref_sp.log"
        assert entries[1]["ref_sp"] == f"{tmp_path}/refbase_sp.log"
        assert entries[1]["pka_ref"] == 6.75

        # Validate all entries
        for entry in entries:
            entry.validate(check_file_exists=True)

    def test_pka_output_table_run_pka(self, tmp_path, write_tmp_file):
        """PKaOutputTable owns parsing, validation, and pKa execution."""
        from chemsmart.utils.datasets import PKaOutputTable

        for name in [
            "ha.log",
            "a.log",
            "href.log",
            "ref.log",
            "ha_sp.log",
            "a_sp.log",
            "href_sp.log",
            "ref_sp.log",
        ]:
            (tmp_path / name).write_text("dummy", encoding="utf-8")

        table_file = write_tmp_file(
            "outputs.csv",
            "basename,ha_gas,a_gas,href_gas,ref_gas,ha_sp,a_sp,href_sp,ref_sp,pka_ref\n"
            f"sys1,{tmp_path}/ha.log,{tmp_path}/a.log,"
            f"{tmp_path}/href.log,{tmp_path}/ref.log,"
            f"{tmp_path}/ha_sp.log,{tmp_path}/a_sp.log,"
            f"{tmp_path}/href_sp.log,{tmp_path}/ref_sp.log,6.75\n",
        )

        class FakeOutput:
            @classmethod
            def compute_pka(cls, **kwargs):
                assert kwargs["ha_gas_file"] == f"{tmp_path}/ha.log"
                assert kwargs["pka_reference"] == 6.75
                assert kwargs["pressure"] == 1.5
                return {
                    "pKa": 7.12,
                    "delta_G_soln_kcal_mol": 1.23,
                }

        pka_table = PKaOutputTable.from_file(str(table_file))
        pka_table.prepare(check_file_exists=True)
        results = pka_table.run_pka(
            output_cls=FakeOutput,
            temperature=300.0,
            concentration=1.0,
            pressure=1.5,
            cutoff_entropy_grimme=100.0,
            cutoff_enthalpy=100.0,
        )

        assert len(pka_table) == 1
        assert pka_table.results is results
        assert results == [
            {
                "pKa": 7.12,
                "delta_G_soln_kcal_mol": 1.23,
                "basename": "sys1",
            }
        ]

    def test_pka_output_table_run_pka_direct(self, tmp_path, write_tmp_file):
        """PKaOutputTable supports direct-cycle batch analysis."""
        from chemsmart.utils.datasets import PKaOutputTable

        for name in ["ha.log", "a.log", "ha_sp.log", "a_sp.log"]:
            (tmp_path / name).write_text("dummy", encoding="utf-8")

        table_file = write_tmp_file(
            "outputs_direct.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp\n"
            f"sys1,{tmp_path}/ha.log,{tmp_path}/a.log,"
            f"{tmp_path}/ha_sp.log,{tmp_path}/a_sp.log\n",
        )

        class FakeOutput:
            @classmethod
            def compute_pka(cls, **kwargs):
                assert kwargs["ha_gas_file"] == f"{tmp_path}/ha.log"
                assert kwargs["scheme"] == "direct"
                assert kwargs["delta_G_proton"] == -265.9
                return {
                    "pKa": 4.5,
                    "delta_G_diss_kcal_mol": 6.1,
                    "delta_G_soln_kcal_mol": 6.1,
                }

        pka_table = PKaOutputTable.from_file(str(table_file))
        pka_table.prepare(check_file_exists=True, scheme="direct")
        results = pka_table.run_pka(
            output_cls=FakeOutput,
            scheme="direct",
            delta_G_proton=-265.9,
        )

        assert results == [
            {
                "pKa": 4.5,
                "delta_G_diss_kcal_mol": 6.1,
                "delta_G_soln_kcal_mol": 6.1,
                "basename": "sys1",
            }
        ]

    def test_parse_pka_output_table_missing_basename_column(
        self, write_tmp_file
    ):
        from chemsmart.utils.datasets import PKaOutputTable

        table_file = write_tmp_file(
            "output_table.csv", "ha_gas,a_gas\na.log,b.log\n"
        )

        with pytest.raises(
            ValueError, match="missing required column: basename"
        ):
            PKaOutputTable.parse_pka_output_table(table_file)

    def test_compute_pka_from_output_table_direct_requires_delta_g_proton(
        self,
    ):
        from chemsmart.utils.datasets import PKaOutputTable

        with pytest.raises(ValueError, match="delta_G_proton is required"):
            PKaOutputTable.compute_pka_from_output_table(
                entries=[],
                output_cls=lambda **kwargs: {},
                scheme="direct",
                delta_G_proton=None,
            )

    def test_compute_pka_from_output_table_unsupported_scheme(self):
        from chemsmart.utils.datasets import PKaOutputTable

        entry = {
            "ha_gas": "a.log",
            "a_gas": "b.log",
            "ha_sp": "c.log",
            "a_sp": "d.log",
            "basename": "sys1",
        }
        with pytest.raises(ValueError, match="Unsupported pKa analysis"):
            PKaOutputTable.compute_pka_from_output_table(
                entries=[entry],
                output_cls=lambda **kwargs: {},
                scheme="bogus",
            )

    def test_pka_scheme_delta_g_key_none_scheme(self):
        from chemsmart.utils.datasets import PKaOutputTable

        assert PKaOutputTable.pka_scheme_delta_g_key(None) is None

    def test_pka_scheme_delta_g_value_falls_back_to_soln_key(self):
        """When neither an explicit scheme nor a "scheme" key on the
        result resolves to a known ΔG key, falls back to trying
        delta_G_diss_kcal_mol then delta_G_soln_kcal_mol directly."""
        from chemsmart.utils.datasets import PKaOutputTable

        result = {"delta_G_soln_kcal_mol": 7.2}
        assert (
            PKaOutputTable.pka_scheme_delta_g_value(result, scheme=None) == 7.2
        )

    def test_format_pka_batch_results_table_infers_scheme_from_results(self):
        from chemsmart.utils.datasets import PKaOutputTable

        entries = [{"basename": "sys1"}]
        results = [
            {
                "scheme": "direct",
                "pKa": 4.5,
                "delta_G_diss_kcal_mol": 6.1,
            }
        ]
        table_text = PKaOutputTable.format_pka_batch_results_table(
            entries, results, temperature=298.15, pressure=1.0, scheme=None
        )
        assert "Direct Dissociation" in table_text

    def test_scheme_batch_header_none_scheme(self):
        from chemsmart.utils.datasets import PKaOutputTable

        assert PKaOutputTable._scheme_batch_header(None) == "Batch pKa Results"

    def test_is_submission_table_false_for_falsy_path(self):
        from chemsmart.utils.datasets import PKaTableEntry

        assert PKaTableEntry.is_submission_table(None) is False
        assert PKaTableEntry.is_submission_table("") is False

    def test_is_submission_table_false_for_cdx_extension(self):
        from chemsmart.utils.datasets import PKaTableEntry

        assert PKaTableEntry.is_submission_table("mol.cdx") is False
        assert PKaTableEntry.is_submission_table("mol.cdxml") is False

    def test_is_submission_table_true_for_valid_table(self, write_tmp_file):
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = write_tmp_file(
            "molecules.txt",
            "filepath proton_index charge multiplicity\nmol1.xyz 10 0 1\n",
        )
        assert PKaTableEntry.is_submission_table(table_file) is True

    def test_is_submission_table_false_on_parse_failure(self, tmp_path):
        from chemsmart.utils.datasets import PKaTableEntry

        table_file = tmp_path / "nonexistent.txt"
        assert PKaTableEntry.is_submission_table(str(table_file)) is False

    def test_pka_output_table_iter(self):
        from chemsmart.utils.datasets import (
            PKaOutputTable,
            PKaOutputTableEntry,
        )

        entry = PKaOutputTableEntry({"basename": "sys1"})
        table = PKaOutputTable(entries=[entry], source_path="table.csv")
        assert list(iter(table)) == [entry]


class TestFileCache:
    """file_cache had no existing coverage anywhere."""

    def test_no_file_arguments_bypasses_caching(self):
        calls = []

        @file_cache()
        def add(a, b):
            calls.append((a, b))
            return a + b

        assert add(1, 2) == 3
        assert add(1, 2) == 3
        # every call actually invokes the function since there are no
        # file-path arguments to key the cache on
        assert len(calls) == 2

    def test_caches_result_for_unchanged_file(self, write_tmp_file):
        calls = []
        path = write_tmp_file("f.txt", "hello")

        @file_cache()
        def read_it(filepath):
            calls.append(filepath)
            with open(filepath, encoding="utf-8") as f:
                return f.read()

        assert read_it(path) == "hello"
        assert read_it(path) == "hello"
        assert len(calls) == 1

    def test_copy_result_true_prevents_cache_pollution(self, write_tmp_file):
        path = write_tmp_file("f.txt", "x")

        @file_cache(copy_result=True)
        def get_list(filepath):
            return [1, 2, 3]

        first = get_list(path)
        first.append(999)
        second = get_list(path)
        assert second == [1, 2, 3]

    def test_copy_result_false_leaks_mutations_into_cache(
        self, write_tmp_file
    ):
        path = write_tmp_file("f.txt", "x")

        @file_cache(copy_result=False)
        def get_list(filepath):
            return [1, 2, 3]

        first = get_list(path)
        first.append(999)
        second = get_list(path)
        assert second == [1, 2, 3, 999]

    def test_unwraps_staticmethod(self, write_tmp_file):
        path = write_tmp_file("f.txt", "x")
        calls = []

        class Foo:
            @file_cache()
            @staticmethod
            def bar(filepath):
                calls.append(filepath)
                return "result"

        assert Foo.bar(path) == "result"
        assert Foo.bar(path) == "result"
        assert len(calls) == 1

    def test_rejects_classmethod(self):
        with pytest.raises(
            ValueError, match="Unable to use this with classmethod"
        ):

            class Baz:
                @file_cache()
                @classmethod
                def qux(cls, x):
                    return x

    def test_recently_modified_integer_mtime_uses_content_hash(self, tmp_path):
        """When a file's mtime is a whole number of seconds and was
        modified recently, the cache key falls back to a content hash
        instead of the raw mtime (guards against low-resolution
        filesystem timestamps within the same second)."""
        path = write_text_file(tmp_path / "f.txt", "hello")
        # force an integer mtime so the hash-based branch is taken
        now_int = int(time.time())
        os.utime(str(path), (now_int, now_int))
        calls = []

        @file_cache()
        def read_it(filepath):
            calls.append(filepath)
            with open(filepath, encoding="utf-8") as f:
                return f.read()

        assert read_it(str(path)) == "hello"
        assert read_it(str(path)) == "hello"
        assert len(calls) == 1

        # changing the content (same integer mtime) invalidates the cache
        os.utime(str(path), (now_int, now_int))
        path.write_text("changed", encoding="utf-8")
        os.utime(str(path), (now_int, now_int))
        assert read_it(str(path)) == "changed"
        assert len(calls) == 2

    def test_non_file_string_argument_is_ignored_for_cache_key(
        self, write_tmp_file
    ):
        """A plain string argument that is not an existing file path
        (e.g. a mode flag) must be skipped when collecting
        cache-key filenames, not treated as a file."""
        path = write_tmp_file("f.txt", "hello")
        calls = []

        @file_cache()
        def read_it(filepath, mode):
            calls.append((filepath, mode))
            with open(filepath, encoding="utf-8") as f:
                return f.read()

        assert read_it(path, "text") == "hello"
        assert read_it(path, "text") == "hello"
        assert len(calls) == 1


class TestConvertListToFrozenList:
    def test_gaussian_frozen_list_is_1_indexed(self):
        molecule = SimpleNamespace(chemical_symbols=["C", "H", "H", "H"])
        assert convert_list_to_gaussian_frozen_list([1, 3], molecule) == [
            -1,
            0,
            -1,
            0,
        ]

    def test_orca_frozen_list_is_0_indexed(self):
        molecule = SimpleNamespace(chemical_symbols=["C", "H", "H", "H"])
        assert convert_list_to_orca_frozen_list([0, 2], molecule) == [
            -1,
            0,
            -1,
            0,
        ]


class TestOrderedSet:
    """Tests for the OrderedSet class."""

    def test_empty_initialization(self):
        """Test that empty OrderedSet initializes correctly."""
        os_empty = OrderedSet()
        assert len(os_empty) == 0
        assert list(os_empty) == []

    def test_initialization_with_iterable(self):
        """Test initialization with an iterable."""
        os_init = OrderedSet([1, 2, 3])
        assert len(os_init) == 3
        assert list(os_init) == [1, 2, 3]

    def test_initialization_removes_duplicates(self):
        """Test that initialization removes duplicates."""
        os_dup = OrderedSet([1, 2, 2, 3, 1])
        assert len(os_dup) == 3
        assert list(os_dup) == [1, 2, 3]

    def test_add_new_item(self):
        """Test adding a new item."""
        os_add = OrderedSet()
        os_add.add(1)
        os_add.add(2)
        assert list(os_add) == [1, 2]

    def test_add_duplicate_item(self):
        """Test adding a duplicate item."""
        os_add = OrderedSet([1, 2])
        os_add.add(1)
        assert list(os_add) == [1, 2]

    def test_remove_existing_item(self):
        """Test removing an existing item."""
        os_rem = OrderedSet([1, 2, 3])
        os_rem.remove(2)
        assert list(os_rem) == [1, 3]

    def test_remove_non_existing_item(self):
        """Test removing a non-existing item does nothing."""
        os_rem = OrderedSet([1, 2, 3])
        os_rem.remove(5)  # Should not raise error
        assert list(os_rem) == [1, 2, 3]

    def test_contains(self):
        """Test __contains__ method."""
        os_con = OrderedSet([1, 2, 3])
        assert 1 in os_con
        assert 5 not in os_con

    def test_len(self):
        """Test __len__ method."""
        os_len = OrderedSet([1, 2, 3, 4, 5])
        assert len(os_len) == 5

    def test_iteration(self):
        """Test iteration preserves order."""
        items = [3, 1, 4, 1, 5, 9, 2, 6]
        os_iter = OrderedSet(items)
        expected = [3, 1, 4, 5, 9, 2, 6]  # Duplicates removed
        assert list(os_iter) == expected


class TestIsFloat:
    """Tests for the is_float function."""

    def test_float_string(self):
        """Test that float strings are recognized."""
        assert is_float("3.14") is True
        assert is_float("-2.5") is True
        assert is_float("1e-10") is True
        assert is_float("1.5E+3") is True

    def test_integer_string_not_float(self):
        """Test that integer strings are not recognized as floats."""
        assert is_float("123") is False
        assert is_float("-456") is False
        assert is_float("0") is False

    def test_non_numeric_string(self):
        """Test that non-numeric strings return False."""
        assert is_float("abc") is False
        assert is_float("1.2.3") is False
        assert is_float("") is False


class TestStripOutComments:
    """Tests for the strip_out_comments function."""

    def test_single_line_with_comment(self):
        """Test stripping comment from single line."""
        result = strip_out_comments("code # comment")
        assert result == "code"

    def test_multiple_lines_with_comments(self):
        """Test stripping comments from multiple lines."""
        input_str = "line1 # comment1\nline2 # comment2\nline3"
        result = strip_out_comments(input_str)
        assert result == "line1\nline2\nline3"

    def test_no_comments(self):
        """Test string without comments."""
        input_str = "no comments here"
        result = strip_out_comments(input_str)
        assert result == "no comments here"

    def test_empty_string(self):
        """Test empty string."""
        assert strip_out_comments("") == ""

    def test_only_comment(self):
        """Test line with only a comment."""
        result = strip_out_comments("# only comment")
        assert result == ""


class TestContentBlocksByParagraph:
    """Tests for the content_blocks_by_paragraph function."""

    def test_single_block(self):
        """Test single block without empty lines."""
        string_list = ["line1", "line2", "line3"]
        result = content_blocks_by_paragraph(string_list)
        assert result == [["line1", "line2", "line3"]]

    def test_two_blocks(self):
        """Test two blocks separated by empty line."""
        string_list = ["line1", "line2", "", "line3", "line4"]
        result = content_blocks_by_paragraph(string_list)
        assert result == [["line1", "line2"], ["line3", "line4"]]

    def test_multiple_empty_lines(self):
        """Test multiple consecutive empty lines."""
        string_list = ["line1", "", "", "line2"]
        result = content_blocks_by_paragraph(string_list)
        assert result == [["line1"], ["line2"]]

    def test_empty_list(self):
        """Test empty input list."""
        result = content_blocks_by_paragraph([])
        assert result == []


class TestWriteListOfListsAsString:
    """Tests for
    write_list_of_lists_as_a_string_with_empty_line_between_lists."""

    def test_single_list(self):
        """Test single list."""
        list_of_lists = [["a", "b"]]
        result = write_list_of_lists_as_a_string_with_empty_line_between_lists(
            list_of_lists
        )
        assert result == "a\nb\n"

    def test_two_lists(self):
        """Test two lists with empty line between."""
        list_of_lists = [["a", "b"], ["c", "d"]]
        result = write_list_of_lists_as_a_string_with_empty_line_between_lists(
            list_of_lists
        )
        assert result == "a\nb\n\nc\nd\n"

    def test_empty_list_of_lists(self):
        """Test empty list of lists."""
        result = write_list_of_lists_as_a_string_with_empty_line_between_lists(
            []
        )
        assert result == ""


class TestParseQMMMScaleFactors:
    def test_list_and_tuple_keys(self):
        assert parse_qmmm_scale_factors("{[3, 4]: [0.709]}") == {
            (3, 4): [0.709]
        }
        assert parse_qmmm_scale_factors("{(3, 4): [0.709, 0.709]}") == {
            (3, 4): [0.709, 0.709]
        }
        existing = {(5, 6): [0.7]}
        assert parse_qmmm_scale_factors(existing) is existing


class TestConvertStringIndex:
    """Tests for convert_string_index_from_1_based_to_0_based."""

    def test_positive_integer(self):
        """Test positive integer conversion."""
        result = convert_string_index_from_1_based_to_0_based("5")
        assert result == 4

    def test_negative_integer(self):
        """Test negative integer stays the same."""
        result = convert_string_index_from_1_based_to_0_based("-1")
        assert result == -1

    def test_zero_raises_error(self):
        """Test that zero raises error."""
        with pytest.raises(ValueError):
            convert_string_index_from_1_based_to_0_based("0")

    def test_actual_int_positive_converted(self):
        """Passing a real int (not a numeric string) takes the direct
        int branch rather than the string parser."""
        assert convert_string_index_from_1_based_to_0_based(5) == 4

    def test_actual_int_negative_returned_as_is(self):
        assert convert_string_index_from_1_based_to_0_based(-2) == -2

    def test_actual_int_zero_raises_error(self):
        with pytest.raises(ValueError, match="out of range"):
            convert_string_index_from_1_based_to_0_based(0)

    def test_slice_passed_through_unchanged(self):
        s = slice(1, 5, 2)
        assert convert_string_index_from_1_based_to_0_based(s) is s

    def test_invalid_type_raises_value_error(self):
        with pytest.raises(ValueError, match="Invalid index type"):
            convert_string_index_from_1_based_to_0_based(1.5)


class TestReturnObjectsFromStringIndex:
    """Tests for the return_objects_from_string_index function."""

    def test_single_index(self):
        """Test single index."""
        objects = ["a", "b", "c", "d"]
        result = return_objects_from_string_index(objects, "2")
        assert result == "b"  # 2 -> index 1 (0-based)

    def test_negative_index(self):
        """Test negative index."""
        objects = ["a", "b", "c", "d"]
        result = return_objects_from_string_index(objects, "-1")
        assert result == "d"

    def test_slice_index(self):
        """Test slice index."""
        objects = ["a", "b", "c", "d"]
        result = return_objects_from_string_index(objects, "1:3")
        assert result == ["a", "b"]

    def test_list_index(self):
        """A comma-separated index string resolves to a list of
        indices, selecting multiple objects at once."""
        objects = ["a", "b", "c", "d"]
        result = return_objects_from_string_index(objects, "1,3")
        assert result == ["a", "c"]


class TestGetPrependStringForModred:
    """Tests for the get_prepend_string_for_modred function."""

    def test_bond_two_atoms(self):
        """Test bond (2 atoms) returns 'B'."""
        result = get_prepend_string_for_modred([1, 2])
        assert result == "B"

    def test_angle_three_atoms(self):
        """Test angle (3 atoms) returns 'A'."""
        result = get_prepend_string_for_modred([1, 2, 3])
        assert result == "A"

    def test_dihedral_four_atoms(self):
        """Test dihedral (4 atoms) returns 'D'."""
        result = get_prepend_string_for_modred([1, 2, 3, 4])
        assert result == "D"

    def test_invalid_length_raises_error(self):
        """Test invalid length raises error."""
        with pytest.raises(ValueError):
            get_prepend_string_for_modred([1])
        with pytest.raises(ValueError):
            get_prepend_string_for_modred([1, 2, 3, 4, 5])


class TestConvertModredListToString:
    """Tests for the convert_modred_list_to_string function."""

    def test_simple_list(self):
        """Test simple list conversion."""
        result = convert_modred_list_to_string([1, 2, 3])
        assert result == "1 2 3"

    def test_single_item(self):
        """Test single item list."""
        result = convert_modred_list_to_string([5])
        assert result == "5"


class TestGetPrependStringListFromModredFreeFormat:
    """Tests for get_prepend_string_list_from_modred_free_format."""

    def test_list_of_lists(self):
        """Test list of lists input."""
        result = get_prepend_string_list_from_modred_free_format(
            [[1, 2], [3, 4, 5]], program="gaussian"
        )
        assert result == ["B 1 2", "A 3 4 5"]

    def test_single_list(self):
        """Test single list input."""
        result = get_prepend_string_list_from_modred_free_format(
            [1, 2, 3, 4], program="gaussian"
        )
        assert result == ["D 1 2 3 4"]

    def test_orca_program_0_indexed(self):
        """Test ORCA uses 0-indexed."""
        result = get_prepend_string_list_from_modred_free_format(
            [1, 2], program="orca"
        )
        assert result == ["B 0 1"]

    def test_invalid_input_raises_error(self):
        """Test invalid input raises error."""
        with pytest.raises(ValueError):
            get_prepend_string_list_from_modred_free_format("not a list")

    def test_list_of_lists_orca_program_0_indexed(self):
        result = get_prepend_string_list_from_modred_free_format(
            [[1, 2], [3, 4]], program="orca"
        )
        assert result == ["B 0 1", "B 2 3"]

    def test_list_of_lists_invalid_program_raises_value_error(self):
        with pytest.raises(ValueError, match="Program type should be"):
            get_prepend_string_list_from_modred_free_format(
                [[1, 2]], program="invalid"
            )

    def test_single_list_invalid_program_crashes_with_unboundlocalerror(self):
        """Documents BUGS_FOUND.md #49: unlike the list-of-lists branch,
        the single-list branch has no final else-raise for an
        unrecognized program, so it crashes with UnboundLocalError
        instead of a clear ValueError."""
        with pytest.raises(UnboundLocalError):
            get_prepend_string_list_from_modred_free_format(
                [1, 2], program="invalid"
            )

    def test_neither_list_of_lists_nor_int_list_returns_empty(self):
        """Neither the list-of-lists nor single-int-list branch
        matches (e.g. a list of strings), so nothing is appended."""
        assert (
            get_prepend_string_list_from_modred_free_format(["a", "b"]) == []
        )


class TestGetValueByNumber:
    def test_returns_value_for_matching_key_number(self):
        data = {"atom1": "C", "atom2": "H", "atom10": "O"}
        assert get_value_by_number(2, data) == "H"
        assert get_value_by_number(10, data) == "O"

    def test_returns_none_when_no_key_matches(self):
        data = {"atom1": "C", "atom2": "H"}
        assert get_value_by_number(99, data) is None


class TestGetKeyByValueAndNumber:
    def test_returns_key_matching_both_value_and_number(self):
        data = {"charge1": 0, "charge2": 1, "charge3": 0}
        assert get_key_by_value_and_number(1, 2, data) == "charge2"

    def test_returns_none_when_value_does_not_match(self):
        data = {"charge1": 0, "charge2": 1}
        assert get_key_by_value_and_number(99, 2, data) is None

    def test_returns_none_when_number_does_not_match(self):
        data = {"charge1": 0, "charge2": 1}
        assert get_key_by_value_and_number(1, 99, data) is None

    def test_skips_keys_with_no_trailing_number(self):
        data = {"nonumberkey": 0, "charge2": 1}
        assert get_key_by_value_and_number(1, 2, data) == "charge2"


class TestTwoFilesHaveSimilarContents:
    """Tests for the two_files_have_similar_contents function."""

    def test_identical_files(self):
        """Test identical files return True."""
        with (
            tempfile.NamedTemporaryFile(
                mode="w", delete=False, encoding="utf-8"
            ) as f1,
            tempfile.NamedTemporaryFile(
                mode="w", delete=False, encoding="utf-8"
            ) as f2,
        ):
            f1.write("line1\nline2\n")
            f2.write("line1\nline2\n")
            f1.flush()
            f2.flush()
            temp_name1 = f1.name
            temp_name2 = f2.name

        result = two_files_have_similar_contents(temp_name1, temp_name2)
        assert result is True

        os.unlink(temp_name1)
        os.unlink(temp_name2)

    def test_different_files(self):
        """Test different files return False."""
        with (
            tempfile.NamedTemporaryFile(
                mode="w", delete=False, encoding="utf-8"
            ) as f1,
            tempfile.NamedTemporaryFile(
                mode="w", delete=False, encoding="utf-8"
            ) as f2,
        ):
            f1.write("line1\nline2\n")
            f2.write("line1\nline3\n")
            f1.flush()
            f2.flush()
            temp_name1 = f1.name
            temp_name2 = f2.name

        result = two_files_have_similar_contents(temp_name1, temp_name2)
        assert result is False

        os.unlink(temp_name1)
        os.unlink(temp_name2)

    def test_with_ignored_string(self):
        """Test with ignored string."""
        with (
            tempfile.NamedTemporaryFile(
                mode="w", delete=False, encoding="utf-8"
            ) as f1,
            tempfile.NamedTemporaryFile(
                mode="w", delete=False, encoding="utf-8"
            ) as f2,
        ):
            f1.write("line1\ntimestamp: 12345\n")
            f2.write("line1\ntimestamp: 67890\n")
            f1.flush()
            f2.flush()
            temp_name1 = f1.name
            temp_name2 = f2.name

        result = two_files_have_similar_contents(
            temp_name1, temp_name2, ignored_string="timestamp"
        )
        assert result is True

        os.unlink(temp_name1)
        os.unlink(temp_name2)


class TestTwoListsHaveSimilarContents:
    """Tests for the two_lists_have_similar_contents function."""

    def test_identical_lists(self):
        """Test identical lists return True."""
        list1 = ["a", "b", "c"]
        list2 = ["a", "b", "c"]
        assert two_lists_have_similar_contents(list1, list2) is True

    def test_different_lists(self):
        """Test different lists return False."""
        list1 = ["a", "b", "c"]
        list2 = ["a", "b", "d"]
        assert two_lists_have_similar_contents(list1, list2) is False

    def test_different_lengths(self):
        """Test lists with different lengths return False."""
        list1 = ["a", "b"]
        list2 = ["a", "b", "c"]
        assert two_lists_have_similar_contents(list1, list2) is False

    def test_with_ignore_string(self):
        """Test with ignored string."""
        list1 = ["a", "timestamp: 123", "c"]
        list2 = ["a", "timestamp: 456", "c"]
        assert (
            two_lists_have_similar_contents(
                list1, list2, ignore_string="timestamp"
            )
            is True
        )


class TestUpdateDictWithExistingKeys:
    """Tests for the update_dict_with_existing_keys function."""

    def test_update_existing_keys(self):
        """Test updating existing keys."""
        dict1 = {"a": 1, "b": 2}
        dict2 = {"a": 10}
        result = update_dict_with_existing_keys(dict1, dict2)
        assert result == {"a": 10, "b": 2}

    def test_non_existing_key_raises_error(self):
        """Test non-existing key raises error."""
        dict1 = {"a": 1}
        dict2 = {"b": 2}
        with pytest.raises(ValueError):
            update_dict_with_existing_keys(dict1, dict2)


class TestIterativeCompare:
    """Tests for the iterative_compare function."""

    def test_removes_duplicates(self):
        """Test that duplicates are removed."""
        result = iterative_compare([1, 2, 2, 3, 1])
        assert result == [1, 2, 3]

    def test_preserves_order(self):
        """Test that order is preserved."""
        result = iterative_compare([3, 1, 4, 1, 5])
        assert result == [3, 1, 4, 5]

    def test_empty_list(self):
        """Test empty list returns empty."""
        result = iterative_compare([])
        assert result == []

    def test_non_list_truthy_input_returns_none(self):
        """A truthy but non-list input (e.g. a tuple) skips the
        isinstance(list) guard entirely, implicitly returning None."""
        assert iterative_compare((1, 2, 3)) is None
        assert iterative_compare("abc") is None


class TestKabschAlign:
    """Tests for the kabsch_align function."""

    def test_identical_structures(self):
        """Test alignment of identical structures."""
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
        Q = P.copy()
        p_aligned, q_aligned, R, t, rmsd = kabsch_align(P, Q)
        assert np.isclose(rmsd, 0, atol=1e-10)

    def test_translated_structure(self):
        """Test alignment of translated structure."""
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
        Q = P + np.array([5, 5, 5])
        p_aligned, q_aligned, R, t, rmsd = kabsch_align(P, Q)
        assert np.isclose(rmsd, 0, atol=1e-10)

    def test_rotated_structure(self):
        """Test alignment of rotated structure."""
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
        # 90 degree rotation around z-axis
        R_rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        Q = np.dot(P, R_rot.T)
        p_aligned, q_aligned, R, t, rmsd = kabsch_align(P, Q)
        assert np.isclose(rmsd, 0, atol=1e-5)

    def test_dimension_mismatch_raises_error(self):
        """Test that dimension mismatch raises error."""
        P = np.array([[0, 0, 0], [1, 0, 0]])
        Q = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
        with pytest.raises(AssertionError):
            kabsch_align(P, Q)

    def test_reflected_structure_corrects_to_proper_rotation(self):
        """When P and Q are mirror images of each other, the raw SVD
        solution is an improper rotation (det < 0); the function must
        flip the last row of Vt to recover a proper (det == 1)
        rotation matrix."""
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
        Q = P.copy()
        Q[:, 2] *= -1
        _, _, R, _, _ = kabsch_align(P, Q)
        assert np.isclose(np.linalg.det(R), 1.0)


class TestKabschAlign2:
    """Tests for the kabsch_align2 function."""

    def test_identical_structures(self):
        """Test alignment of identical structures."""
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float)
        Q = P.copy()
        aligned_P, Q_out, R, t, rmsd = kabsch_align2(P, Q)
        assert np.isclose(rmsd, 0, atol=1e-10)

    def test_reflected_structure_corrects_to_proper_rotation(self):
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
        Q = P.copy()
        Q[:, 2] *= -1
        _, _, R, _, _ = kabsch_align2(P, Q)
        assert np.isclose(np.linalg.det(R), 1.0)


class TestSearchFile:
    """search_file had no test coverage at all."""

    def test_finds_existing_file(self, tmp_path, monkeypatch):
        from chemsmart.utils.utils import search_file

        monkeypatch.chdir(tmp_path)
        write_text_file(tmp_path / "subdir" / "myfile.txt", "hello")

        path, directory = search_file("myfile.txt")
        assert path == os.path.join(".", "subdir", "myfile.txt")
        assert directory == os.path.join(".", "subdir")

    def test_returns_none_none_when_not_found(self, tmp_path, monkeypatch):
        from chemsmart.utils.utils import search_file

        monkeypatch.chdir(tmp_path)
        assert search_file("nonexistent.txt") == (None, None)

    def test_skips_other_files_before_a_deeper_match(
        self, tmp_path, monkeypatch
    ):
        from chemsmart.utils.utils import search_file

        monkeypatch.chdir(tmp_path)
        write_text_file(tmp_path / "notes.txt", "x")
        write_text_file(tmp_path / "sub" / "target.xyz", "x")

        path, directory = search_file("target.xyz")
        assert path == os.path.join(".", "sub", "target.xyz")
        assert directory == os.path.join(".", "sub")

    def test_matches_wildcards_like_find(self, tmp_path, monkeypatch):
        from chemsmart.utils.utils import search_file

        monkeypatch.chdir(tmp_path)
        write_text_file(tmp_path / "b" / "mol_2.xyz", "x")
        write_text_file(tmp_path / "a" / "mol_1.xyz", "x")
        write_text_file(tmp_path / "a" / "other.txt", "x")

        path, directory = search_file("mol_*.xyz")
        # Directories are searched in sorted order, so the result is stable.
        assert path == os.path.join(".", "a", "mol_1.xyz")
        assert directory == os.path.join(".", "a")


class TestExtractNumber:
    """Tests for the extract_number function."""

    def test_extract_simple_number(self):
        """Test extracting simple number."""
        assert extract_number("c123") == 123
        assert extract_number("c1") == 1

    def test_extract_number_with_asterisk(self):
        """Test extracting number with asterisk."""
        assert extract_number("c456*") == 456

    def test_no_number_returns_inf(self):
        """Test no number returns infinity."""
        assert extract_number("abc") == float("inf")


@pytest.mark.usefixtures("clear_irmsd_env")
class TestFindIrmsdCommand:
    """find_irmsd_command had no direct unit coverage of its own --
    only used as a skip-condition/mocked target elsewhere. Covers its
    IRMSD_PATH / IRMSD_CONDA_ENV / PATH-fallback priority chain."""

    def test_irmsd_path_env_var_takes_priority(self, tmp_path, monkeypatch):
        from chemsmart.utils.utils import find_irmsd_command

        exe = tmp_path / "irmsd"
        make_executable_file(exe)
        monkeypatch.setenv("IRMSD_PATH", str(exe))

        assert find_irmsd_command() == str(exe)

    def test_irmsd_path_invalid_falls_through(self, monkeypatch):
        from chemsmart.utils.utils import find_irmsd_command

        monkeypatch.setenv("IRMSD_PATH", "/no/such/irmsd")
        with patch("shutil.which", return_value=None):
            assert find_irmsd_command() is None

    def test_conda_env_found_via_conda_prefix_with_envs_segment(
        self, tmp_path, monkeypatch
    ):
        from chemsmart.utils.utils import find_irmsd_command

        envs_dir = tmp_path / "envs"
        exe = envs_dir / "myenv" / "bin" / "irmsd"
        exe.parent.mkdir(parents=True)
        make_executable_file(exe)

        monkeypatch.setenv("IRMSD_CONDA_ENV", "myenv")
        # CONDA_PREFIX pointing at a sibling env under the same envs/ dir
        monkeypatch.setenv("CONDA_PREFIX", str(envs_dir / "base_env"))

        assert find_irmsd_command() == str(exe)

    def test_conda_env_found_via_conda_prefix_without_envs_segment(
        self, tmp_path, monkeypatch
    ):
        from chemsmart.utils.utils import find_irmsd_command

        conda_base = tmp_path / "myconda"
        conda_base.mkdir()
        exe = tmp_path / "envs" / "myenv" / "bin" / "irmsd"
        exe.parent.mkdir(parents=True)
        make_executable_file(exe)

        monkeypatch.setenv("IRMSD_CONDA_ENV", "myenv")
        monkeypatch.setenv("CONDA_PREFIX", str(conda_base))

        assert find_irmsd_command() == str(exe)

    def test_conda_run_fallback_succeeds(self, tmp_path, monkeypatch):
        from chemsmart.utils.utils import find_irmsd_command

        exe = tmp_path / "irmsd"
        make_executable_file(exe)

        monkeypatch.setenv("IRMSD_CONDA_ENV", "somenv")
        with patch("chemsmart.utils.utils.subprocess.run") as mock_run:
            mock_run.return_value.returncode = 0
            mock_run.return_value.stdout = str(exe) + "\n"
            assert find_irmsd_command() == str(exe)

    def test_conda_run_timeout_falls_through_to_path(self, monkeypatch):
        from chemsmart.utils.utils import find_irmsd_command

        monkeypatch.setenv("IRMSD_CONDA_ENV", "somenv")
        with patch(
            "chemsmart.utils.utils.subprocess.run",
            side_effect=subprocess.TimeoutExpired(cmd="x", timeout=10),
        ):
            with patch("shutil.which", return_value="/usr/bin/irmsd"):
                assert find_irmsd_command() == "/usr/bin/irmsd"

    def test_falls_back_to_path_when_no_env_vars_set(self):
        from chemsmart.utils.utils import find_irmsd_command

        with patch("shutil.which", return_value="/usr/bin/irmsd"):
            assert find_irmsd_command() == "/usr/bin/irmsd"

    def test_returns_none_when_nothing_found(self):
        from chemsmart.utils.utils import find_irmsd_command

        with patch("shutil.which", return_value=None):
            assert find_irmsd_command() is None

    def test_conda_prefix_path_missing_falls_through_to_common_locations(
        self, monkeypatch
    ):
        """CONDA_PREFIX resolves to a real directory, but the irmsd
        executable is not actually there -- falls through to the
        hardcoded common conda locations list, which is then also
        exhausted without a match."""
        from chemsmart.utils.utils import find_irmsd_command

        monkeypatch.setenv("IRMSD_CONDA_ENV", "myenv")
        monkeypatch.setenv("CONDA_PREFIX", "/some/envs/base_env")
        with patch("chemsmart.utils.utils.subprocess.run") as mock_run:
            mock_run.return_value.returncode = 1
            mock_run.return_value.stdout = ""
            with patch("shutil.which", return_value=None):
                assert find_irmsd_command() is None

    def test_conda_run_succeeds_but_path_not_executable_falls_through(
        self, monkeypatch
    ):
        """conda run reports success and prints a path, but that path
        does not actually exist/is not executable -- falls through to
        the PATH fallback instead of returning it."""
        from chemsmart.utils.utils import find_irmsd_command

        monkeypatch.setenv("IRMSD_CONDA_ENV", "somenv")
        with patch("chemsmart.utils.utils.subprocess.run") as mock_run:
            mock_run.return_value.returncode = 0
            mock_run.return_value.stdout = "/no/such/irmsd\n"
            with patch("shutil.which", return_value=None):
                assert find_irmsd_command() is None

    def test_found_via_common_conda_locations_list(self, monkeypatch):
        """No CONDA_PREFIX set, but the irmsd executable happens to
        exist under one of the hardcoded common conda install
        locations."""
        from chemsmart.utils.utils import find_irmsd_command

        monkeypatch.setenv("IRMSD_CONDA_ENV", "myenv")
        target = os.path.join(
            os.path.expanduser("~/anaconda3"), "envs", "myenv", "bin", "irmsd"
        )

        def fake_isfile(path):
            return path == target

        def fake_access(path, mode):
            return path == target

        with patch("os.path.isfile", side_effect=fake_isfile):
            with patch("os.access", side_effect=fake_access):
                assert find_irmsd_command() == target


class TestSplineData:
    def test_interpolates_and_sorts_by_x(self):
        from chemsmart.utils.utils import spline_data

        # deliberately out of order to exercise the sort-by-x-value step
        x = [3, 0, 1, 4, 2]
        y = [9, 0, 1, 16, 4]
        new_x, new_y = spline_data(x, y, new_length=5)
        assert len(new_x) == 5
        assert new_x[0] == 0
        assert new_x[-1] == 4
        # y = x^2, so the spline should closely reproduce known points
        assert new_y[0] == pytest.approx(0, abs=1e-6)
        assert new_y[-1] == pytest.approx(16, abs=1e-6)


class TestToGraphWrapper:
    def test_delegates_to_molecule_to_graph(self):
        from unittest.mock import MagicMock

        from chemsmart.utils.utils import to_graph_wrapper

        mol = MagicMock()
        mol.to_graph.return_value = "graph-result"
        result = to_graph_wrapper(mol, bond_cutoff_buffer=0.1, adjust_H=False)
        assert result == "graph-result"
        mol.to_graph.assert_called_once_with(
            bond_cutoff_buffer=0.1, adjust_H=False
        )


class TestSafeMinLengths:
    def test_returns_minimum_length_ignoring_none(self):
        from chemsmart.utils.utils import safe_min_lengths

        assert safe_min_lengths([1, 2, 3], [1, 2], None) == 2

    def test_returns_zero_when_all_none(self):
        from chemsmart.utils.utils import safe_min_lengths

        assert safe_min_lengths(None, None) == 0


class TestConvertStringToSlices:
    def test_mixed_ranges_and_single_indices(self):
        from chemsmart.utils.utils import convert_string_to_slices

        result = convert_string_to_slices("[1-3, 6-9, 7, 8, 10]")
        assert result == ["0:3", "5:9", 6, 7, 9]

    def test_single_index_only(self):
        from chemsmart.utils.utils import convert_string_to_slices

        assert convert_string_to_slices("5") == [4]


class TestIsIntAndIsNumber:
    @pytest.mark.parametrize(
        "value,expected_int,expected_number",
        [
            (4, True, True),
            (0, True, True),
            (-1, True, True),
            (4.0, False, True),
            (4.5, False, True),
            (float("nan"), False, True),
            (np.int64(4), False, False),
            (True, False, False),
            (False, False, False),
            ("4", False, False),
            ("4.5", False, False),
            (None, False, False),
            ([4], False, False),
        ],
    )
    def test_checks_type_and_rejects_booleans(
        self, value, expected_int, expected_number
    ):
        assert is_int(value) is expected_int
        assert is_number(value) is expected_number


class TestPositiveIntOrNone:
    @pytest.mark.parametrize(
        "value,expected",
        [
            (4, 4),
            ("4", 4),
            (" 4 ", 4),
            (0, None),
            ("0", None),
            (-1, None),
            ("-1", None),
            (None, None),
            ("", None),
            ("abc", None),
            ("2.7", None),
        ],
    )
    def test_returns_positive_int_or_none(self, value, expected):
        assert positive_int_or_none(value) == expected


class TestSumTimeHours:
    @pytest.mark.parametrize(
        "line,expected",
        [
            (" * wall-time:     0 d,  0 h,  1 min, 30.000 sec", 0.025),
            (" *  cpu-time:     1 d,  2 h,  30 min, 0.000 sec", 26.5),
            ("wall-time: 0 d, 0 h, 0 min, 0.000 sec", 0.0),
        ],
    )
    def test_converts_timing_line_to_hours(self, line, expected):
        assert sum_time_hours(line) == pytest.approx(expected)


class TestFormatWalltime:
    @pytest.mark.parametrize(
        "hours,include_seconds,expected",
        [
            (48, True, "48:00:00"),
            (48.0, True, "48:00:00"),
            (1.5, True, "1:30:00"),
            (0.25, True, "0:15:00"),
            (48, False, "48:00"),
            (48.0, False, "48:00"),
            (1.5, False, "1:30"),
            (0.5, False, "0:30"),
        ],
    )
    def test_formats_hours_for_schedulers(
        self, hours, include_seconds, expected
    ):
        from chemsmart.utils.utils import format_walltime

        assert (
            format_walltime(hours, include_seconds=include_seconds) == expected
        )
