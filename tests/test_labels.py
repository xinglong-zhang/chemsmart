"""Tests for :mod:`chemsmart.utils.labels`."""

import pytest

from chemsmart.utils.labels import JobLabel


class TestSourceName:
    @pytest.mark.parametrize(
        ("kwargs", "expected"),
        [
            ({"filename": "/data/my acid.xyz"}, "my acid"),
            ({"ccdc": 123}, "ccdc_123"),
            ({}, "output"),
            ({"default": "crest_output"}, "crest_output"),
            ({"filename": "db.sqlite", "structure_id": "ab12"}, "db_SID-ab12"),
            ({"filename": "db.sqlite", "record_index": 4}, "db_RI-4"),
            # only the first identifier given is used
            (
                {
                    "filename": "db.sqlite",
                    "record_id": "r1",
                    "molecule_id": "m",
                },
                "db_RID-r1",
            ),
        ],
    )
    def test_names_the_input(self, kwargs, expected):
        filename = kwargs.pop("filename", None)
        assert JobLabel.source_name(filename, **kwargs) == expected


class TestFromCli:
    @pytest.mark.parametrize(
        ("label", "append_label", "subcommand", "expected"),
        [
            # default: the input name and the job type
            (None, None, "opt", "acid_opt"),
            (None, None, None, "acid"),
            # -a replaces the job type
            (None, "custom", "opt", "acid_custom"),
            # -l gets the job type unless it already names it
            ("mols", None, "sp", "mols_sp"),
            ("mols_sp", None, "sp", "mols_sp"),
            ("my_opt_run", None, "opt", "my_opt_run"),
            # ... placed before a trailing _qmmm, as in default labels
            ("mols_qmmm", None, "opt", "mols_opt_qmmm"),
            ("qmmm_mols", None, "opt", "qmmm_mols_opt"),
            # labels are made safe for file names
            ("my mol", None, "sp", "my_mol_sp"),
        ],
    )
    def test_assembles_the_label(
        self, label, append_label, subcommand, expected
    ):
        assert (
            str(
                JobLabel.from_cli(
                    label=label,
                    append_label=append_label,
                    source="acid",
                    subcommand=subcommand,
                )
            )
            == expected
        )

    def test_label_and_append_label_are_exclusive(self):
        with pytest.raises(ValueError, match="not both"):
            JobLabel.from_cli(label="a", append_label="b", source="acid")


class TestDerivedLabels:
    def test_parts_are_ordered_with_the_index_last(self):
        label = JobLabel(base="acid", subcommand="sp").qualified("smd_water")

        assert str(label.indexed(2)) == "acid_sp_smd_water_idx2"

    def test_parse_reads_back_the_index(self):
        label = JobLabel.parse("acid_pka_HA_opt_idx12")

        assert (label.base, label.index) == ("acid_pka_HA_opt", 12)
        assert str(label) == "acid_pka_HA_opt_idx12"

    def test_parse_keeps_idx_without_a_number_in_the_name(self):
        assert JobLabel.parse("acid_idx").index is None

    def test_qualified_is_idempotent(self):
        """An array task replays its final label and the command
        qualifies it again: that must give the same label."""
        once = JobLabel.parse("mols_sp_idx1").qualified("gas_phase")
        twice = JobLabel.parse(str(once)).qualified("gas_phase")

        assert str(once) == str(twice) == "mols_sp_gas_phase_idx1"

    def test_qualified_matches_whole_parts(self):
        label = JobLabel.parse("mol_gas_phases").qualified("gas_phase")

        assert str(label) == "mol_gas_phases_gas_phase"

    def test_with_parts_always_adds(self):
        assert str(JobLabel.parse("a_pka_idx3").with_parts("pka")) == (
            "a_pka_pka_idx3"
        )

    @pytest.mark.parametrize(
        ("name", "expected"),
        [
            ("acid_ts", "acid_optts"),
            # only whole parts are renamed
            ("tests_ts", "tests_optts"),
            # already renamed: unchanged, as for a replayed array task
            ("acid_optts_idx1", "acid_optts_idx1"),
        ],
    )
    def test_replace_part(self, name, expected):
        assert str(JobLabel.parse(name).replace_part("ts", "optts")) == (
            expected
        )

    def test_indexed_none_removes_the_index(self):
        assert str(JobLabel.parse("acid_idx2").indexed(None)) == "acid"
