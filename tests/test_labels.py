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

    def test_append_label_follows_the_source_before_the_index(self):
        label = JobLabel.from_cli(
            label=None, append_label="tag", source="acid", subcommand="opt"
        )

        assert str(label) == "acid_tag"
        assert str(label.indexed(2)) == "acid_tag_idx2"


class TestSelectedIndex:
    @pytest.mark.parametrize(
        "label, append_label, expected",
        [
            (None, None, "acid_idx2_opt"),
            ("mine", None, "mine_idx2_opt"),
            (None, "tag", "acid_tag_idx2"),
        ],
    )
    def test_index_follows_the_name(self, label, append_label, expected):
        job_label = JobLabel.from_cli(
            label=label,
            append_label=append_label,
            source="acid",
            subcommand="opt",
            index=2,
        )

        assert str(job_label) == expected

    def test_no_index_without_i(self):
        job_label = JobLabel.from_cli(
            label=None, append_label=None, source="acid", subcommand="opt"
        )

        assert str(job_label) == "acid_opt"

    @pytest.mark.parametrize(
        "molecule_indices, expected",
        [(None, None), ([None], None), ([3], 3), ([1, 3], None)],
    )
    def test_selected_index_is_set_for_one_structure_only(
        self, molecule_indices, expected
    ):
        assert JobLabel.selected_index(molecule_indices) == expected


class TestDerivedLabels:
    def test_the_index_follows_the_base(self):
        label = JobLabel(base="acid", subcommand="sp").qualified("smd_water")

        assert str(label.indexed(2)) == "acid_idx2_sp_smd_water"

    @pytest.mark.parametrize(
        ("index", "expected"),
        [
            # the user's base is kept whole, even when it ends in _idx<N>
            (2, "mol_idx2_idx2_opt"),
            (3, "mol_idx2_idx3_opt"),
        ],
    )
    def test_a_base_that_looks_indexed_is_kept(self, index, expected):
        label = JobLabel(base="mol_idx2", subcommand="opt").indexed(index)

        assert str(label) == expected

    def test_different_jobs_get_different_names(self):
        """Structure 2 of ``mol`` and a job the user labelled ``mol_idx2``
        are different jobs, so they must not share outputs."""
        selected = JobLabel(base="mol", subcommand="opt", index=2)
        user_labelled = JobLabel(base="mol_idx2", subcommand="opt")

        assert str(selected) == "mol_idx2_opt"
        assert str(user_labelled) == "mol_idx2_opt"
        assert str(user_labelled.indexed(2)) != str(selected)

    def test_qualified_is_idempotent(self):
        """An array task replays its final label as text and the command
        qualifies it again: that must give the same label."""
        once = JobLabel(base="mols", subcommand="sp", index=1).qualified(
            "gas_phase"
        )
        twice = JobLabel(base=str(once)).qualified("gas_phase")

        assert str(once) == str(twice) == "mols_idx1_sp_gas_phase"

    def test_qualified_matches_whole_parts(self):
        label = JobLabel(base="mol_gas_phases").qualified("gas_phase")

        assert str(label) == "mol_gas_phases_gas_phase"

    def test_with_parts_always_adds(self):
        label = JobLabel(base="a", subcommand="pka", index=3)

        assert str(label.with_parts("pka")) == "a_idx3_pka_pka"

    @pytest.mark.parametrize(
        ("label", "expected"),
        [
            (JobLabel(base="acid", subcommand="ts"), "acid_optts"),
            # only whole parts are renamed
            (JobLabel(base="tests", subcommand="ts"), "tests_optts"),
            # a -l label that names the job type
            (JobLabel(base="acid_ts"), "acid_optts"),
            # the index stays after the base
            (
                JobLabel(base="acid", subcommand="ts", index=1),
                "acid_idx1_optts",
            ),
            (
                JobLabel(base="acid", subcommand="ts", qualifiers=("ts",)),
                "acid_optts_optts",
            ),
            # already renamed: unchanged, as for a replayed array task
            (JobLabel(base="acid_idx1_optts"), "acid_idx1_optts"),
        ],
    )
    def test_replace_part(self, label, expected):
        assert str(label.replace_part("ts", "optts")) == expected

    @pytest.mark.parametrize(
        ("label", "text", "expected"),
        [
            (
                JobLabel(base="water", subcommand="irc", index=2),
                "f",
                "water_idx2_ircf",
            ),
            (
                JobLabel(base="w", subcommand="sp", qualifiers=("smd",)),
                "_x",
                "w_sp_smd_x",
            ),
            (JobLabel(base="water_irc"), "r", "water_ircr"),
            (JobLabel(base="water", subcommand="irc"), "", "water_irc"),
        ],
    )
    def test_extended_appends_to_the_last_part(self, label, text, expected):
        assert str(label.extended(text)) == expected

    def test_indexed_none_removes_the_index(self):
        assert str(JobLabel(base="acid", index=2).indexed(None)) == "acid"
