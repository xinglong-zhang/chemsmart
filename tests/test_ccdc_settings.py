"""Tests for chemsmart.settings.ccdc."""

from pathlib import Path

import pytest

from chemsmart.settings.ccdc import CCDCSection, ccdc_path
from chemsmart.settings.settings import PACKAGED_CONFIG_DIR

TEMPLATE = (Path(PACKAGED_CONFIG_DIR) / "usersettings.yaml").read_text(
    encoding="utf-8"
)


class TestCCDCSection:
    @pytest.mark.parametrize(
        ("text", "is_block"),
        (
            ("CCDC:\n  CSDHOME: /x\n", True),
            ("CCDC:  # mine\n", True),
            ("CCDC: {CSDHOME: /x}\n", False),
        ),
    )
    def test_is_block(self, text, is_block):
        assert CCDCSection.find(text).is_block is is_block

    def test_find_without_a_section(self):
        assert CCDCSection.find("EMAIL: a@b.c\n#CCDC:\n") is None

    def test_missing_lines_stay_with_the_section(self):
        """New lines go before the comment that introduces what follows."""
        section = CCDCSection.find(
            "CCDC:\n    GOLD_DIR: /gold\n#    CCDC_MOGUL_DATA: /mogul\n"
            "\n# my address\nEMAIL: a@b.c\n"
        )

        added = section.add_missing(CCDCSection.find(TEMPLATE))

        assert "CSDHOME" in added
        assert not {"GOLD_DIR", "CCDC_MOGUL_DATA"} & set(added)
        lines = section.text.splitlines()
        assert lines[:4] == [
            "CCDC:",
            "    GOLD_DIR: /gold",
            "    CSDHOME: /path/to/CCDC/ccdc-software",
            "#    CCDC_MOGUL_DATA: /mogul",
        ]
        assert all(line.startswith("#    CCDC_") for line in lines[4:-3])
        assert lines[-3:] == ["", "# my address", "EMAIL: a@b.c"]
        assert section.add_missing(CCDCSection.find(TEMPLATE)) == ()

    def test_missing_lines_as_comments_set_nothing(self):
        section = CCDCSection.find("CCDC:\n  GOLD_DIR: /gold\n")
        added = section.add_missing(CCDCSection.find(TEMPLATE), commented=True)
        assert "CSDHOME" in added
        assert "#  CSDHOME: /path/to/CCDC/ccdc-software" in section.lines
        assert [x for x in section.lines if x.startswith(" ")] == [
            "  GOLD_DIR: /gold"
        ]

    def test_new_section_commented_or_as_in_the_template(self):
        template = CCDCSection.find(TEMPLATE)
        assert template.new_section() in TEMPLATE
        commented = template.new_section(commented=True).splitlines()
        assert commented[0] == "#CCDC:"
        assert all(line.startswith("#  ") for line in commented[1:])
        assert len(commented) == 1 + len(template.keys)

    def test_edits_leave_the_rest_of_the_file(self, tmp_path):
        (tmp_path / "ccdc-data" / "mogul").mkdir(parents=True)
        before, after = "PROJECT: 1\n", "EMAIL: a@b.c\n"
        section = CCDCSection.find(
            before + CCDCSection.find(TEMPLATE).new_section() + after
        )
        folder = str(tmp_path)

        missing = section.fill_placeholders(folder)
        section.set_key("CSDHOME", "/csd")

        mogul = ccdc_path(folder, "/ccdc-data/mogul")
        assert f"  CCDC_MOGUL_DATA: {mogul}" in section.lines  # it exists
        assert missing["GOLD_DIR"].startswith(folder)
        assert "  CSDHOME: /csd" in section.lines
        assert section.text.startswith(before) and section.text.endswith(after)


@pytest.mark.parametrize("folder", ("/opt/ccdc", "/opt/ccdc/"))
def test_ccdc_path_joins_with_one_separator(folder):
    assert ccdc_path(folder, "/ccdc-data") == "/opt/ccdc/ccdc-data"
