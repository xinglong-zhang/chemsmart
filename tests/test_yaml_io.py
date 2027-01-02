import os

import pytest

from chemsmart.io.yaml import YAMLFile, YAMLSection, update_obstacle
from tests.helpers import write_text_file


class TestYAMLFile:
    def test_server_yaml(self, server_yaml_file):
        assert os.path.exists(server_yaml_file)
        assert os.path.isfile(server_yaml_file)
        server_yaml = YAMLFile(filename=server_yaml_file)
        assert len(server_yaml.yaml_contents_dict) == 5
        assert server_yaml.yaml_contents_dict["SERVER"]["SCHEDULER"] == "PBS"
        assert len(server_yaml.yaml_contents_dict["SERVER"].keys()) == 13
        assert (
            server_yaml.yaml_contents_dict["SERVER"][
                "EXTRA_SCHEDULER_DIRECTIVES"
            ]
            == "#PBS -m abe\n"
        )
        assert list(server_yaml.yaml_contents_dict.keys())[0] == "SERVER"
        assert list(server_yaml.yaml_contents_dict.keys())[1] == "GAUSSIAN"
        assert list(server_yaml.yaml_contents_dict.keys())[2] == "ORCA"
        assert list(server_yaml.yaml_contents_dict.keys())[3] == "XTB"
        assert list(server_yaml.yaml_contents_dict.keys())[4] == "CREST"
        assert (
            server_yaml.yaml_contents_dict["GAUSSIAN"]["EXEFOLDER"]
            == "~/programs/g16"
        )
        assert (
            server_yaml.yaml_contents_dict["ORCA"]["EXEFOLDER"]
            == "~/programs/orca_6_0_0"
        )
        assert server_yaml.yaml_contents_dict["XTB"]["EXEFOLDER"] is None
        assert server_yaml.yaml_contents_dict["CREST"]["EXEFOLDER"] is None


class TestYAMLSection:
    TEXT = (
        "A:\n"
        "  ONE: 1\n"
        "  # TWO: 2\n"
        "  RUN: |  # note\n"
        "    first\n"
        "\n"
        "    # THREE: 3\n"
        "  LAST: 9\n"
        "\n"
        "# about B\n"
        "'B': {X: 1}\n"
        "C:"
    )

    def test_find_stops_at_the_next_section(self):
        section = YAMLSection.find(self.TEXT, "A")
        assert section.lines[0] == "A:"
        assert section.lines[-1] == "# about B"
        assert YAMLSection.find(self.TEXT, "B").lines == ("'B': {X: 1}",)
        assert YAMLSection.find(self.TEXT, "ONE") is None

    def test_properties(self):
        section = YAMLSection.find(self.TEXT, "A")
        assert section.indent == "  "
        assert section.commented_keys == {"TWO", "THREE"}
        assert not section.is_flow
        assert YAMLSection.find(self.TEXT, "B").is_flow
        assert YAMLSection.find(self.TEXT, "C").indent == " " * 4

    def test_literal_block(self):
        section = YAMLSection.find(self.TEXT, "A")
        assert section.literal_block("RUN") == (
            "    first",
            "",
            "    # THREE: 3",
        )
        assert section.literal_block("ONE") == ()

    @pytest.mark.parametrize(
        ("name", "after"),
        (("A", "  LAST: 9\n"), ("B", "'B': {X: 1}\n"), ("C", "C:\n")),
    )
    def test_append_changes_nothing_else(self, name, after):
        section = YAMLSection.find(self.TEXT, name)
        section.append(["# K: 1", "# L: 2"])
        indent = section.indent
        text = self.TEXT + "\n"
        assert section.text == text.replace(
            after, f"{after}{indent}# K: 1\n{indent}# L: 2\n"
        )
        assert section.commented_keys >= {"K", "L"}

    def test_append_puts_the_comment_before_the_indent(self):
        section = YAMLSection.find(self.TEXT, "A")
        section.append(["K: 1"], comment="#")
        assert "  LAST: 9\n#  K: 1\n" in section.text

    def test_replace_literal_block(self):
        section = YAMLSection.find(self.TEXT, "A")
        block = section.literal_block("RUN")
        section.replace_literal_block("RUN", ("    zeroth", *block))
        assert "note\n    zeroth\n    first\n" in section.text
        assert section.literal_block("RUN") == ("    zeroth", *block)
        assert section.lines[-1] == "# about B"
        section.replace_literal_block("RUN", block)
        assert section.text == self.TEXT + "\n"

    def test_own_lines_leave_out_the_comment_of_the_next_section(self):
        section = YAMLSection.find(self.TEXT, "A")
        assert section.own_lines[-1] == "  LAST: 9"

    def test_entry(self):
        section = YAMLSection.find(self.TEXT, "A")
        assert section.entry("ONE").lines == ("  ONE: 1",)
        assert section.entry("RUN").lines == (
            "  RUN: |  # note",
            "    first",
            "",
            "    # THREE: 3",
        )
        assert section.entry("TWO") is None
        assert YAMLSection.find(self.TEXT, "B").entry("X") is None

    def test_append_to_an_entry_stays_within_it(self):
        text = "A:\n  B:\n    X: 1\n\n  C: 2\n"
        entry = YAMLSection.find(text, "A").entry("B")
        entry.append(["Y: 2"])
        assert entry.text == "A:\n  B:\n    X: 1\n    Y: 2\n\n  C: 2\n"

    def test_rename_keeps_the_rest_of_the_line(self):
        section = YAMLSection.find("'A':  # note: x\n  B: 1\n", "A")
        section.rename("C")
        assert section.text == "C:  # note: x\n  B: 1\n"


@pytest.mark.skipif(not hasattr(os, "getuid"), reason="Needs POSIX owners")
def test_read_only_files_of_other_users_are_refused(tmp_path, monkeypatch):
    path = write_text_file(tmp_path / "a.yaml", "a: 1\n")
    path.chmod(0o444)
    assert update_obstacle(path, with_read_only=True) is None
    monkeypatch.setattr(os, "getuid", lambda: path.stat().st_uid + 1)
    assert "another user" in update_obstacle(path, with_read_only=True)
