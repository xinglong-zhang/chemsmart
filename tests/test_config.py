"""Tests for chemsmart.cli.config.Config class."""

import platform
import shutil
import sys
from contextlib import ExitStack, contextmanager
from importlib import resources
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import yaml
from click.testing import CliRunner

import chemsmart
from chemsmart.cli.config import (
    Config,
    config,
    set_program_exefolder,
    update_yaml_files,
)
from chemsmart.utils.io import update_powershell_profiles, update_windows_env
from tests.helpers import (
    invoke_config_server,
    invoke_update_server,
    read_yaml_file,
    write_server_yaml,
    write_text_file,
)

# These tests isolate ~/.chemsmart by patching Path.home; an inherited
# CHEMSMART_CONFIG_DIR would send Config elsewhere.
pytestmark = pytest.mark.usefixtures("no_config_dir_override")


class TestConfig:
    @pytest.mark.parametrize("folder_name", ["CCDC software", "O'Brien CCDC"])
    def test_configure_ccdc_preserves_mappings_and_special_paths(
        self, tmp_path, monkeypatch, make_ccdc_folder, folder_name
    ):
        """Without a placeholder, CSDHOME is set to <folder>/ccdc-software
        and other mappings and comments are kept."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folder = make_ccdc_folder(folder_name)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        path = cfg.chemsmart_usersettings
        path.write_text(
            "# keep this comment\nOTHER: {CSDHOME: /other}\n"
            "CCDC: {CSDHOME: /old, GOLD_DIR: /keep} # keep this too\n",
            encoding="utf-8",
        )
        cfg.configure_ccdc(str(folder))
        text = path.read_text(encoding="utf-8")
        data = YAML().load(text)
        assert data["OTHER"]["CSDHOME"] == "/other"
        assert data["CCDC"] == {
            "CSDHOME": f"{folder}/ccdc-software",
            "GOLD_DIR": "/keep",
        }
        assert "# keep this comment" in text
        assert "# keep this too" in text

    @pytest.mark.parametrize(
        "folder",
        [
            "/Applications/CCDC",
            "~/O'Brien CCDC",
            r"C:\Program Files\CCDC",
            "/opt/ccdc #2",
            "/opt/ccdc: v2",
            "'quoted'",
            "/Applications/CCDC/",
        ],
    )
    def test_configure_ccdc_replaces_template_placeholder(
        self, tmp_path, monkeypatch, folder
    ):
        """``-f`` replaces ``/path/to/CCDC`` with the CCDC installation
        folder in every template line, quoting only when YAML needs it;
        every other line is kept."""
        from ruamel.yaml import YAML

        from chemsmart.io.molecules.ccdc import CCDC_FOLDER_PLACEHOLDER

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        # example folders need not exist; keep each exactly as given
        monkeypatch.setattr(cfg, "_check_ccdc_folder", lambda folder: folder)
        template = (cfg.chemsmart_template / "usersettings.yaml").read_text(
            encoding="utf-8"
        )

        cfg.configure_ccdc(folder)

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert CCDC_FOLDER_PLACEHOLDER not in text
        root = folder.rstrip("/")
        uncommented = YAML().load(text.replace("\n#  ", "\n  "))["CCDC"]
        assert uncommented["CSDHOME"] == f"{root}/ccdc-software"
        assert uncommented["GOLD_DIR"] == f"{root}/ccdc-software/gold/GOLD"
        assert uncommented["CCDC_MOGUL_DATA"] == f"{root}/ccdc-data/mogul"
        assert uncommented["CCDC_CROSSMINER_DATABASE"] == (
            f"{root}/ccdc-data/crossminer/csd_pdb_crossminer.feat"
        )
        assert YAML().load(text)["CCDC"] == {
            "CSDHOME": f"{root}/ccdc-software"
        }
        unchanged = [
            line
            for line in template.splitlines()
            if CCDC_FOLDER_PLACEHOLDER not in line
        ]
        assert [
            line
            for line in text.splitlines()
            if root not in line and "ccdc #2" not in line
        ] == unchanged

    def test_configure_ccdc_real_installation_folder(
        self,
        tmp_path,
        monkeypatch,
        make_ccdc_folder,
        caplog,
    ):
        """A standard installation fills every path from one folder."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        root = make_ccdc_folder()
        cfg = Config()
        cfg.configure_ccdc(str(root))

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert f"  CSDHOME: {root}/ccdc-software\n" in text
        assert f"#  GOLD_DIR: {root}/ccdc-software/gold/GOLD\n" in text
        assert (
            f"#  CCDC_ISOSTAR_DATA_DIRECTORY: {root}/ccdc-data/isostar\n"
            in (text)
        )
        assert "ccdc-software/ccdc-data" not in text
        assert "No ccdc-data folder" not in caplog.text
        # Values only the user can give keep their commented template lines.
        template = (cfg.chemsmart_template / "usersettings.yaml").read_text(
            encoding="utf-8"
        )
        for line in template.splitlines():
            if "MOGUL_INIT" in line or "LICENSING" in line:
                assert line.startswith("#  ") and line in text

    @pytest.mark.parametrize("placeholder", [True, False])
    def test_configure_ccdc_explicit_values(
        self,
        tmp_path,
        monkeypatch,
        make_ccdc_folder,
        placeholder,
    ):
        """``mogul_ini`` and ``licensing`` are written uncommented right
        after the live CCDC keys and before the commented lines, replacing
        their commented lines rather than duplicating them, whether the file
        still has the template placeholders or not."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        ini = tmp_path / "other env" / "mogul.ini"
        ini.parent.mkdir()
        ini.write_text("", encoding="utf-8")
        licensing = "lf-server;http://licence.example.org:8090"
        root = make_ccdc_folder()
        cfg = Config()
        if not placeholder:
            cfg.chemsmart_dest.mkdir()
            cfg.chemsmart_usersettings.write_text(
                "EMAIL: a@b.c\n"
                "CCDC:\n"
                "  CSDHOME: /old\n"
                "#  CCDC_MOGUL_INITIALISATION_FILE: x\n"
                "#  GOLD_DIR: y\n"
                "#  CCDC_LICENSING_CONFIGURATION: z\n",
                encoding="utf-8",
            )

        cfg.configure_ccdc(str(root), mogul_ini=str(ini), licensing=licensing)

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        lines = text.splitlines()
        start = lines.index("CCDC:")
        assert lines[start + 1 : start + 4] == [
            f"  CSDHOME: {root}/ccdc-software",
            f"  CCDC_MOGUL_INITIALISATION_FILE: {ini}",
            f"  CCDC_LICENSING_CONFIGURATION: {licensing}",
        ]
        assert lines[start + 4].startswith("#  ")
        assert text.count("CCDC_MOGUL_INITIALISATION_FILE") == 1
        assert text.count("CCDC_LICENSING_CONFIGURATION") == 1
        assert YAML().load(text)["CCDC"] == {
            "CSDHOME": f"{root}/ccdc-software",
            "CCDC_MOGUL_INITIALISATION_FILE": str(ini),
            "CCDC_LICENSING_CONFIGURATION": licensing,
        }

    @pytest.mark.parametrize(
        "licensing",
        [
            "",
            "lf-server",
            "lf-server;",
            "key-only",
            "lf-server;http://SERVER-NAME:PORT",
        ],
    )
    def test_configure_ccdc_invalid_licensing_raises(
        self, tmp_path, monkeypatch, make_ccdc_folder, licensing
    ):
        """Malformed or unedited licensing values are rejected and nothing
        is written."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        with pytest.raises(ValueError):
            cfg.configure_ccdc(str(make_ccdc_folder()), licensing=licensing)
        assert not cfg.chemsmart_usersettings.exists()

    @pytest.mark.parametrize(
        "original",
        [
            # no trailing newline: the new line must not be glued on
            "CCDC:\n  CSDHOME: /old",
            # flow-style mapping: no "CCDC:" header line to insert under,
            # so the key is added through a YAML round trip instead
            "EMAIL: a@b.c\nCCDC: {CSDHOME: /old}\n",
        ],
    )
    def test_configure_ccdc_explicit_value_unusual_layout(
        self, tmp_path, monkeypatch, make_ccdc_folder, original
    ):
        """``mogul_ini`` is written correctly into files the template did
        not produce."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        ini = tmp_path / "mogul.ini"
        ini.write_text("", encoding="utf-8")
        root = make_ccdc_folder()
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        cfg.chemsmart_usersettings.write_text(original, encoding="utf-8")

        cfg.configure_ccdc(str(root), mogul_ini=str(ini))

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert YAML().load(text)["CCDC"] == {
            "CSDHOME": f"{root}/ccdc-software",
            "CCDC_MOGUL_INITIALISATION_FILE": str(ini),
        }
        assert text.count("CCDC_MOGUL_INITIALISATION_FILE") == 1

    def test_configure_ccdc_missing_mogul_ini_raises(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """A nonexistent ``mogul_ini`` is rejected and nothing is written."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        with pytest.raises(FileNotFoundError, match="Mogul initialisation"):
            cfg.configure_ccdc(
                str(make_ccdc_folder()), mogul_ini=str(tmp_path / "nope.ini")
            )
        assert not cfg.chemsmart_usersettings.exists()

    def test_configure_ccdc_keeps_edited_mogul_ini(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """Without ``mogul_ini``, a Mogul path the user already set is left
        alone."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        original = (
            "CCDC:\n"
            "  CSDHOME: /path/to/CCDC/ccdc-software\n"
            "  CCDC_MOGUL_INITIALISATION_FILE: /mine/mogul.ini\n"
        )
        cfg.chemsmart_usersettings.write_text(original, encoding="utf-8")
        cfg.configure_ccdc(str(make_ccdc_folder()))
        assert "  CCDC_MOGUL_INITIALISATION_FILE: /mine/mogul.ini\n" in (
            cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        )

    def test_configure_ccdc_warns_without_ccdc_data(
        self, tmp_path, monkeypatch, make_ccdc_folder, caplog
    ):
        """A missing ccdc-data folder is reported but does not stop
        configuration; CSDHOME is still set."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        root = make_ccdc_folder(data=False)
        cfg = Config()
        cfg.configure_ccdc(str(root))

        assert "No ccdc-data folder in" in caplog.text
        data = YAML().load(
            cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        )
        assert data["CCDC"] == {"CSDHOME": f"{root}/ccdc-software"}

    @pytest.mark.parametrize(
        "subfolder, hint", [("", ""), ("ccdc-software", "use its parent")]
    )
    def test_configure_ccdc_requires_installation_folder(
        self, tmp_path, monkeypatch, make_ccdc_folder, subfolder, hint
    ):
        """A folder without ccdc-software is rejected; giving ccdc-software
        itself suggests its parent. Nothing is written."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folder = tmp_path / "other"
        folder.mkdir()
        if subfolder:
            folder = make_ccdc_folder() / subfolder
        cfg = Config()
        with pytest.raises(
            FileNotFoundError, match="No ccdc-software folder in"
        ) as excinfo:
            cfg.configure_ccdc(str(folder))
        assert hint in str(excinfo.value)
        assert not cfg.chemsmart_usersettings.exists()

    @pytest.mark.parametrize("runs", [1, 2])
    def test_configure_ccdc_commented_variables_can_be_uncommented(
        self, tmp_path, monkeypatch, make_ccdc_folder, runs
    ):
        """The template's optional CCDC variables are commented out; after
        ``-f`` (placeholder replaced, or a re-run rewriting the file) each
        can be uncommented and still gives valid YAML."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folders = [make_ccdc_folder("CCDC-a"), make_ccdc_folder("CCDC-b")]
        folders = folders[:runs]
        cfg = Config()
        for folder in folders:
            cfg.configure_ccdc(str(folder))

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        commented = [
            line[1:].split(":")[0].strip()
            for line in text.splitlines()
            if line.startswith("#  CCDC_") or line.startswith("#  GOLD_DIR")
        ]
        assert commented == [
            "CCDC_ISOSTAR_DATA_DIRECTORY",
            "CCDC_MOGUL_DATA",
            "CCDC_MOGUL_INITIALISATION_FILE",
            "CCDC_CROSSMINER_DATABASE",
            "CCDC_CROSSMINER_FEATURE_DEFINITIONS",
            "GOLD_DIR",
            "CCDC_LICENSING_CONFIGURATION",
        ]
        csdhome = f"{folders[-1]}/ccdc-software"
        assert YAML().load(text)["CCDC"] == {"CSDHOME": csdhome}

        uncommented = text.replace("\n#  ", "\n  ")
        ccdc = YAML().load(uncommented)["CCDC"]
        assert list(ccdc) == ["CSDHOME", *commented]
        assert ccdc["CSDHOME"] == csdhome

    def test_configure_ccdc_placeholder_in_existing_file(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """The placeholder is also replaced in an existing settings file,
        keeping its other keys, comments and layout byte for byte; template
        lines it lacks are appended to the CCDC block, commented, in its
        own indentation."""
        from chemsmart.io.molecules.ccdc import CCDC_FOLDER_PLACEHOLDER

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        root = make_ccdc_folder()
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        original = (
            "# my settings\n"
            "EMAIL:   me@example.com   # odd spacing kept\n"
            "CCDC:\n"
            f"    CSDHOME: {CCDC_FOLDER_PLACEHOLDER}/ccdc-software\n"
            "    GOLD_DIR: /keep\n"
        )
        cfg.chemsmart_usersettings.write_text(original, encoding="utf-8")

        cfg.configure_ccdc(str(root))

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        kept = original.replace(CCDC_FOLDER_PLACEHOLDER, str(root))
        assert text.startswith(kept)
        added = text[len(kept) :].splitlines()
        assert added and all(line.startswith("#    CCDC_") for line in added)
        assert f"#    CCDC_MOGUL_DATA: {root}/ccdc-data/mogul" in added

    @pytest.mark.parametrize("has_section", [True, False])
    def test_configure_ccdc_adds_template_lines_to_old_settings(
        self, tmp_path, monkeypatch, make_ccdc_folder, caplog, has_section
    ):
        """Settings written before the template listed the optional CCDC
        variables get them from ``--folder``: added and filled from the
        folder, uncommented where the path exists and left commented (and
        reported) where it does not, with CSDHOME updated in place, the
        rest of the file (including the blank line above CCDC) kept, and a
        second run changing nothing."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        root = make_ccdc_folder(data=False)
        (root / "ccdc-software" / "gold" / "GOLD").mkdir(parents=True)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        head = "##PROJECT: 1234567\nEMAIL: abc@gmail.com\n\n"
        original = head + (
            "CCDC:\n  CSDHOME: /old/ccdc-software\n" if has_section else ""
        )
        cfg.chemsmart_usersettings.write_text(original, encoding="utf-8")

        cfg.configure_ccdc(str(root))

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert text.startswith(head + "CCDC:\n")
        assert "/old" not in text and "/path/to/CCDC" not in text
        assert f"  CSDHOME: {root}/ccdc-software\n" in text
        # GOLD exists: uncommented; ccdc-data is missing: left commented
        assert f"\n  GOLD_DIR: {root}/ccdc-software/gold/GOLD\n" in text
        assert f"#  CCDC_MOGUL_DATA: {root}/ccdc-data/mogul\n" in text
        # values -f cannot derive keep their placeholders, for -m and -l
        assert "#  CCDC_MOGUL_INITIALISATION_FILE: /path/to/site-packages" in (
            text
        )
        assert "#  CCDC_LICENSING_CONFIGURATION: lf-server;" in text
        assert read_yaml_file(cfg.chemsmart_usersettings)["CCDC"] == {
            "CSDHOME": f"{root}/ccdc-software",
            "GOLD_DIR": f"{root}/ccdc-software/gold/GOLD",
        }
        warning = next(
            r.message for r in caplog.records if "do not exist" in r.message
        )
        assert f"CCDC_MOGUL_DATA: {root}/ccdc-data/mogul" in warning
        assert "GOLD_DIR" not in warning and "CSDHOME" not in warning

        cfg.configure_ccdc(str(root))
        assert cfg.chemsmart_usersettings.read_text(encoding="utf-8") == text

        # after installing a component, a re-run uncomments its line
        (root / "ccdc-data" / "mogul").mkdir(parents=True)
        cfg.configure_ccdc(str(root))
        rerun = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert rerun == text.replace(
            f"#  CCDC_MOGUL_DATA: {root}", f"  CCDC_MOGUL_DATA: {root}"
        )
        assert (
            read_yaml_file(cfg.chemsmart_usersettings)["CCDC"][
                "CCDC_MOGUL_DATA"
            ]
            == f"{root}/ccdc-data/mogul"
        )

    @pytest.mark.parametrize(
        "original, kept",
        [
            # no CCDC section and no final newline: section appended
            ("EMAIL: a@b.c", "EMAIL: a@b.c\nCCDC:\n"),
            # existing "#KEY:" comment (no space): uncommented with the
            # block's indentation, not as a top-level key
            (
                "CCDC:\n    CSDHOME: /path/to/CCDC/ccdc-software\n"
                "#GOLD_DIR: /path/to/CCDC/ccdc-software\n",
                "CCDC:\n    CSDHOME: ",
            ),
            # block without CSDHOME, followed by a blank line and a key:
            # CSDHOME added after the live keys, the rest kept in place
            (
                "CCDC:\n  GOLD_DIR: /keep\n\nOTHER: 1\n",
                "CCDC:\n  GOLD_DIR: /keep\n  CSDHOME: ",
            ),
        ],
    )
    def test_configure_ccdc_old_settings_layouts(
        self, tmp_path, monkeypatch, make_ccdc_folder, original, kept
    ):
        """``--folder`` completes CCDC sections of other layouts too."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        root = make_ccdc_folder()
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        cfg.chemsmart_usersettings.write_text(original, encoding="utf-8")

        cfg.configure_ccdc(str(root))

        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert text.startswith(kept)
        data = read_yaml_file(cfg.chemsmart_usersettings)
        assert data["CCDC"]["CSDHOME"] == f"{root}/ccdc-software"
        # ccdc-data/mogul does not exist: added, filled, left commented
        mogul = f"CCDC_MOGUL_DATA: {root}/ccdc-data/mogul"
        assert any(
            line.startswith("#") and line.lstrip("# ") == mogul
            for line in text.splitlines()
        )
        if "#GOLD_DIR" in original:
            assert f"\n    GOLD_DIR: {root}/ccdc-software\n" in text
            assert data["CCDC"]["GOLD_DIR"] == f"{root}/ccdc-software"
        if "OTHER" in original:
            assert data["CCDC"]["GOLD_DIR"] == "/keep"
            assert data["OTHER"] == 1
            assert "#  GOLD_DIR" not in text
            assert text.endswith("\n\nOTHER: 1\n")

    def test_configure_ccdc_without_folder_keeps_template(
        self, tmp_path, monkeypatch
    ):
        """Without a folder or explicit values, a fresh install gets the
        template unchanged."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        cfg.configure_ccdc()
        template = (cfg.chemsmart_template / "usersettings.yaml").read_text(
            encoding="utf-8"
        )
        assert (
            cfg.chemsmart_usersettings.read_text(encoding="utf-8") == template
        )

    def test_configure_ccdc_windows_path(self, tmp_path, monkeypatch):
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        # example folders need not exist; keep each exactly as given
        monkeypatch.setattr(cfg, "_check_ccdc_folder", lambda folder: folder)
        folder = r"C:\Program Files\O'Brien\CCDC"
        cfg.configure_ccdc(folder)
        data = YAML().load(
            cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        )
        assert data["CCDC"]["CSDHOME"] == folder + "/ccdc-software"

    @pytest.mark.parametrize("old", ["/path/to/CCDC/ccdc-software", "/old"])
    def test_configure_ccdc_indented_settings(
        self, tmp_path, monkeypatch, make_ccdc_folder, old
    ):
        """In a CCDC block indented by four spaces, explicit values follow
        that indentation (two spaces would make the YAML invalid), and
        placeholders outside the CCDC block are left alone."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        root = make_ccdc_folder()
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        path = cfg.chemsmart_usersettings
        path.write_text(
            f"CCDC:\n    CSDHOME: {old}\n    GOLD_DIR: /keep\n"
            "OTHER:\n    CSDHOME: /path/to/CCDC/ccdc-software\n",
            encoding="utf-8",
        )

        cfg.configure_ccdc(str(root), licensing="la-code;ABC-123")

        data = read_yaml_file(path)
        assert data["CCDC"] == {
            "CSDHOME": f"{root}/ccdc-software",
            "GOLD_DIR": "/keep",
            "CCDC_LICENSING_CONFIGURATION": "la-code;ABC-123",
        }
        assert data["OTHER"] == {"CSDHOME": "/path/to/CCDC/ccdc-software"}
        if old.startswith("/path/to/CCDC"):
            # filled as text: the file's own indentation is kept
            assert (
                "    CCDC_LICENSING_CONFIGURATION: la-code;ABC-123\n"
                in path.read_text(encoding="utf-8")
            )

    def test_configure_ccdc_relative_folder(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """A relative folder is saved as an absolute path, so the settings
        still work when jobs run from another directory."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        monkeypatch.chdir(tmp_path)
        root = make_ccdc_folder()
        cfg = Config()
        cfg.configure_ccdc(root.name)
        data = read_yaml_file(cfg.chemsmart_usersettings)
        assert data["CCDC"]["CSDHOME"] == f"{root}/ccdc-software"

    def test_configure_ccdc_rejects_software_file(self, tmp_path, monkeypatch):
        """A file named ccdc-software is not a CCDC installation."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        (tmp_path / "ccdc-software").touch()
        cfg = Config()
        with pytest.raises(FileNotFoundError, match="No ccdc-software folder"):
            cfg.configure_ccdc(str(tmp_path))
        assert not cfg.chemsmart_usersettings.exists()

    def test_configure_ccdc_adds_section_without_folder(
        self, tmp_path, monkeypatch
    ):
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        cfg.chemsmart_usersettings.write_text(
            "# retain\nEMAIL: user@example.com\n", encoding="utf-8"
        )
        cfg.configure_ccdc()
        text = cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        assert YAML().load(text) == {"EMAIL": "user@example.com", "CCDC": {}}
        assert "# retain" in text

    def test_configure_ccdc_missing_folder_raises(self, tmp_path, monkeypatch):
        """A nonexistent --folder raises a clear FileNotFoundError."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        with pytest.raises(FileNotFoundError, match="CCDC folder not found"):
            cfg.configure_ccdc(str(tmp_path / "nonexistent"))
        assert not cfg.chemsmart_usersettings.exists()

    def test_configure_ccdc_empty_file(self, tmp_path, monkeypatch):
        """An empty usersettings.yaml is treated as an empty mapping."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        cfg.chemsmart_usersettings.write_text("", encoding="utf-8")
        cfg.configure_ccdc()
        assert YAML().load(
            cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        ) == {"CCDC": {}}

    def test_configure_ccdc_non_mapping_file(self, tmp_path, monkeypatch):
        """A non-mapping usersettings.yaml raises a clear ValueError."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        cfg.chemsmart_usersettings.write_text(
            "- just\n- a\n- list\n", encoding="utf-8"
        )
        with pytest.raises(ValueError, match="must contain a YAML mapping"):
            cfg.configure_ccdc()

    def test_configure_ccdc_non_mapping_ccdc_section(
        self, tmp_path, monkeypatch
    ):
        """A non-mapping CCDC section raises a clear ValueError."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        cfg.chemsmart_dest.mkdir()
        cfg.chemsmart_usersettings.write_text("CCDC: 5\n", encoding="utf-8")
        with pytest.raises(
            ValueError, match="CCDC in .* must be a YAML mapping"
        ):
            cfg.configure_ccdc()

    def test_config_ccdc_command(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """``chemsmart config ccdc -f`` sets CSDHOME via the CLI."""
        from click.testing import CliRunner
        from ruamel.yaml import YAML

        from chemsmart.cli.config import config

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folder = make_ccdc_folder("CCDC software")
        usersettings = tmp_path / ".chemsmart" / "usersettings.yaml"

        result = CliRunner().invoke(config, ["ccdc", "-f", str(folder)])
        assert result.exit_code == 0, result.output
        data = YAML().load(usersettings.read_text(encoding="utf-8"))
        assert data["CCDC"]["CSDHOME"] == f"{folder}/ccdc-software"

    @pytest.mark.parametrize(
        "args, message",
        [
            ([], "Missing option '-f' / '--folder'"),
            (["-f", "nonexistent"], "CCDC folder not found"),
            (["-f", "."], "No ccdc-software folder in"),
        ],
    )
    def test_config_ccdc_command_rejects_missing_folder(
        self, tmp_path, monkeypatch, args, message
    ):
        """Like ``config pyscf``, ``config ccdc`` needs an existing CCDC
        folder and reports a usage error (exit 2) without touching
        settings."""
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        monkeypatch.chdir(tmp_path)
        result = CliRunner().invoke(config, ["ccdc", *args])
        assert result.exit_code == 2
        assert message in result.output
        assert not (tmp_path / ".chemsmart" / "usersettings.yaml").exists()

    def test_config_ccdc_command_mogul_ini(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """``-m`` sets the Mogul file; a missing file is a usage error on
        ``-m`` and leaves settings untouched."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folder = make_ccdc_folder()
        usersettings = tmp_path / ".chemsmart" / "usersettings.yaml"

        result = CliRunner().invoke(
            config, ["ccdc", "-f", str(folder), "-m", str(tmp_path / "x.ini")]
        )
        assert result.exit_code == 2
        assert "'-m' / '--mogul-ini'" in result.output
        assert not usersettings.exists()

        ini = tmp_path / "mogul.ini"
        ini.write_text("", encoding="utf-8")
        result = CliRunner().invoke(
            config, ["ccdc", "-f", str(folder), "--mogul-ini", str(ini)]
        )
        assert result.exit_code == 0, result.output
        data = YAML().load(usersettings.read_text(encoding="utf-8"))
        assert data["CCDC"]["CCDC_MOGUL_INITIALISATION_FILE"] == str(ini)

    def test_config_ccdc_command_licensing(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """``-l`` sets the licensing configuration; a malformed value is a
        usage error on ``-l`` and leaves settings untouched."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folder = make_ccdc_folder()
        usersettings = tmp_path / ".chemsmart" / "usersettings.yaml"

        result = CliRunner().invoke(
            config, ["ccdc", "-f", str(folder), "-l", "PRIVATE-EXAMPLE"]
        )
        assert result.exit_code == 2
        assert "'-l' / '--licensing'" in result.output
        # a malformed value may still be an activation key: never echo it
        assert "PRIVATE-EXAMPLE" not in result.output
        assert not usersettings.exists()

        result = CliRunner().invoke(
            config,
            ["ccdc", "-f", str(folder), "--licensing", "la-code;ABC-123"],
        )
        assert result.exit_code == 0, result.output
        data = YAML().load(usersettings.read_text(encoding="utf-8"))
        assert (
            data["CCDC"]["CCDC_LICENSING_CONFIGURATION"] == "la-code;ABC-123"
        )

    def test_chemsmart_template_returns_traversable(self):
        """chemsmart_template should return an importlib.resources Traversable."""
        cfg = Config()
        template = cfg.chemsmart_template
        # The traversable should point to an existing .chemsmart directory
        # inside the installed package.
        assert template.is_dir(), (
            f"Template directory not found: {template!r}. "
            "Ensure chemsmart/settings/templates/.chemsmart is included "
            "in package data."
        )

    def test_chemsmart_dest(self):
        cfg = Config()
        assert cfg.chemsmart_dest == Path.home() / ".chemsmart"

    def test_chemsmart_gaussian(self):
        cfg = Config()
        assert cfg.chemsmart_gaussian == cfg.chemsmart_dest / "gaussian"

    def test_chemsmart_orca(self):
        cfg = Config()
        assert cfg.chemsmart_orca == cfg.chemsmart_dest / "orca"

    # ------------------------------------------------------------------
    # conda_path / conda_folder
    # ------------------------------------------------------------------

    def test_conda_path_returns_which_result_when_found(self):
        cfg = Config()
        with (
            patch(
                "chemsmart.utils.environment.shutil.which",
                return_value="/opt/conda/bin/conda",
            ),
            patch("chemsmart.cli.config.os.path.exists", return_value=True),
        ):
            assert cfg.conda_path == "/opt/conda/bin/conda"

    def test_conda_path_raises_when_not_on_path(self):
        cfg = Config()
        with patch(
            "chemsmart.utils.environment.shutil.which", return_value=None
        ):
            with pytest.raises(FileNotFoundError, match="Conda not found"):
                cfg.conda_path

    def test_conda_path_raises_when_which_result_does_not_exist(self):
        """shutil.which can return a stale path (e.g. deleted shim)."""
        cfg = Config()
        with (
            patch(
                "chemsmart.utils.environment.shutil.which",
                return_value="/no/such/conda",
            ),
            patch("chemsmart.cli.config.os.path.exists", return_value=False),
        ):
            with pytest.raises(FileNotFoundError, match="Conda not found"):
                cfg.conda_path

    @staticmethod
    @contextmanager
    def _conda_sources(prefix, conda_exe="", on_path=None):
        """Set the running environment, ``$CONDA_EXE`` and the conda on
        ``PATH``; the last two are absent by default."""
        with (
            patch("chemsmart.utils.environment.sys.prefix", str(prefix)),
            patch.dict("os.environ", {"CONDA_EXE": str(conda_exe)}),
            patch(
                "chemsmart.utils.environment.conda_executable",
                **(
                    {"return_value": on_path}
                    if on_path
                    else {"side_effect": FileNotFoundError()}
                ),
            ),
        ):
            yield

    @staticmethod
    def _conda_installation(root):
        """Create a conda root; return its ``conda`` executable."""
        write_text_file(root / "etc" / "profile.d" / "conda.sh", "")
        return write_text_file(root / "bin" / "conda", "")

    @pytest.mark.parametrize(
        "prefix_parts", [("mine",), ("mine", "envs", "chemsmart")]
    )
    def test_conda_folder_is_that_of_the_running_environment(
        self, tmp_path, prefix_parts
    ):
        """Another conda in the shell does not own the environment that
        jobs activate."""
        self._conda_installation(tmp_path / "mine")
        other = self._conda_installation(tmp_path / "other")
        prefix = tmp_path.joinpath(*prefix_parts)
        (prefix / "conda-meta").mkdir(parents=True)
        with self._conda_sources(prefix, other, str(other)):
            assert Config().conda_folder == str(tmp_path / "mine")

    @pytest.mark.parametrize(
        "prefix_parts",
        [(".conda", "envs", "chemsmart"), ("scratch", "chemsmart")],
    )
    def test_conda_folder_of_an_environment_kept_outside_conda(
        self, tmp_path, prefix_parts
    ):
        """``~/.conda/envs`` and ``conda create -p`` environments are not
        inside the installation, so ``$CONDA_EXE`` gives it."""
        shared = self._conda_installation(tmp_path / "shared")
        prefix = tmp_path.joinpath(*prefix_parts)
        (prefix / "conda-meta").mkdir(parents=True)
        with self._conda_sources(prefix, shared, "/other/bin/conda"):
            assert Config().conda_folder == str(tmp_path / "shared")

    @pytest.mark.parametrize("source", ("conda_exe", "on_path"))
    def test_conda_folder_from_an_executable(self, tmp_path, source):
        conda = self._conda_installation(tmp_path / "miniconda3")
        with self._conda_sources(tmp_path, **{source: str(conda)}):
            assert Config().conda_folder == str(tmp_path / "miniconda3")

    @pytest.mark.parametrize("source", ("conda_exe", "on_path"))
    def test_conda_folder_follows_a_linked_executable(self, tmp_path, source):
        """``~/bin/conda`` linking to conda does not make ``~`` its root."""
        conda = self._conda_installation(tmp_path / "miniconda3")
        link = tmp_path / "home" / "bin" / "conda"
        link.parent.mkdir(parents=True)
        link.symlink_to(conda)
        with self._conda_sources(tmp_path, **{source: str(link)}):
            root = Path(Config().conda_folder)
        assert root == (tmp_path / "miniconda3").resolve()

    def test_conda_folder_keeps_the_name_of_a_linked_installation(
        self, tmp_path
    ):
        self._conda_installation(tmp_path / "disk2" / "conda")
        link = tmp_path / "miniconda3"
        link.symlink_to(tmp_path / "disk2" / "conda")
        on_path = str(link / "bin" / "conda")
        with self._conda_sources(tmp_path, on_path=on_path):
            assert Config().conda_folder == str(link)

    def test_conda_folder_skips_an_executable_outside_conda(self, tmp_path):
        """A wrapper script in ``$CONDA_EXE`` gives way to ``PATH``."""
        wrapper = write_text_file(tmp_path / "tools" / "bin" / "conda", "")
        conda = self._conda_installation(tmp_path / "miniconda3")
        with self._conda_sources(tmp_path, wrapper, str(conda)):
            assert Config().conda_folder == str(tmp_path / "miniconda3")

    @pytest.mark.parametrize("with_wrapper", (False, True))
    def test_conda_folder_raises_without_any_conda(
        self, tmp_path, with_wrapper
    ):
        wrapper = str(write_text_file(tmp_path / "bin" / "conda", ""))
        sources = (wrapper, wrapper) if with_wrapper else ()
        with (
            self._conda_sources(tmp_path, *sources),
            pytest.raises(FileNotFoundError, match="No conda installation"),
        ):
            Config().conda_folder

    # ------------------------------------------------------------------
    # shell_config
    # ------------------------------------------------------------------

    def test_shell_config_windows_returns_none(self):
        """On native Windows (no POSIX shell), shell_config returns None."""
        cfg = Config()
        env_without_shell = {
            k: v for k, v in __import__("os").environ.items() if k != "SHELL"
        }
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", env_without_shell, clear=True),
        ):
            assert cfg.shell_config is None

    def test_shell_config_git_bash_returns_bashrc(self, tmp_path):
        """On Windows Git Bash (SHELL is set), shell_config returns ~/.bashrc
        even when the file does not yet exist."""
        cfg = Config()
        fake_home = tmp_path
        # Do NOT pre-create .bashrc — the property should return it regardless.
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", {"SHELL": "/usr/bin/bash"}),
            patch.object(Path, "home", return_value=fake_home),
        ):
            result = cfg.shell_config
        assert result == fake_home / ".bashrc"

    def test_shell_config_git_bash_exe_returns_bashrc(self, tmp_path):
        """SHELL=/usr/bin/bash.exe (some Windows Git Bash installs) also maps
        to ~/.bashrc."""
        cfg = Config()
        fake_home = tmp_path
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", {"SHELL": "/usr/bin/bash.exe"}),
            patch.object(Path, "home", return_value=fake_home),
        ):
            result = cfg.shell_config
        assert result == fake_home / ".bashrc"

    def test_shell_config_bash(self, tmp_path):
        """On Linux/macOS with bash, shell_config returns ~/.bashrc
        (creates it if absent via update_shell_config)."""
        cfg = Config()
        fake_home = tmp_path
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Linux"
            ),
            patch.dict("os.environ", {"SHELL": "/bin/bash"}),
            patch.object(Path, "home", return_value=fake_home),
        ):
            result = cfg.shell_config
        assert result == fake_home / ".bashrc"

    def test_shell_config_zsh(self, tmp_path):
        cfg = Config()
        fake_home = tmp_path
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Darwin"
            ),
            patch.dict("os.environ", {"SHELL": "/bin/zsh"}),
            patch.object(Path, "home", return_value=fake_home),
        ):
            result = cfg.shell_config
        assert result == fake_home / ".zshrc"

    def test_shell_config_unknown_shell_falls_back_to_profile(self, tmp_path):
        cfg = Config()
        fake_home = tmp_path
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Linux"
            ),
            patch.dict("os.environ", {"SHELL": "/bin/sh"}),
            patch.object(Path, "home", return_value=fake_home),
        ):
            result = cfg.shell_config
        assert result == fake_home / ".profile"

    # ------------------------------------------------------------------
    # env_vars
    # ------------------------------------------------------------------

    def test_env_vars_windows_empty(self):
        """On native Windows (no POSIX shell), env_vars returns []."""
        cfg = Config()
        env_without_shell = {
            k: v for k, v in __import__("os").environ.items() if k != "SHELL"
        }
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", env_without_shell, clear=True),
        ):
            assert cfg.env_vars == []

    def test_env_vars_git_bash_non_empty(self):
        """On Windows Git Bash (SHELL is set), env_vars returns Unix exports."""
        cfg = Config()
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", {"SHELL": "/usr/bin/bash"}),
        ):
            vars_ = cfg.env_vars
        assert len(vars_) > 0
        assert all(v.startswith("export ") for v in vars_)

    def test_env_vars_linux_non_empty(self):
        cfg = Config()
        with patch(
            "chemsmart.cli.config.platform.system", return_value="Linux"
        ):
            vars_ = cfg.env_vars
        assert len(vars_) > 0
        assert all(v.startswith("export ") for v in vars_)

    # ------------------------------------------------------------------
    # setup_environment
    # ------------------------------------------------------------------

    def test_setup_environment_copies_templates(self, tmp_path):
        """setup_environment should copy the bundled templates to chemsmart_dest."""
        dest = tmp_path / ".chemsmart"
        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch.object(
                type(cfg),
                "shell_config",
                new_callable=lambda: property(lambda self: None),
            ),
        ):
            cfg.setup_environment()
        assert dest.exists()
        assert dest.is_dir()

    def test_setup_environment_skips_copy_if_dest_exists(self, tmp_path):
        """setup_environment should not overwrite an existing chemsmart_dest."""
        dest = tmp_path / ".chemsmart"
        dest.mkdir()
        marker = dest / "existing_file.txt"
        marker.write_text("keep me", encoding="utf-8")

        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch.object(
                type(cfg),
                "shell_config",
                new_callable=lambda: property(lambda self: None),
            ),
        ):
            cfg.setup_environment()
        # Existing content should be untouched
        assert marker.read_text(encoding="utf-8") == "keep me"

    def test_config_folder_follows_chemsmart_config_dir(
        self, tmp_path, monkeypatch
    ):
        """`chemsmart config` uses the folder `chemsmart update` uses."""
        from chemsmart.cli.update import ServerUpdater

        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(tmp_path / "cfg"))
        assert Config().chemsmart_dest == tmp_path / "cfg"
        assert Config().chemsmart_server == ServerUpdater._server_config_dir()

    def test_existing_config_gains_missing_packaged_projects(
        self, tmp_path, caplog
    ):
        """An existing ~/.chemsmart receives packaged project files it
        lacks, and the server folder and usersettings.yaml when absent;
        files already there are kept."""
        dest = tmp_path / ".chemsmart"
        (dest / "gaussian").mkdir(parents=True)
        edited = dest / "gaussian" / "test.yaml"
        edited.write_text("gas:\n  functional: mine\n", encoding="utf-8")

        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            caplog.at_level("INFO"),
        ):
            cfg._add_missing_templates()

        assert edited.read_text(encoding="utf-8") == (
            "gas:\n  functional: mine\n"
        )
        packaged = resources.files("chemsmart.settings").joinpath(
            "templates", ".chemsmart"
        )
        for program in ("gaussian", "orca", "pyscf", "crest", "xtb"):
            for template in packaged.joinpath(program).iterdir():
                assert (dest / program / template.name).is_file()
        assert (dest / "orca" / "test2.yaml").read_text(encoding="utf-8") == (
            packaged.joinpath("orca", "test2.yaml").read_text(encoding="utf-8")
        )
        assert sorted(p.name for p in (dest / "server").iterdir()) == sorted(
            t.name for t in packaged.joinpath("server").iterdir()
        )
        assert (dest / "usersettings.yaml").is_file()
        assert "Added missing templates" in caplog.text
        assert "server" in caplog.text

    def test_existing_server_folder_and_user_settings_are_kept(
        self, tmp_path, caplog
    ):
        """An existing server folder is not filled with the scheduler
        templates, and an existing usersettings.yaml is not replaced."""
        dest = tmp_path / ".chemsmart"
        (dest / "server").mkdir(parents=True)
        mine = dest / "server" / "mine.yaml"
        mine.write_text("SERVER:\n  SCHEDULER: SLURM\n", encoding="utf-8")
        user_yaml = dest / "usersettings.yaml"
        user_yaml.write_text("EMAIL: me\n", encoding="utf-8")

        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            caplog.at_level("INFO"),
        ):
            cfg._add_missing_templates()

        assert [p.name for p in (dest / "server").iterdir()] == ["mine.yaml"]
        assert mine.read_text(encoding="utf-8") == (
            "SERVER:\n  SCHEDULER: SLURM\n"
        )
        assert user_yaml.read_text(encoding="utf-8") == "EMAIL: me\n"
        assert "Copied server templates" not in caplog.text

    # templates: TemplateUpdater (project folders, usersettings.yaml);
    # server: setup_server_folder
    @pytest.mark.parametrize("failing", ["templates", "server"])
    def test_template_copy_failure_only_warns(self, tmp_path, caplog, failing):
        """A failed copy must not abort configuration: it warns, points to
        `chemsmart config`, and leaves no half-copied server folder."""
        from chemsmart.cli.update import TemplateUpdater

        dest = tmp_path / ".chemsmart"
        dest.mkdir()
        cfg = Config()
        patches = [
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch(
                "chemsmart.cli.update.shutil.copyfileobj",
                side_effect=PermissionError(13, "Permission denied"),
            ),
        ]
        if failing == "server":
            # the other templates are already in place
            patches.append(
                patch.object(TemplateUpdater, "update", return_value=())
            )
        with ExitStack() as stack, caplog.at_level("WARNING"):
            for patcher in patches:
                stack.enter_context(patcher)
            cfg._add_missing_templates()

        assert "Could not copy missing templates" in caplog.text
        assert "Permission denied" in caplog.text
        assert "chemsmart config" in caplog.text
        assert not (dest / "server").exists()

    def test_setup_environment_windows_calls_update_env(self, tmp_path):
        """On native Windows (no POSIX shell, no PS), setup_environment
        calls _update_windows_env."""
        dest = tmp_path / ".chemsmart"
        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch.object(
                type(cfg),
                "shell_config",
                new_callable=lambda: property(lambda self: None),
            ),
            patch.object(
                type(cfg),
                "powershell_profiles",
                new_callable=lambda: property(lambda self: []),
            ),
            patch.object(cfg, "_update_windows_env") as mock_update_env,
        ):
            cfg.setup_environment()
        assert dest.exists()
        mock_update_env.assert_called_once()

    def test_setup_environment_powershell_writes_ps_profile(self, tmp_path):
        """On Windows PowerShell (PSModulePath set), setup_environment
        writes to PS profiles."""
        dest = tmp_path / ".chemsmart"
        ps_profile = (
            tmp_path
            / "Documents"
            / "WindowsPowerShell"
            / "Microsoft.PowerShell_profile.ps1"
        )
        cfg = Config()
        env_without_shell = {
            k: v for k, v in __import__("os").environ.items() if k != "SHELL"
        }
        env_without_shell["PSModulePath"] = "C:\\Windows\\system32"
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", env_without_shell, clear=True),
            patch.object(
                type(cfg),
                "powershell_profiles",
                new_callable=lambda: property(lambda self: [ps_profile]),
            ),
            patch.object(cfg, "_update_windows_env") as mock_update_env,
        ):
            cfg.setup_environment()
        assert dest.exists()
        mock_update_env.assert_not_called()
        assert ps_profile.exists()
        content = ps_profile.read_text(encoding="utf-8")
        assert "chemsmart initialize" in content
        assert "Set-Alias -Name chemsmart -Value chemsmart.exe" in content

    def test_powershell_profiles_returns_empty_on_linux(self):
        """powershell_profiles returns [] on non-Windows platforms."""
        cfg = Config()
        with patch(
            "chemsmart.cli.config.platform.system", return_value="Linux"
        ):
            assert cfg.powershell_profiles == []

    def test_powershell_profiles_returns_empty_without_psmodulepath(self):
        """powershell_profiles returns [] when PSModulePath is not set."""
        cfg = Config()
        # Override PSModulePath to "" (falsy) rather than clearing the whole
        # environment — clearing is unreliable on Windows CI runners that run
        # inside a PowerShell session.
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict("os.environ", {"PSModulePath": ""}, clear=False),
        ):
            assert cfg.powershell_profiles == []

    def test_powershell_profiles_returns_paths_with_psmodulepath(
        self, tmp_path
    ):
        """powershell_profiles returns profile paths when
        PSModulePath is set on Windows."""
        cfg = Config()
        with (
            patch(
                "chemsmart.cli.config.platform.system", return_value="Windows"
            ),
            patch.dict(
                "os.environ", {"PSModulePath": "C:\\Windows"}, clear=False
            ),
            patch.object(Path, "home", return_value=tmp_path),
        ):
            profiles = cfg.powershell_profiles
        assert len(profiles) == 2
        assert any("WindowsPowerShell" in str(p) for p in profiles)
        assert any(
            "PowerShell" in str(p) and "Windows" not in str(p)
            for p in profiles
        )

    def test_update_windows_env_adds_paths(self, tmp_path):
        """_update_windows_env should write chemsmart paths into the registry."""
        cfg = Config()
        fake_pkg_path = str(tmp_path / "chemsmart")

        mock_key = MagicMock()
        # Simulate empty existing PATH and PYTHONPATH
        mock_key.__enter__ = lambda self: self
        mock_key.__exit__ = MagicMock(return_value=False)
        mock_key.QueryValueEx = MagicMock(side_effect=FileNotFoundError)

        captured_set_calls = {}

        def fake_set_value_ex(key, name, reserved, reg_type, value):
            captured_set_calls[name] = value

        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.REG_EXPAND_SZ = 2
        mock_winreg.REG_SZ = 1
        mock_winreg.OpenKey.return_value = mock_key
        mock_winreg.QueryValueEx.side_effect = FileNotFoundError
        mock_winreg.SetValueEx.side_effect = fake_set_value_ex

        mock_ctypes = MagicMock()

        with (
            patch.object(
                type(cfg),
                "chemsmart_package_path",
                new_callable=lambda: property(lambda self: fake_pkg_path),
            ),
            patch.dict(
                sys.modules, {"winreg": mock_winreg, "ctypes": mock_ctypes}
            ),
        ):
            cfg._update_windows_env()

        # SetValueEx should have been called at least for PATH
        mock_winreg.SetValueEx.assert_called()

    def test_update_windows_env_handles_missing_winreg(self):
        """_update_windows_env must not raise when winreg is unavailable."""
        cfg = Config()
        with patch.dict(sys.modules, {"winreg": None}):
            # Should log a warning and return gracefully, not raise
            cfg._update_windows_env()


class TestWindowsUpdateEnvUtil:
    """Tests for the standalone chemsmart.utils.utils.windows_update_env function."""

    def test_update_windows_env_util_adds_paths(self, tmp_path):
        """windows_update_env writes directories to the registry PATH."""
        fake_pkg = str(tmp_path / "pkg")
        paths = [fake_pkg, str(tmp_path / "cli")]

        mock_key = MagicMock()
        mock_key.__enter__ = lambda self: self
        mock_key.__exit__ = MagicMock(return_value=False)

        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.REG_EXPAND_SZ = 2
        mock_winreg.REG_SZ = 1
        mock_winreg.OpenKey.return_value = mock_key
        mock_winreg.QueryValueEx.side_effect = FileNotFoundError

        mock_ctypes = MagicMock()

        with patch.dict(
            sys.modules, {"winreg": mock_winreg, "ctypes": mock_ctypes}
        ):
            update_windows_env(paths, fake_pkg)

        mock_winreg.SetValueEx.assert_called()

    def test_update_windows_env_util_handles_missing_winreg(self):
        """windows_update_env must not raise when winreg is unavailable."""
        with patch.dict(sys.modules, {"winreg": None}):
            update_windows_env(["/some/path"], "/some/path")


class TestUpdatePowershellProfiles:
    """Tests for chemsmart.utils.io.update_powershell_profiles."""

    def test_creates_profile_with_alias(self, tmp_path):
        """Creates a new profile containing the Set-Alias declaration."""
        ps_profile = (
            tmp_path
            / "Documents"
            / "WindowsPowerShell"
            / "Microsoft.PowerShell_profile.ps1"
        )
        update_powershell_profiles(
            [ps_profile],
            ["Set-Alias -Name chemsmart -Value chemsmart.exe"],
        )
        assert ps_profile.exists()
        content = ps_profile.read_text(encoding="utf-8")
        assert "chemsmart initialize" in content
        assert "Set-Alias -Name chemsmart -Value chemsmart.exe" in content

    def test_replaces_existing_block(self, tmp_path):
        """Re-running update_powershell_profiles replaces the old block."""
        ps_profile = tmp_path / "profile.ps1"
        ps_profile.write_text(
            "# >>> chemsmart initialize >>>\n"
            "function chemsmart { python -m chemsmart.cli.main $args }\n"
            "# <<< chemsmart initialize <<<\n",
            encoding="utf-8",
        )
        update_powershell_profiles(
            [ps_profile],
            ["Set-Alias -Name chemsmart -Value chemsmart.exe"],
        )
        content = ps_profile.read_text(encoding="utf-8")
        assert "function chemsmart" not in content
        assert "Set-Alias -Name chemsmart -Value chemsmart.exe" in content
        assert (
            content.count("chemsmart initialize") == 2
        )  # BEGIN + END markers

    def test_migrates_legacy_profile_entries(self, tmp_path):
        """Old-style '# Added by chemsmart installer' blocks are replaced."""
        ps_profile = tmp_path / "profile.ps1"
        ps_profile.write_text(
            "# some existing content\n"
            "\n# Added by chemsmart installer\n"
            '$env:PATH = "C:\\old\\cli;$env:PATH"\n'
            "\n",
            encoding="utf-8",
        )
        update_powershell_profiles(
            [ps_profile],
            ["Set-Alias -Name chemsmart -Value chemsmart.exe"],
        )
        content = ps_profile.read_text(encoding="utf-8")
        # Legacy PATH entry must be removed
        assert "C:\\old\\cli" not in content
        # New alias must be present
        assert "Set-Alias -Name chemsmart -Value chemsmart.exe" in content
        # Original non-chemsmart content must be preserved
        assert "some existing content" in content


class TestConfigSetupEnvironment:
    """Tests for Config.setup_environment Unix shell config update."""

    def test_setup_environment_updates_shell_config(self, tmp_path):
        """On Unix, setup_environment should write env vars into the shell rc."""
        dest = tmp_path / ".chemsmart"
        shell_rc = tmp_path / ".bashrc"
        shell_rc.write_text("", encoding="utf-8")

        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch.object(
                type(cfg),
                "shell_config",
                new_callable=lambda: property(lambda self: shell_rc),
            ),
            patch.object(
                type(cfg),
                "env_vars",
                new_callable=lambda: property(
                    lambda self: ['export FOO="bar"']
                ),
            ),
            patch(
                "chemsmart.cli.config.platform.system", return_value="Linux"
            ),
        ):
            cfg.setup_environment()

        content = shell_rc.read_text(encoding="utf-8")
        assert "Added by chemsmart installer" in content
        assert 'export FOO="bar"' in content

    def test_setup_environment_no_duplicate_shell_config(self, tmp_path):
        """setup_environment should not write env vars twice."""
        dest = tmp_path / ".chemsmart"
        dest.mkdir()
        shell_rc = tmp_path / ".bashrc"
        shell_rc.write_text(
            "# Added by chemsmart installer\n", encoding="utf-8"
        )

        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_dest",
                new_callable=lambda: property(lambda self: dest),
            ),
            patch.object(
                type(cfg),
                "shell_config",
                new_callable=lambda: property(lambda self: shell_rc),
            ),
            patch.object(
                type(cfg),
                "env_vars",
                new_callable=lambda: property(
                    lambda self: ['export FOO="bar"']
                ),
            ),
            patch(
                "chemsmart.cli.config.platform.system", return_value="Linux"
            ),
        ):
            cfg.setup_environment()
            cfg.setup_environment()

        content = shell_rc.read_text(encoding="utf-8")
        assert content.count("Added by chemsmart installer") == 1


class TestServerCommands:
    """``chemsmart config server`` sets up the server folder;
    ``chemsmart update server`` updates the files in it."""

    @staticmethod
    def _patch_config(tmp_path, conda_folder):
        """Point Config at ``tmp_path/.chemsmart`` with a fixed conda and
        CHEMSMART export lines."""
        return (
            patch.object(
                Config,
                "chemsmart_dest",
                new_callable=lambda: property(
                    lambda self: tmp_path / ".chemsmart"
                ),
            ),
            patch(
                "chemsmart.utils.environment.conda_folder",
                **(
                    {"side_effect": FileNotFoundError("Conda not found.")}
                    if conda_folder is None
                    else {"return_value": conda_folder}
                ),
            ),
            patch(
                "chemsmart.utils.environment.chemsmart_export_lines",
                return_value=['export PATH="/pkg:$PATH"'],
            ),
        )

    def test_config_server_sets_up_missing_folder(self, tmp_path):
        a, b, c = self._patch_config(tmp_path, "/home/user/miniconda3")
        with a, b, c:
            result = invoke_config_server()

        assert result.exit_code == 0, result.output
        server_dir = tmp_path / ".chemsmart" / "server"
        packaged = resources.files("chemsmart.settings").joinpath(
            "templates", ".chemsmart", "server"
        )
        assert sorted(p.name for p in server_dir.iterdir()) == sorted(
            t.name for t in packaged.iterdir()
        )
        for yaml_file in server_dir.glob("*.yaml"):
            text = yaml_file.read_text(encoding="utf-8")
            assert text.count('export PATH="/pkg:$PATH"') == 1, yaml_file
            active = [
                line
                for line in text.splitlines()
                if not line.lstrip().startswith("#")
            ]
            # comments (e.g. an example EXEFOLDER) keep the placeholder
            assert not any("~/miniconda3" in line for line in active)
            assert "/home/user/miniconda3/etc/profile.d/conda.sh" in text

    def test_config_server_leaves_existing_folder_alone(
        self, tmp_path, caplog
    ):
        yaml_file = write_server_yaml(
            tmp_path / ".chemsmart",
            "mine.yaml",
            """
            XTB:
                CONDA_ENV: |
                    source ~/anaconda3/etc/profile.d/conda.sh
            """,
        )
        before = yaml_file.read_text(encoding="utf-8")
        a, b, c = self._patch_config(tmp_path, "/opt/conda")
        with a, b, c, caplog.at_level("INFO"):
            result = invoke_config_server()

        assert result.exit_code == 0, result.output
        assert yaml_file.read_text(encoding="utf-8") == before
        assert [p.name for p in yaml_file.parent.iterdir()] == ["mine.yaml"]
        assert "chemsmart update server" in caplog.text

    def test_config_server_copy_failure_is_a_cli_error(self, tmp_path):
        a, b, c = self._patch_config(tmp_path, "/opt/conda")
        with (
            a,
            b,
            c,
            patch(
                "chemsmart.cli.update.shutil.copyfileobj",
                side_effect=PermissionError(13, "Permission denied"),
            ),
        ):
            result = invoke_config_server()

        assert result.exit_code != 0
        assert "Could not set up" in result.output
        assert "Permission denied" in result.output

    def test_copied_server_files_failing_to_configure_only_warn(
        self, tmp_path, caplog
    ):
        from chemsmart.cli.update import ServerUpdateError, ServerUpdater

        a, b, c = self._patch_config(tmp_path, "/opt/conda")
        with (
            a,
            b,
            c,
            patch.object(
                ServerUpdater,
                "update",
                side_effect=ServerUpdateError("bad yaml"),
            ),
            caplog.at_level("WARNING"),
        ):
            result = invoke_config_server()

        assert result.exit_code == 0, result.output
        assert (tmp_path / ".chemsmart" / "server" / "SLURM.yaml").is_file()
        assert "bad yaml" in caplog.text
        assert "chemsmart update server" in caplog.text

    def test_update_server_syncs_with_scheduler_template_and_conda(
        self, tmp_path
    ):
        yaml_file = write_server_yaml(
            tmp_path / ".chemsmart",
            "SLURM.yaml",
            """
            SERVER:
                SCHEDULER: SLURM
                EXTRA_COMMANDS: |
                    #extra commands to activate chemsmart environment in submission script
                    export PATH="/pkg:$PATH"
                    export PATH="/pkg:$PATH"
            PYSCF:
                EXEFOLDER: "/env/bin"
            XTB:
                EXEFOLDER: Null
                CONDA_ENV: |
                    source ~/anaconda3/etc/profile.d/conda.sh
                    conda activate ~/anaconda3/envs/chemsmart
            """,
        )
        a, b, c = self._patch_config(tmp_path, "/home/user/miniconda3")
        with a, b, c:
            result = invoke_update_server(tmp_path / ".chemsmart")
            text = yaml_file.read_text(encoding="utf-8")
            rerun = invoke_update_server(tmp_path / ".chemsmart")

        assert result.exit_code == 0, result.output
        assert "SLURM.yaml (template SLURM.yaml):" in result.output
        data = read_yaml_file(yaml_file)
        assert {"GAUSSIAN", "ORCA", "CREST", "NCIPLOT"} <= set(data)
        assert data["PYSCF"]["EXEFOLDER"] == "/env/bin"
        assert "LOCAL_RUN" not in data["PYSCF"]
        assert "    # LOCAL_RUN: true" in text
        assert text.count('export PATH="/pkg:$PATH"') == 1
        assert "anaconda3" not in text and "~/miniconda3" not in text
        assert "conda activate /home/user/miniconda3/envs/chemsmart" in text
        assert rerun.exit_code == 0, rerun.output
        assert "already up to date" in rerun.output
        assert yaml_file.read_text(encoding="utf-8") == text

    def test_update_server_keeps_conda_paths_when_conda_not_found(
        self, tmp_path
    ):
        yaml_file = write_server_yaml(
            tmp_path / ".chemsmart",
            "local.yaml",
            """
            XTB:
                CONDA_ENV: |
                    source ~/anaconda3/etc/profile.d/conda.sh
            """,
        )
        a, b, c = self._patch_config(tmp_path, None)
        with a, b, c:
            result = invoke_update_server(tmp_path / ".chemsmart")

        assert result.exit_code == 0, result.output
        assert "source ~/anaconda3/etc/profile.d/conda.sh" in (
            yaml_file.read_text(encoding="utf-8")
        )

    def test_update_configs_is_a_deprecated_alias(self, tmp_path, caplog):
        yaml_file = write_server_yaml(
            tmp_path / ".chemsmart",
            "local.yaml",
            "SERVER:\n    SCHEDULER: null\nXTB:\n",
        )
        a, b, c = self._patch_config(tmp_path, "/opt/conda")
        with a, b, c, caplog.at_level("WARNING"):
            result = invoke_update_server(
                tmp_path / ".chemsmart", command="configs"
            )

        assert result.exit_code == 0, result.output
        assert "deprecated" in caplog.text
        assert "chemsmart update server" in caplog.text
        assert read_yaml_file(yaml_file)["XTB"]["LOCAL_RUN"] is True


class TestConfigurePathsInteractively:
    """Tests for Config.configure_paths_interactively."""

    def test_updates_yaml_for_provided_paths(self, tmp_path):
        """When the user provides all three paths, update_yaml_files is called for each."""
        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_server",
                new_callable=lambda: property(lambda self: tmp_path),
            ),
            patch("chemsmart.cli.config.update_yaml_files") as mock_update,
            patch("chemsmart.cli.config.click.prompt") as mock_prompt,
        ):
            mock_prompt.side_effect = [
                "/path/to/g16",
                "/path/to/orca",
                "/path/to/nci",
                "/path/to/scratch",
                "/path/to/ccdc",
            ]
            with patch.object(Config, "configure_ccdc") as mock_ccdc:
                cfg.configure_paths_interactively()

        mock_ccdc.assert_called_once_with("/path/to/ccdc")
        assert mock_update.call_count == 4
        mock_update.assert_any_call(tmp_path, "~/bin/g16", "/path/to/g16")
        mock_update.assert_any_call(
            tmp_path, "~/bin/orca_6_0_0", "/path/to/orca"
        )
        mock_update.assert_any_call(tmp_path, "~/bin/nciplot", "/path/to/nci")
        mock_update.assert_any_call(tmp_path, "~/scratch", "/path/to/scratch")

    def test_skips_when_all_prompts_empty(self, tmp_path):
        """When the user presses Enter for all prompts, no YAML updates are made."""
        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_server",
                new_callable=lambda: property(lambda self: tmp_path),
            ),
            patch("chemsmart.cli.config.update_yaml_files") as mock_update,
            patch("chemsmart.cli.config.click.prompt", return_value=""),
            patch.object(Config, "configure_ccdc") as mock_ccdc,
        ):
            cfg.configure_paths_interactively()

        mock_update.assert_not_called()
        mock_ccdc.assert_not_called()

    def test_partial_paths_updates_only_provided(self, tmp_path):
        """Only paths that the user fills in are updated; skipped ones are ignored."""
        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_server",
                new_callable=lambda: property(lambda self: tmp_path),
            ),
            patch("chemsmart.cli.config.update_yaml_files") as mock_update,
            patch("chemsmart.cli.config.click.prompt") as mock_prompt,
        ):
            # Provide Gaussian, skip ORCA and NCIPLOT
            mock_prompt.side_effect = ["/opt/g16", "", "", "", ""]
            cfg.configure_paths_interactively()

        assert mock_update.call_count == 1
        mock_update.assert_called_once_with(tmp_path, "~/bin/g16", "/opt/g16")

    def test_handles_eof_gracefully(self, tmp_path):
        """When stdin raises EOFError (non-interactive), all paths are skipped."""
        cfg = Config()
        with (
            patch.object(
                type(cfg),
                "chemsmart_server",
                new_callable=lambda: property(lambda self: tmp_path),
            ),
            patch("chemsmart.cli.config.update_yaml_files") as mock_update,
            patch("chemsmart.cli.config.click.prompt", side_effect=EOFError),
            patch.object(Config, "configure_ccdc") as mock_ccdc,
        ):
            cfg.configure_paths_interactively()

        mock_update.assert_not_called()
        mock_ccdc.assert_not_called()

    def test_ccdc_folder_replaces_placeholder_at_install(
        self, tmp_path, monkeypatch, make_ccdc_folder
    ):
        """Installation (setup_environment copies the templates, then the
        prompts run) fills the CCDC paths from the entered CCDC folder."""
        from ruamel.yaml import YAML

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        folder = make_ccdc_folder("CCDC software")
        cfg = Config()
        with resources.as_file(cfg.chemsmart_template) as src_dir:
            shutil.copytree(src_dir, cfg.chemsmart_dest)
        with (
            patch("chemsmart.cli.config.update_yaml_files"),
            patch(
                "chemsmart.cli.config.click.prompt",
                side_effect=["", "", "", "", f"  {folder}  "],
            ),
        ):
            cfg.configure_paths_interactively()

        data = YAML().load(
            cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        )
        assert data["CCDC"] == {"CSDHOME": f"{folder}/ccdc-software"}

    def test_missing_ccdc_folder_does_not_abort_install(
        self, tmp_path, monkeypatch, caplog
    ):
        """A nonexistent CCDC folder is reported and skipped, leaving the
        template placeholder in place instead of failing installation."""
        from chemsmart.io.molecules.ccdc import CCDC_FOLDER_PLACEHOLDER

        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        cfg = Config()
        with resources.as_file(cfg.chemsmart_template) as src_dir:
            shutil.copytree(src_dir, cfg.chemsmart_dest)
        with (
            patch("chemsmart.cli.config.update_yaml_files"),
            patch(
                "chemsmart.cli.config.click.prompt",
                side_effect=["", "", "", "", str(tmp_path / "nonexistent")],
            ),
        ):
            cfg.configure_paths_interactively()

        assert "CCDC folder not found" in caplog.text
        assert CCDC_FOLDER_PLACEHOLDER in (
            cfg.chemsmart_usersettings.read_text(encoding="utf-8")
        )


class TestConfigPySCF:
    """Tests for the ``chemsmart config pyscf`` command."""

    @staticmethod
    def _interpreter_name():
        return "python.exe" if platform.system() == "Windows" else "python"

    @staticmethod
    def _invoke(dest, args):
        """Invoke ``chemsmart config pyscf`` against an isolated dest."""
        with patch.object(
            Config,
            "chemsmart_dest",
            new_callable=lambda: property(lambda self: dest),
        ):
            return CliRunner().invoke(config, ["pyscf"] + args)

    def test_missing_folder_is_rejected(self, tmp_path):
        """A path that is not a directory must not be recorded."""
        dest = tmp_path / ".chemsmart"
        missing = tmp_path / "no_such_bin"
        result = self._invoke(dest, ["-f", str(missing)])
        assert result.exit_code != 0
        assert "PySCF bin directory not found" in result.output

    def test_folder_without_interpreter_is_rejected(self, tmp_path):
        """A bin directory with no python must not be recorded."""
        dest = tmp_path / ".chemsmart"
        empty_bin = tmp_path / "bin"
        empty_bin.mkdir()
        result = self._invoke(dest, ["-f", str(empty_bin)])
        assert result.exit_code != 0
        assert "No Python interpreter found" in result.output

    def test_server_yaml_without_a_pyscf_block_gains_one(self, tmp_path):
        """A server file older than PySCF support must not be skipped."""
        dest = tmp_path / ".chemsmart"
        server_dir = dest / "server"
        server_dir.mkdir(parents=True)
        server_yaml = server_dir / "old.yaml"
        server_yaml.write_text(
            "GAUSSIAN:\n    EXEFOLDER: /opt/g16\n", encoding="utf-8"
        )

        pyscf_bin = tmp_path / "bin"
        pyscf_bin.mkdir()
        (pyscf_bin / self._interpreter_name()).touch()

        result = self._invoke(dest, ["-f", str(pyscf_bin)])
        assert result.exit_code == 0, result.output

        parsed = read_yaml_file(server_yaml)
        assert parsed["PYSCF"]["EXEFOLDER"] == str(pyscf_bin)
        assert parsed["GAUSSIAN"]["EXEFOLDER"] == "/opt/g16"

    def test_interpreter_folder_is_written_to_server_yaml(self, tmp_path):
        """A valid bin directory is recorded as the PYSCF EXEFOLDER."""
        dest = tmp_path / ".chemsmart"
        server_dir = dest / "server"
        server_dir.mkdir(parents=True)
        server_yaml = server_dir / "local.yaml"
        server_yaml.write_text(
            "PYSCF:\n"
            "    # EXEFOLDER: ~/miniconda3/envs/pyscf-gpu/bin\n"
            "    LOCAL_RUN: True\n"
            "    SCRATCH: False\n",
            encoding="utf-8",
        )

        pyscf_bin = tmp_path / "bin"
        pyscf_bin.mkdir()
        (pyscf_bin / self._interpreter_name()).touch()

        result = self._invoke(dest, ["-f", str(pyscf_bin)])
        assert result.exit_code == 0, result.output

        updated = server_yaml.read_text(encoding="utf-8")
        # Compare the loaded value: on Windows the path is written as a
        # quoted YAML string with escaped backslashes.
        assert yaml.safe_load(updated)["PYSCF"]["EXEFOLDER"] == str(pyscf_bin)
        # The rest of the block must survive a targeted field update.
        assert "LOCAL_RUN: True" in updated
        assert "SCRATCH: False" in updated


class TestSetProgramExefolder:
    """Targeted EXEFOLDER updates that leave the rest of the file alone."""

    def _set(self, tmp_path, text):
        server_yaml = tmp_path / "server.yaml"
        server_yaml.write_text(text, encoding="utf-8")
        set_program_exefolder(tmp_path, "PYSCF", "/env/bin")
        return server_yaml

    @pytest.mark.parametrize("name", ["PBS", "SLURM", "local"])
    def test_packaged_server_template_is_updated(self, tmp_path, name):
        template = (
            Path(chemsmart.__file__).parent
            / "settings"
            / "templates"
            / ".chemsmart"
            / "server"
            / f"{name}.yaml"
        )
        server_yaml = tmp_path / "server.yaml"
        server_yaml.write_text(
            template.read_text(encoding="utf-8"), encoding="utf-8"
        )
        before = read_yaml_file(server_yaml)

        set_program_exefolder(tmp_path, "PYSCF", "/env/bin")

        after = read_yaml_file(server_yaml)
        assert after["PYSCF"]["EXEFOLDER"] == "/env/bin"
        assert after["GAUSSIAN"] == before["GAUSSIAN"]
        assert after["ORCA"] == before["ORCA"]

    def test_block_without_the_field_gains_it_before_the_next_block(
        self, tmp_path
    ):
        server_yaml = self._set(
            tmp_path,
            "PYSCF:\n    SCRATCH: False\nGAUSSIAN:\n    EXEFOLDER: /g16\n",
        )
        parsed = read_yaml_file(server_yaml)
        assert parsed["PYSCF"] == {"SCRATCH": False, "EXEFOLDER": "/env/bin"}
        assert parsed["GAUSSIAN"]["EXEFOLDER"] == "/g16"

    def test_block_at_end_of_file_gains_the_field(self, tmp_path):
        server_yaml = self._set(tmp_path, "PYSCF:\n    SCRATCH: False\n")
        assert read_yaml_file(server_yaml)["PYSCF"]["EXEFOLDER"] == "/env/bin"

    @pytest.mark.parametrize(
        "field",
        ["EXEFOLDER:", "# EXEFOLDER:", "EXEFOLDER: /old", "# EXEFOLDER: /old"],
    )
    def test_existing_or_commented_field_is_replaced(self, tmp_path, field):
        server_yaml = self._set(tmp_path, f"PYSCF:\n    {field}\n")
        assert read_yaml_file(server_yaml) == {
            "PYSCF": {"EXEFOLDER": "/env/bin"}
        }

    def test_file_without_a_trailing_newline_stays_valid(self, tmp_path):
        server_yaml = self._set(tmp_path, "GAUSSIAN:\n    EXEFOLDER: /g16")
        parsed = read_yaml_file(server_yaml)
        assert parsed["GAUSSIAN"]["EXEFOLDER"] == "/g16"
        assert parsed["PYSCF"]["EXEFOLDER"] == "/env/bin"

    def test_missing_directory_is_a_no_op(self, tmp_path):
        missing = tmp_path / "no_such_dir"
        set_program_exefolder(missing, "PYSCF", "/env/bin")
        assert not missing.exists()

    def test_config_exposes_the_pyscf_folder(self, tmp_path):
        with patch.object(
            Config,
            "chemsmart_dest",
            new_callable=lambda: property(lambda self: tmp_path),
        ):
            assert Config().chemsmart_pyscf == tmp_path / "pyscf"


class TestUpdateYamlFilesFunction:
    """Direct tests for the module-level update_yaml_files helper."""

    def test_replaces_value_in_all_yaml_files(self, tmp_path, write_tmp_file):
        write_tmp_file("a.yaml", "path: ~/bin/g16\nother: value\n")
        write_tmp_file("b.txt", "path: ~/bin/g16\n")

        update_yaml_files(tmp_path, "~/bin/g16", "/opt/g16")

        assert (tmp_path / "a.yaml").read_text(
            encoding="utf-8"
        ) == "path: /opt/g16\nother: value\n"
        # non-.yaml files are left untouched
        assert (tmp_path / "b.txt").read_text(
            encoding="utf-8"
        ) == "path: ~/bin/g16\n"

    def test_missing_target_directory_is_a_no_op(self, tmp_path):
        missing = tmp_path / "does_not_exist"
        # Should not raise even though the directory doesn't exist.
        update_yaml_files(missing, "~/bin/g16", "/opt/g16")


class TestConfigGroupDefaultInvocation:
    """Covers the `config` group's own callback when invoked with no
    subcommand: it runs setup_environment() + configure_paths_interactively().
    """

    def test_no_subcommand_runs_setup_and_interactive_configuration(self):
        runner = CliRunner()
        with (
            patch.object(Config, "setup_environment") as mock_setup,
            patch.object(
                Config, "configure_paths_interactively"
            ) as mock_interactive,
        ):
            result = runner.invoke(config, [])
        assert result.exit_code == 0, result.output
        mock_setup.assert_called_once()
        mock_interactive.assert_called_once()


class TestConfigSoftwareFolderCommands:
    """Covers the gaussian/orca/nciplot/scratch subcommands, which all
    share the same "if '~' in folder: validate expanded path exists"
    plus update_yaml_files pattern."""

    def _invoke(self, subcommand, folder):
        runner = CliRunner()
        with patch("chemsmart.cli.config.update_yaml_files") as mock_update:
            result = runner.invoke(config, [subcommand, "--folder", folder])
        return result, mock_update

    def test_gaussian_updates_yaml_with_absolute_path(self):
        result, mock_update = self._invoke("gaussian", "/opt/g16")
        assert result.exit_code == 0, result.output
        mock_update.assert_called_once()
        args = mock_update.call_args[0]
        assert args[1] == "~/bin/g16"
        assert args[2] == "/opt/g16"

    def test_gaussian_expands_and_validates_tilde_path(self, tmp_path):
        with patch(
            "chemsmart.cli.config.os.path.expanduser",
            return_value=str(tmp_path),
        ):
            result, mock_update = self._invoke("gaussian", "~/bin/g16")
        assert result.exit_code == 0, result.output
        mock_update.assert_called_once()

    def test_gaussian_tilde_path_not_found_raises(self):
        result, _ = self._invoke("gaussian", "~/no/such/g16/folder/at/all")
        assert result.exit_code != 0
        assert isinstance(result.exception, AssertionError)

    def test_orca_updates_yaml_with_absolute_path(self):
        result, mock_update = self._invoke("orca", "/opt/orca")
        assert result.exit_code == 0, result.output
        args = mock_update.call_args[0]
        assert args[1] == "~/bin/orca_6_0_0"
        assert args[2] == "/opt/orca"

    def test_orca_tilde_path_not_found_raises(self):
        result, _ = self._invoke("orca", "~/no/such/orca/folder/at/all")
        assert result.exit_code != 0
        assert isinstance(result.exception, AssertionError)

    def test_nciplot_updates_yaml_with_absolute_path(self):
        result, mock_update = self._invoke("nciplot", "/opt/nciplot")
        assert result.exit_code == 0, result.output
        args = mock_update.call_args[0]
        assert args[1] == "~/bin/nciplot"
        assert args[2] == "/opt/nciplot"

    def test_nciplot_tilde_path_not_found_raises(self):
        result, _ = self._invoke("nciplot", "~/no/such/nciplot/folder")
        assert result.exit_code != 0
        assert isinstance(result.exception, AssertionError)

    def test_scratch_updates_yaml_with_absolute_path(self):
        result, mock_update = self._invoke("scratch", "/opt/scratch")
        assert result.exit_code == 0, result.output
        args = mock_update.call_args[0]
        assert args[1] == "~/scratch"
        assert args[2] == "/opt/scratch"

    def test_scratch_tilde_path_not_found_raises(self):
        result, _ = self._invoke("scratch", "~/no/such/scratch/folder")
        assert result.exit_code != 0
        assert isinstance(result.exception, AssertionError)
