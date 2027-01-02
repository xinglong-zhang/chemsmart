import builtins
import os
import re
import tempfile
from collections.abc import Mapping
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import yaml
from click.testing import CliRunner

import chemsmart.cli.update as update_module
from chemsmart.cli.update import (
    DependencyUpdater,
    ProgramUpdateError,
    ProgramUpdater,
    ProjectUpdater,
    ServerUpdateError,
    ServerUpdater,
    ServerUpdateReport,
    TemplateUpdateError,
    TemplateUpdater,
    Updater,
    UserSettingsUpdater,
    VersionUpdater,
    update,
)
from chemsmart.io.yaml import YAMLSection
from chemsmart.settings.gaussian import YamlGaussianProjectSettings
from chemsmart.settings.orca import YamlORCAProjectSettings
from chemsmart.settings.pyscf import YamlPySCFProjectSettings
from chemsmart.settings.server_file import (
    COMMENTED_KEYS_NOTE,
    EXTRA_COMMANDS_MARKER,
    ServerFile,
)
from chemsmart.settings.settings import PACKAGED_CONFIG_DIR
from tests.helpers import (
    FakeYamlParser,
    invoke_update,
    invoke_update_server,
    project_job_settings,
    read_yaml_file,
    write_server_yaml,
    write_text_file,
)


def test_dependency_cli_delegates_to_dependency_updater(monkeypatch):
    called = False

    class FakeDependencyUpdater:
        def update(self):
            nonlocal called
            called = True

    monkeypatch.setattr(
        "chemsmart.cli.update.DependencyUpdater", FakeDependencyUpdater
    )

    result = CliRunner().invoke(update, ["deps"])

    assert result.exit_code == 0, result.output
    assert called


def test_version_cli_constructs_version_updater_with_cli_value(monkeypatch):
    seen_version = None
    called = False

    class FakeVersionUpdater:
        def __init__(self, version_number):
            nonlocal seen_version
            seen_version = version_number

        def update(self):
            nonlocal called
            called = True

    monkeypatch.setattr(
        "chemsmart.cli.update.VersionUpdater", FakeVersionUpdater
    )

    result = CliRunner().invoke(
        update, ["version", "--version-number", "9.8.7"]
    )

    assert result.exit_code == 0, result.output
    assert seen_version == "9.8.7"
    assert called


def test_version_updater_updates_version_files_in_order(tmp_path):
    version_file = tmp_path / "VERSION"
    pyproject_file = tmp_path / "pyproject.toml"
    docs_conf_file = tmp_path / "docs" / "source" / "conf.py"
    docs_conf_file.parent.mkdir(parents=True)

    version_file.write_text("0.1.9\n", encoding="utf-8")
    pyproject_file.write_text(
        'name = "chemsmart"\nversion = "0.1.9"  # keep pyproject comment\n',
        encoding="utf-8",
    )
    docs_conf_file.write_text(
        'project = "CHEMSMART"\nrelease = "0.1.9"  # keep docs comment\n',
        encoding="utf-8",
    )

    updater = VersionUpdater("4.5.6")
    updater._version_file_path = version_file
    updater._pyproject_path = pyproject_file
    updater._docs_conf_file_path = docs_conf_file

    updater.update()

    assert version_file.read_text(encoding="utf-8") == "4.5.6\n"
    assert (
        pyproject_file.read_text(encoding="utf-8")
        == 'name = "chemsmart"\nversion = "4.5.6"  # keep pyproject comment\n'
    )
    assert docs_conf_file.read_text(encoding="utf-8") == (
        'project = "CHEMSMART"\nrelease = "4.5.6"  # keep docs comment\n'
    )


class TestUpdater:
    """Tests for the Updater class focusing on dependency normalization."""

    def test_extract_pkg_name_normalization(self, tmp_path):
        """Test that package names are normalized correctly (PEP 503)."""
        updater = DependencyUpdater()

        # Create a temporary requirements file
        with tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=".txt", encoding="utf-8"
        ) as tmp:
            tmp.write("scikit_learn>=1.6.1\n")
            tmp.write("pandas>=2.0.0\n")
            tmp.write("some-package>=1.0.0\n")
            tmp_path = Path(tmp.name)

        try:
            # Mock the existing dependencies with dash notation
            existing_deps = {
                "scikit-learn>=1.6.0",  # Different version, dash notation
                "pandas>=2.0.0",  # Same version
                "some_package>=0.9.0",  # Different version, underscore notation
            }

            # Temporarily replace the method to return our mock dependencies
            original_method = updater._get_existing_dependencies
            updater._get_existing_dependencies = lambda: existing_deps

            try:
                # Get missing dependencies
                missing = updater._get_missing_dependencies(tmp_path)

                # Assert no duplicates are found
                # scikit_learn should match scikit-learn
                # pandas should match pandas
                # some-package should match some_package
                assert (
                    len(missing) == 0
                ), f"Expected no missing deps, got: {missing}"
            finally:
                # Restore original method
                updater._get_existing_dependencies = original_method
        finally:
            # Always cleanup temporary file
            tmp_path.unlink()

    def test_underscore_dash_equivalence(self, tmp_path):
        """Test that underscore and dash package
        names are treated as equivalent."""
        updater = DependencyUpdater()

        # Create a temporary requirements file with underscore
        with tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=".txt", encoding="utf-8"
        ) as tmp:
            tmp.write("pytest_mock>=3.14.0\n")
            tmp_path = Path(tmp.name)

        try:
            # Existing dependency with dash
            existing_deps = {"pytest-mock>=3.0.0"}

            original_method = updater._get_existing_dependencies
            updater._get_existing_dependencies = lambda: existing_deps

            try:
                missing = updater._get_missing_dependencies(tmp_path)

                # Should not consider pytest_mock as
                # missing since pytest-mock exists
                assert (
                    len(missing) == 0
                ), f"Expected no missing deps, got: {missing}"
            finally:
                updater._get_existing_dependencies = original_method
        finally:
            tmp_path.unlink()

    def test_dash_underscore_equivalence(self, tmp_path):
        """Test that dash and underscore package
        names are treated as equivalent."""
        updater = DependencyUpdater()

        # Create a temporary requirements file with dash
        with tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=".txt", encoding="utf-8"
        ) as tmp:
            tmp.write("scikit-learn>=1.6.1\n")
            tmp_path = Path(tmp.name)

        try:
            # Existing dependency with underscore
            existing_deps = {"scikit_learn>=1.5.0"}

            original_method = updater._get_existing_dependencies
            updater._get_existing_dependencies = lambda: existing_deps

            try:
                missing = updater._get_missing_dependencies(tmp_path)

                # Should not consider scikit-learn as
                # missing since scikit_learn exists
                assert (
                    len(missing) == 0
                ), f"Expected no missing deps, got: {missing}"
            finally:
                updater._get_existing_dependencies = original_method
        finally:
            tmp_path.unlink()

    def test_new_dependency_detected(self, tmp_path):
        """Test that genuinely new dependencies are still detected."""
        updater = DependencyUpdater()

        # Create a temporary requirements file
        with tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=".txt", encoding="utf-8"
        ) as tmp:
            tmp.write("new-package>=1.0.0\n")
            tmp.write("scikit-learn>=1.6.1\n")
            tmp_path = Path(tmp.name)

        try:
            # Existing dependencies without new-package
            existing_deps = {"scikit-learn>=1.6.0"}

            original_method = updater._get_existing_dependencies
            updater._get_existing_dependencies = lambda: existing_deps

            try:
                missing = updater._get_missing_dependencies(tmp_path)

                # Should detect new-package as missing, but not scikit-learn
                assert len(missing) == 1
                assert "new-package>=1.0.0" in missing
            finally:
                updater._get_existing_dependencies = original_method
        finally:
            tmp_path.unlink()


class TestConfigsUpdater:
    def test_update_config_updates_selected_files_by_missing_program(
        self,
        tmp_path,
        monkeypatch,
    ):
        fake_home = tmp_path / "home"
        monkeypatch.setenv("HOME", str(fake_home))
        # Windows expands "~" from USERPROFILE, not HOME.
        monkeypatch.setenv("USERPROFILE", str(fake_home))
        template = {
            "SERVER": {"TEMPLATE_VALUE": "should-not-be-copied"},
            "FAKE_PROGRAM_A": {"EXEFOLDER": None, "LOCAL_RUN": True},
            "FAKE_PROGRAM_B": {"EXEFOLDER": None, "LOCAL_RUN": True},
            "FAKE_PROGRAM_C": {"EXEFOLDER": None, "LOCAL_RUN": True},
        }
        monkeypatch.setattr(
            ServerUpdater,
            "_load_server_template",
            lambda self, name="local": template,
        )
        monkeypatch.setattr(
            ServerUpdater, "_is_interactive", staticmethod(lambda: True)
        )

        a_yaml = write_server_yaml(
            tmp_path,
            "A.yaml",
            """
            SERVER:
                USER_VALUE: preserved
            FAKE_PROGRAM_B:
                EXEFOLDER: /old/a-fake-b
            FAKE_PROGRAM_C:
                EXEFOLDER: /old/a-fake-c
            """,
        )
        b_yaml = write_server_yaml(
            tmp_path,
            "B.yaml",
            """
            SERVER:
                USER_VALUE: preserved
            FAKE_PROGRAM_A:
                EXEFOLDER: /old/b-fake-a
            FAKE_PROGRAM_C:
                EXEFOLDER: /old/b-fake-c
            """,
        )
        c_yaml = write_server_yaml(
            tmp_path,
            "C.yaml",
            """
            SERVER:
                USER_VALUE: preserved
            """,
        )
        unselected = write_server_yaml(
            tmp_path,
            "unselected.yaml",
            """
            SERVER:
                USER_VALUE: preserved
            """,
        )
        unselected_before = unselected.read_text(encoding="utf-8")

        prompts = []
        answers = iter(["~/path/to/fake-a", "nUlL", ""])

        def prompt_for_program(text, **kwargs):
            prompts.append(text)
            return next(answers)

        monkeypatch.setattr(update_module.click, "prompt", prompt_for_program)

        result = invoke_update_server(
            tmp_path, ["-s", "A", "-s", "B.yaml", "-s", "C"]
        )

        assert result.exit_code == 0, result.output
        assert "A.yaml (" in result.output
        assert "B.yaml (" in result.output
        assert "C.yaml (" in result.output
        assert "unselected.yaml" not in result.output
        assert len(prompts) == 3
        assert prompts[0].startswith("FAKE_PROGRAM_A EXEFOLDER")
        assert prompts[1].startswith("FAKE_PROGRAM_B EXEFOLDER")
        assert prompts[2].startswith("FAKE_PROGRAM_C EXEFOLDER")
        assert not any(
            filename in prompt
            for prompt in prompts
            for filename in ("A.yaml", "B.yaml", "C.yaml")
        )

        a_data = read_yaml_file(a_yaml)
        b_data = read_yaml_file(b_yaml)
        c_data = read_yaml_file(c_yaml)
        expanded_fake_a = str(fake_home / "path" / "to" / "fake-a")
        assert a_data["SERVER"] == {"USER_VALUE": "preserved"}
        assert a_data["FAKE_PROGRAM_A"] == {
            "EXEFOLDER": expanded_fake_a,
            "LOCAL_RUN": True,
        }
        assert a_data["FAKE_PROGRAM_B"] == {
            "EXEFOLDER": "/old/a-fake-b",
        }
        assert a_data["FAKE_PROGRAM_C"] == {
            "EXEFOLDER": "/old/a-fake-c",
        }
        assert b_data["FAKE_PROGRAM_A"] == {
            "EXEFOLDER": "/old/b-fake-a",
        }
        assert b_data["FAKE_PROGRAM_B"] == {
            "EXEFOLDER": None,
            "LOCAL_RUN": True,
        }
        assert b_data["FAKE_PROGRAM_C"] == {
            "EXEFOLDER": "/old/b-fake-c",
        }
        assert c_data["FAKE_PROGRAM_A"] == {
            "EXEFOLDER": expanded_fake_a,
            "LOCAL_RUN": True,
        }
        assert c_data["FAKE_PROGRAM_B"] == {
            "EXEFOLDER": None,
            "LOCAL_RUN": True,
        }
        assert c_data["FAKE_PROGRAM_C"] == {
            "EXEFOLDER": None,
            "LOCAL_RUN": True,
        }
        assert "EXEFOLDER: Null" in b_yaml.read_text(encoding="utf-8")
        assert "# LOCAL_RUN: true" in a_yaml.read_text(encoding="utf-8")
        c_text = c_yaml.read_text(encoding="utf-8")
        assert c_text.count("EXEFOLDER: Null") == 2
        assert "&id" not in c_text
        assert "*id" not in c_text
        assert unselected.read_text(encoding="utf-8") == unselected_before

    def test_update_config_missing_ruamel_shows_install_hint(
        self, tmp_path, monkeypatch
    ):
        original_import = builtins.__import__

        def fake_import(name, globals=None, locals=None, fromlist=(), level=0):
            if name == "ruamel.yaml":
                raise ModuleNotFoundError(name="ruamel")
            return original_import(name, globals, locals, fromlist, level)

        monkeypatch.setattr(builtins, "__import__", fake_import)

        result = invoke_update_server(tmp_path)

        assert result.exit_code != 0
        assert "ruamel.yaml is required" in result.output
        assert "pip install" in result.output
        assert "make env" in result.output
        assert "Traceback" not in result.output


class TestProgramUpdater:
    def test_update_programs_adds_missing_template_content_without_overwriting(
        self, tmp_path, monkeypatch
    ):
        assert ProgramUpdater._template_config_dir().is_dir()

        template_root = tmp_path / "templates" / ".chemsmart"
        config_root = tmp_path / "user" / ".chemsmart"

        write_text_file(
            template_root / "fake_a" / "existing.yaml", "template existing\n"
        )
        write_text_file(
            template_root / "fake_a" / "missing.yaml", "template missing\n"
        )
        write_text_file(
            template_root / "fake_a" / "nested" / "nested.yaml",
            "template nested\n",
        )
        write_text_file(
            template_root / "fake_b" / "new.yaml", "template new\n"
        )
        (template_root / "fake_empty").mkdir(parents=True)
        write_text_file(
            template_root / "server" / "ignored.yaml", "server template\n"
        )
        write_text_file(
            template_root / "usersettings.yaml", "user settings template\n"
        )

        existing = write_text_file(
            config_root / "fake_a" / "existing.yaml", "user existing\n"
        )
        custom = write_text_file(
            config_root / "fake_a" / "custom.yaml", "user custom\n"
        )
        personal = write_text_file(
            config_root / "custom_project" / "personal.yaml", "user personal\n"
        )

        monkeypatch.setattr(
            TemplateUpdater,
            "_template_config_dir",
            staticmethod(lambda: template_root),
        )

        result = invoke_update(config_root, "programs")

        assert result.exit_code == 0, result.output
        assert (
            "Added program folders:\n  fake_b\n  fake_empty" in result.output
        )
        assert not (config_root / "fake_a" / "missing.yaml").exists()

        result = invoke_update(config_root, "projects")

        assert result.exit_code == 0, result.output
        assert existing.read_text(encoding="utf-8") == "user existing\n"
        assert custom.read_text(encoding="utf-8") == "user custom\n"
        assert personal.read_text(encoding="utf-8") == "user personal\n"
        assert (config_root / "fake_a" / "missing.yaml").read_text(
            encoding="utf-8"
        ) == "template missing\n"
        assert (config_root / "fake_a" / "nested" / "nested.yaml").read_text(
            encoding="utf-8"
        ) == "template nested\n"
        assert (config_root / "fake_b" / "new.yaml").read_text(
            encoding="utf-8"
        ) == "template new\n"
        assert (config_root / "fake_empty").is_dir()
        assert not (config_root / "server").exists()
        assert not (config_root / "usersettings.yaml").exists()

        files_before = {
            path.relative_to(config_root): path.read_bytes()
            for path in config_root.rglob("*")
            if path.is_file()
        }
        repeated = invoke_update(config_root, "programs")
        files_after = {
            path.relative_to(config_root): path.read_bytes()
            for path in config_root.rglob("*")
            if path.is_file()
        }

        assert repeated.exit_code == 0, repeated.output
        assert "already up to date" in repeated.output
        assert files_after == files_before

    def test_update_programs_reports_errors_without_damaging_user_content(
        self, tmp_path, monkeypatch
    ):
        template_root = tmp_path / "templates" / ".chemsmart"
        config_root = tmp_path / "user" / ".chemsmart"
        write_text_file(
            template_root / "fake_a" / "settings.yaml", "template value\n"
        )
        conflicting_path = write_text_file(
            config_root / "fake_a", "user value\n"
        )

        monkeypatch.setattr(
            TemplateUpdater,
            "_template_config_dir",
            staticmethod(lambda: template_root),
        )

        result = invoke_update(config_root, "programs")

        assert result.exit_code != 0
        assert "Expected a directory" in result.output
        assert "Traceback" not in result.output
        assert conflicting_path.read_text(encoding="utf-8") == "user value\n"

        copy_config_root = tmp_path / "copy-user" / ".chemsmart"
        custom = write_text_file(
            copy_config_root / "custom.yaml", "user custom\n"
        )

        def fail_during_copy(source_file, destination_file):
            destination_file.write(b"partial content")
            raise OSError("copy failed")

        monkeypatch.setattr(
            update_module.shutil, "copyfileobj", fail_during_copy
        )

        copy_result = invoke_update(copy_config_root, "programs")

        assert copy_result.exit_code != 0
        assert "copy failed" in copy_result.output
        assert not (copy_config_root / "fake_a" / "settings.yaml").exists()
        assert custom.read_text(encoding="utf-8") == "user custom\n"


class TestProjectUpdater:
    """Existing project files are updated from the templates."""

    @staticmethod
    def _update(config_dir, text, name="gaussian/mine.yaml"):
        """Update one project file; return its report and new text."""
        path = write_text_file(config_dir / name, text)
        (report,) = ProjectUpdater(config_dir, add_settings=True).update()
        return report, path.read_text(encoding="utf-8")

    @pytest.fixture()
    def templates(self, tmp_path, monkeypatch):
        """Write templates that replace the bundled ones."""
        root = tmp_path / "templates"
        monkeypatch.setattr(update_module, "PACKAGED_CONFIG_DIR", str(root))

        def write(**texts):
            for name, text in texts.items():
                write_text_file(root / "gaussian" / f"{name}.yaml", text)

        return write

    def test_own_project_keeps_its_level_of_theory(self, tmp_path):
        """A DFT project must not become the template's DLPNO-CCSD(T)."""
        text = (
            "opt:\n    functional: pbe0\n    basis: def2-svp\n"
            "sp:\n    functional: pbe0\n    basis: def2-tzvp\n"
        )
        report, new = self._update(tmp_path, text, "orca/mine.yaml")
        assert yaml.safe_load(new) == yaml.safe_load(text)
        assert new.startswith(f"{text}    {COMMENTED_KEYS_NOTE}\n")
        assert "    # ab_initio: DLPNO-CCSD(T)\n" in new
        assert "ab_initio" in dict(report.commented_keys)["sp"]
        assert "opt" not in dict(report.commented_keys)

    @pytest.mark.parametrize("program", ["gaussian", "orca", "xtb", "pyscf"])
    def test_uncommented_lines_give_the_template(self, tmp_path, program):
        template = yaml.safe_load(
            (Path(PACKAGED_CONFIG_DIR) / program / "test.yaml").read_text()
        )
        first = next(iter(template))
        _, new = self._update(
            tmp_path, f"{first}:\n    mine: 1\n", f"{program}/mine.yaml"
        )
        uncommented = "\n".join(
            re.sub("^    # ", "    ", line).removeprefix("#")
            for line in new.splitlines()
            if line.strip() != COMMENTED_KEYS_NOTE
        )
        template[first]["mine"] = 1
        assert yaml.safe_load(uncommented) == template

    def test_second_update_changes_nothing(self, tmp_path):
        self._update(tmp_path, "gas:\n  basis: def2svp\n")
        (report,) = ProjectUpdater(tmp_path, add_settings=True).update()
        assert not report.changed
        assert report.summary_lines() == []

    def test_settings_added_to_the_template_later(self, tmp_path, templates):
        """They join the earlier comments, below the same note."""
        templates(test="gas:\n  a: 1\ntd:\n  b: 1\n")
        _, text = self._update(tmp_path, "gas:\n  x: 1\nmine:\n  y: 1\n")
        templates(test="gas:\n  a: 1\n  c: 1\ntd:\n  b: 1\nsolv:\n  d: 1\n")
        report, new = self._update(tmp_path, text)
        assert report.commented_keys == (("gas", ("c",)),)
        assert report.commented_sections == ("solv",)
        assert new.count(COMMENTED_KEYS_NOTE) == 2

    def test_copied_templates_are_up_to_date(self, tmp_path):
        assert "gaussian" in ProgramUpdater(tmp_path).update()
        reports = ProjectUpdater(tmp_path, add_settings=True).update()
        assert len(reports) > 10
        assert not any(r.changed or r.problem for r in reports)

    def test_template_of_the_same_name_comes_first(self, tmp_path, templates):
        templates(
            test="gas:\n  a: 1\ntd:\n  b: 1\n",
            special="gas:\n  c: 1\n",
        )
        report, _ = self._update(
            tmp_path, "gas:\n  x: 1\n", "gaussian/special.yaml"
        )
        assert report.commented_keys == (("gas", ("c",)),)
        assert report.commented_sections == ()

    def test_section_of_another_template_is_updated(self, tmp_path):
        """``qmmm`` is only in test_qmmm.yaml, not in test.yaml."""
        report, new = self._update(
            tmp_path, "qmmm:\n  high_level_basis: def2svp\n"
        )
        assert "high_level_functional" in dict(report.commented_keys)["qmmm"]
        assert report.commented_sections == ("opt", "sp", "td")
        assert yaml.safe_load(new) == {"qmmm": {"high_level_basis": "def2svp"}}

    def test_nested_settings_are_updated(self, tmp_path, templates):
        templates(
            test=(
                "gas:\n  basis: a\n  opt:\n    basis: b\n    steps: 5\n"
                "  ts:\n    basis: c\n"
            )
        )
        text = "gas:\n  opt:\n    basis: mine\n  basis: mine\n"
        report, new = self._update(tmp_path, text)
        assert report.commented_keys == (
            ("gas", ("ts",)),
            ("gas.opt", ("steps",)),
        )
        assert "    basis: mine\n    " + COMMENTED_KEYS_NOTE in new
        assert "    # steps: 5\n  basis: mine\n" in new
        assert "  # ts:\n  #   basis: c\n" in new
        assert yaml.safe_load(new) == yaml.safe_load(text)

    @pytest.mark.parametrize(
        "text",
        [
            "gas: Null\n#td:\n",
            "gas:\n  # a: 2\n  x: 1\n#td:\n#  b: 1\n",
        ],
        ids=["null", "commented-out"],
    )
    def test_choices_of_the_user_are_left_alone(
        self, tmp_path, templates, text
    ):
        templates(test="gas:\n  a: 1\ntd:\n  b: 1\n")
        report, new = self._update(tmp_path, text)
        assert not report.changed
        assert new == text

    def test_commented_section_does_not_hide_keys_above_it(
        self, tmp_path, templates
    ):
        """``a`` is commented out in ``td``, but missing from ``gas``."""
        templates(test="gas:\n  a: 1\ntd:\n  a: 1\n")
        report, new = self._update(tmp_path, "gas:\n  x: 1\n#td:\n#  a: 1\n")
        assert report.commented_keys == (("gas", ("a",)),)
        assert new.endswith("  # a: 1\n#td:\n#  a: 1\n")

    def test_empty_file_gains_only_comments(self, tmp_path, templates):
        templates(test="gas:\n  a: 1\n")
        _, new = self._update(tmp_path, "")
        assert new == f"{COMMENTED_KEYS_NOTE}\n#gas:\n#  a: 1\n"

    def test_program_defaults_are_not_a_project(self, tmp_path):
        write_text_file(tmp_path / "gaussian" / "defaults.yaml", "freq: 1\n")
        assert ProjectUpdater(tmp_path, add_settings=True).update() == []

    def test_command_reports_problems_and_updates_the_rest(self, tmp_path):
        folder = tmp_path / "gaussian"
        bad = write_text_file(folder / "bad.yaml", "gas: [\n")
        good = write_text_file(folder / "good.yaml", "opt:\n  basis: b\n")
        target = write_text_file(tmp_path / "shared.yaml", "gas:\n  x: 1\n")
        (folder / "link.yaml").symlink_to(target)

        result = invoke_update(
            tmp_path, "projects", "--with-existing", "--add-settings"
        )

        assert result.exit_code == 1
        assert "gaussian/bad.yaml:\n  not updated: " in result.output
        assert "gaussian/link.yaml:\n  not updated: " in result.output
        assert "1 project file(s) could not be updated" in result.output
        assert "gaussian/good.yaml:\n  added to opt as" in result.output
        assert "added sections as comments: sp, td" in result.output
        assert bad.read_text() == "gas: [\n"
        assert target.read_text() == "gas:\n  x: 1\n"
        assert "# functional" in good.read_text()

    OLD_NAMES = (
        "# My settings\n"
        "gas:  # structures\n"
        "  functional: m062x  # quotes required for string with spaces\n"
        "  basis: def2svp\n"
        "solv:\n"
        "  functional: m062x\n"
        "  basis: def2tzvp\n"
        "  ##solvent_id: water\n"
        "td:\n"
        "  functional: cam-b3lyp\n"
    )
    NEW_TEMPLATE = (
        "opt:\n  functional: b3lyp\n  basis: sto-3g\n"
        "sp:\n  functional: b3lyp\n  basis: sto-3g\n  solvent_id: toluene\n"
        "  freq: False\n"
        "td:\n  functional: b3lyp\n"
    )

    def test_renamed_sections_keep_the_settings(self, tmp_path, templates):
        templates(test=self.NEW_TEMPLATE)
        report, new = self._update(tmp_path, self.OLD_NAMES)
        assert report.renamed_sections == (("gas", "opt"), ("solv", "sp"))
        assert report.commented_keys == (("sp", ("freq",)),)
        assert report.commented_sections == ()
        assert new == self.OLD_NAMES.replace("gas:", "opt:").replace(
            "solv:", "sp:"
        ).replace("td:", f"  {COMMENTED_KEYS_NOTE}\n  # freq: False\ntd:")
        assert "  renamed section: gas -> opt" in report.summary_lines()

        (report,) = ProjectUpdater(tmp_path, add_settings=True).update()
        assert not report.changed

    @pytest.mark.parametrize(
        "program, yaml_cls",
        [
            ("gaussian", YamlGaussianProjectSettings),
            ("orca", YamlORCAProjectSettings),
            ("pyscf", YamlPySCFProjectSettings),
        ],
    )
    def test_renaming_with_the_bundled_templates_keeps_all_job_settings(
        self, tmp_path, program, yaml_cls
    ):
        text = (
            "gas:\n  functional: pbe0\n  basis: def2-svp\n"
            "solv:\n  functional: m062x\n  basis: def2-tzvp\n"
            "  solvent_model: smd\n  solvent_id: water\n"
        )
        path = write_text_file(tmp_path / program / "mine.yaml", text)
        before = project_job_settings(yaml_cls, str(path))

        (report,) = ProjectUpdater(tmp_path, add_settings=True).update()

        assert report.renamed_sections == (("gas", "opt"), ("solv", "sp"))
        assert set(yaml.safe_load(path.read_text())) == {"opt", "sp"}
        assert project_job_settings(yaml_cls, str(path)) == before

    def test_sections_keep_names_that_the_template_uses(
        self, tmp_path, templates
    ):
        """The templates come with the code that reads the files."""
        templates(test="gas:\n  basis: a\nsolv:\n  basis: b\n")
        report, new = self._update(tmp_path, self.OLD_NAMES)
        assert report.renamed_sections == ()
        assert set(yaml.safe_load(new)) == {"gas", "solv", "td"}

    @pytest.mark.parametrize(
        "text",
        ["gas:\n  basis: a\nopt:\n  basis: b\n", "{gas: {basis: a}}\n"],
        ids=["both-names", "in-braces"],
    )
    def test_section_that_cannot_be_renamed_is_reported(
        self, tmp_path, templates, text
    ):
        templates(test="opt:\n  basis: c\n")
        report, new = self._update(tmp_path, text)
        assert report.unrenamed_sections == (("gas", "opt"),)
        assert "not renamed, please edit by hand: gas -> opt" in "".join(
            report.summary_lines()
        )
        assert yaml.safe_load(new) == yaml.safe_load(text)

    def test_commented_out_section_with_an_old_name(self, tmp_path, templates):
        """It is not added a second time under its new name."""
        templates(test="opt:\n  a: 1\nsp:\n  a: 1\n")
        text = "sp:\n  a: 2\n#gas:\n#  a: 1\n"
        report, new = self._update(tmp_path, text)
        assert not report.changed
        assert new == text

    def test_only_sections_are_renamed_by_default(self, tmp_path):
        """Project settings are for the user to control."""
        path = write_text_file(tmp_path / "gaussian/mine.yaml", self.OLD_NAMES)
        (report,) = ProjectUpdater(tmp_path).update()
        assert report.renamed_sections == (("gas", "opt"), ("solv", "sp"))
        assert report.commented_keys == report.commented_sections == ()
        assert path.read_text() == self.OLD_NAMES.replace(
            "gas:", "opt:"
        ).replace("solv:", "sp:")

        (report,) = ProjectUpdater(tmp_path).update()
        assert not report.changed


class TestUpdateProjectsOptions:
    OWN = "opt:\n  basis: mine\n"

    @pytest.fixture()
    def files(self, tmp_path):
        """Project files that lack settings: one named as a template and one
        of the user's own."""
        return [
            write_text_file(tmp_path / "gaussian" / name, self.OWN)
            for name in ("test.yaml", "own.yaml")
        ]

    def test_only_missing_files_are_added_by_default(self, tmp_path, files):
        """Queued calculations may use the existing files."""
        files[0].chmod(0o444)
        before = [file.stat() for file in files]
        result = invoke_update(tmp_path, "projects")
        assert result.exit_code == 0, result.output
        assert "Added missing project files to:\n  gaussian\n" in result.output
        assert (tmp_path / "gaussian" / "test2.yaml").is_file()
        assert not (tmp_path / "orca").exists()
        assert all(file.read_text() == self.OWN for file in files)
        for file, old in zip(files, before):
            assert file.stat().st_mtime_ns == old.st_mtime_ns
            assert file.stat().st_mode == old.st_mode

        result = invoke_update(tmp_path, "projects")
        assert "No project files are missing; existing" in result.output
        assert "chemsmart update programs" in result.output

    @pytest.mark.parametrize(
        "with_existing, with_read_only",
        [(True, False), (False, True), (True, True)],
    )
    def test_each_option_updates_its_own_files(
        self, tmp_path, files, with_existing, with_read_only
    ):
        """A user may protect a file because calculations use it."""
        locked, own = files
        locked.chmod(0o444)
        options = ["projects", "--add-settings"]
        options += ["--with-existing"] * with_existing
        options += ["--with-read-only"] * with_read_only
        result = invoke_update(tmp_path, *options)
        assert result.exit_code == 0, result.output
        assert (tmp_path / "gaussian" / "test2.yaml").is_file()
        for file, selected in ((own, with_existing), (locked, with_read_only)):
            text = file.read_text()
            assert text.startswith(self.OWN)
            assert ("  # functional: " in text) is selected
            assert (text == self.OWN) is not selected
            assert yaml.safe_load(text) == yaml.safe_load(self.OWN)
        for text in (
            "gaussian/test.yaml:\n  not updated: ",
            "The file is read-only; use --with-read-only to update it",
        ):
            assert (text in result.output) is not with_read_only
        assert ("gaussian/own.yaml" in result.output) is with_existing
        assert not os.access(locked, os.W_OK)
        assert os.access(own, os.W_OK)

        if with_read_only:
            result = invoke_update(tmp_path, *options)
            expected = (
                "No project files needed updating."
                if with_existing
                else "the other existing files were not checked"
            )
            assert expected in result.output

    def test_help_explains_which_files_are_left_out(self, tmp_path):
        output = " ".join(
            invoke_update(tmp_path, "projects", "--help").output.split()
        )
        assert "existing project files, leaving out read-only files" in output
        assert "Check that no queued job uses them" in output

    def test_error_while_adding_files(self, tmp_path, files):
        (tmp_path / "gaussian" / "test2.yaml").mkdir()
        result = invoke_update(tmp_path, "projects")
        assert result.exit_code == 1
        assert "Expected a file" in result.output

    @pytest.mark.parametrize("options", [(), ("--no-add-settings",)])
    def test_settings_are_not_added_by_default(self, tmp_path, options):
        folder = tmp_path / "gaussian"
        old = write_text_file(folder / "old.yaml", "gas:\n  basis: mine\n")
        new = write_text_file(folder / "new.yaml", self.OWN)
        modified = new.stat().st_mtime_ns
        result = invoke_update(
            tmp_path, "projects", "--with-existing", *options
        )
        assert result.exit_code == 0, result.output
        assert "gaussian/old.yaml:\n  renamed section: gas" in result.output
        assert "as comments" not in result.output
        assert old.read_text() == new.read_text() == self.OWN
        assert new.stat().st_mtime_ns == modified

    def test_add_settings_needs_files_to_add_them_to(self, tmp_path, files):
        result = invoke_update(tmp_path, "projects", "--add-settings")
        assert result.exit_code == 2
        assert "needs --with-existing or --with-read-only" in result.output
        assert all(file.read_text() == self.OWN for file in files)
        assert not (tmp_path / "gaussian" / "test2.yaml").exists()


class TestUpdaterAbstractBase:
    def test_base_update_is_a_no_op_pass(self, dependency_updater):
        # Updater.update() is @abstractmethod with a `pass` body; concrete
        # subclasses always override it, so this only runs by calling the
        # base implementation directly against a subclass instance.
        assert Updater.update(dependency_updater) is None


class TestUpdaterPathProperties:
    def test_dependency_updater_properties_expose_private_attrs(
        self, dependency_updater, tmp_path
    ):
        assert dependency_updater.package_path == tmp_path
        assert dependency_updater.pyproject_path == tmp_path / "pyproject.toml"

    def test_version_updater_properties_expose_private_attrs(
        self, version_updater, tmp_path
    ):
        assert version_updater.pyproject_path == tmp_path / "pyproject.toml"
        assert version_updater.version_file_path == tmp_path / "VERSION"
        assert version_updater.docs_conf_file_path == tmp_path / "conf.py"


class TestGetExistingDependenciesFromPyproject:
    def test_missing_file_returns_empty_set(self, dependency_updater):
        assert (
            dependency_updater._get_existing_dependencies_from_pyproject()
            == set()
        )

    def test_reads_dependencies_from_project_table(self, dependency_updater):
        dependency_updater.pyproject_path.write_text(
            '[project]\ndependencies = ["numpy>=1.0", "click"]\n',
            encoding="utf-8",
        )
        deps = dependency_updater._get_existing_dependencies_from_pyproject()
        assert deps == {"numpy>=1.0", "click"}

    def test_missing_dependencies_key_returns_empty_set(
        self, dependency_updater
    ):
        dependency_updater.pyproject_path.write_text(
            '[project]\nname = "chemsmart"\n', encoding="utf-8"
        )
        assert (
            dependency_updater._get_existing_dependencies_from_pyproject()
            == set()
        )


class TestGetExistingDependenciesFromEnvironmentYml:
    def test_missing_file_returns_empty_set(
        self, dependency_updater, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        assert (
            dependency_updater._get_existing_dependencies_from_environment_yml()
            == set()
        )

    def test_reads_plain_string_deps(
        self, dependency_updater, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        write_text_file(
            tmp_path / "environment.yml",
            "dependencies:\n  - numpy\n  - pandas\n",
        )
        deps = (
            dependency_updater._get_existing_dependencies_from_environment_yml()
        )
        assert deps == {"numpy", "pandas"}

    def test_reads_pip_subsection_deps(
        self, dependency_updater, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        write_text_file(
            tmp_path / "environment.yml",
            "dependencies:\n"
            "  - numpy\n"
            "  - pip:\n"
            "    - click>=8.0\n"
            "    - requests\n",
        )
        deps = (
            dependency_updater._get_existing_dependencies_from_environment_yml()
        )
        assert deps == {"numpy", "click>=8.0", "requests"}


class TestGetExistingDependencies:
    def test_combines_pyproject_and_environment_yml(
        self, dependency_updater, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        dependency_updater.pyproject_path.write_text(
            '[project]\ndependencies = ["numpy"]\n', encoding="utf-8"
        )
        write_text_file(
            tmp_path / "environment.yml", "dependencies:\n  - pandas\n"
        )
        deps = dependency_updater._get_existing_dependencies()
        assert deps == {"numpy", "pandas"}


class TestGetMissingDependenciesFileHandling:
    def test_missing_requirements_file_returns_empty_set(
        self, dependency_updater, tmp_path
    ):
        missing = dependency_updater._get_missing_dependencies(
            tmp_path / "does_not_exist.txt"
        )
        assert missing == set()


class TestUpdateToml:
    def test_no_missing_dependencies_is_noop(
        self, dependency_updater, tmp_path
    ):
        dependency_updater.pyproject_path.write_text(
            '[project]\ndependencies = ["numpy"]\n', encoding="utf-8"
        )
        req_file = write_text_file(tmp_path / "requirements.txt", "numpy\n")

        original_text = dependency_updater.pyproject_path.read_text(
            encoding="utf-8"
        )
        dependency_updater._update_toml(req_file)
        assert (
            dependency_updater.pyproject_path.read_text(encoding="utf-8")
            == original_text
        )

    def test_appends_missing_dependency_with_gte_normalized(
        self, dependency_updater, tmp_path
    ):
        dependency_updater.pyproject_path.write_text(
            '[project]\ndependencies = ["numpy"]\n', encoding="utf-8"
        )
        req_file = write_text_file(
            tmp_path / "requirements.txt", "Click==8.1.0\n"
        )

        dependency_updater._update_toml(req_file)

        new_text = dependency_updater.pyproject_path.read_text(
            encoding="utf-8"
        )
        assert "click>=8.1.0" in new_text
        assert "numpy" in new_text


class TestGenerateRequirements:
    def test_returns_none_on_pipreqs_failure(self, dependency_updater):
        mock_process = MagicMock()
        mock_process.communicate.return_value = (b"", b"pipreqs error")
        mock_process.returncode = 1
        with patch(
            "chemsmart.cli.update.subprocess.Popen",
            return_value=mock_process,
        ):
            result = dependency_updater._generate_requirements()
        assert result is None

    def test_returns_tmp_path_on_success(self, dependency_updater):
        mock_process = MagicMock()
        mock_process.communicate.return_value = (b"done", b"")
        mock_process.returncode = 0
        with patch(
            "chemsmart.cli.update.subprocess.Popen",
            return_value=mock_process,
        ):
            result = dependency_updater._generate_requirements()
        assert isinstance(result, Path)


class TestDependencyUpdaterUpdateEntryPoint:
    def test_update_delegates_to_update_pyproject_toml(
        self, dependency_updater
    ):
        with patch.object(
            dependency_updater, "update_pyproject_toml"
        ) as mock_update_pyproject:
            dependency_updater.update()
        mock_update_pyproject.assert_called_once_with()


class TestUpdateTomlNoVersionSpecifier:
    def test_dependency_without_version_specifier_normalized_lowercase(
        self, dependency_updater, tmp_path
    ):
        dependency_updater.pyproject_path.write_text(
            "[project]\ndependencies = []\n", encoding="utf-8"
        )
        req_file = write_text_file(
            tmp_path / "requirements.txt", "SomePackage\n"
        )

        dependency_updater._update_toml(req_file)

        new_text = dependency_updater.pyproject_path.read_text(
            encoding="utf-8"
        )
        assert "somepackage" in new_text


class TestUpdatePyprojectToml:
    def test_no_requirements_path_skips_toml_update(self, dependency_updater):
        with (
            patch.object(
                dependency_updater, "_generate_requirements", return_value=None
            ),
            patch.object(
                dependency_updater, "_update_toml"
            ) as mock_update_toml,
        ):
            dependency_updater.update_pyproject_toml()
        mock_update_toml.assert_not_called()

    def test_requirements_path_triggers_toml_update(
        self, dependency_updater, tmp_path
    ):
        req_path = tmp_path / "req.txt"
        with (
            patch.object(
                dependency_updater,
                "_generate_requirements",
                return_value=req_path,
            ),
            patch.object(
                dependency_updater, "_update_toml"
            ) as mock_update_toml,
        ):
            dependency_updater.update_pyproject_toml()
        mock_update_toml.assert_called_once_with(req_path)


class TestUpdateVersionNumber:
    def test_missing_version_file_logs_error_but_continues(
        self, version_updater, caplog
    ):
        # version_file_path doesn't exist; pyproject/conf also don't
        # exist, so this should log errors/warnings but not raise.
        with caplog.at_level("ERROR"):
            version_updater.update_version_number("9.9.9")
        assert "Version file not found" in caplog.text

    def test_writes_version_file(self, version_updater):
        version_updater.version_file_path.write_text(
            "0.0.1\n", encoding="utf-8"
        )
        version_updater.update_version_number("1.2.3")
        assert (
            version_updater.version_file_path.read_text(encoding="utf-8")
            == "1.2.3\n"
        )

    def test_updates_pyproject_version_field(self, version_updater):
        version_updater.pyproject_path.write_text(
            '[project]\nname = "chemsmart"\nversion = "0.1.0"\n',
            encoding="utf-8",
        )
        version_updater.update_version_number("2.0.0")
        new_text = version_updater.pyproject_path.read_text(encoding="utf-8")
        assert 'version = "2.0.0"' in new_text

    def test_pyproject_without_version_field_warns(
        self, version_updater, caplog
    ):
        version_updater.pyproject_path.write_text(
            '[project]\nname = "chemsmart"\n', encoding="utf-8"
        )
        with caplog.at_level("WARNING"):
            version_updater.update_version_number("2.0.0")
        assert "not updated" in caplog.text

    def test_updates_docs_conf_release_field(self, version_updater):
        version_updater.docs_conf_file_path.write_text(
            'release = "0.1.0"\n', encoding="utf-8"
        )
        version_updater.update_version_number("2.0.0")
        new_text = version_updater.docs_conf_file_path.read_text(
            encoding="utf-8"
        )
        assert 'release = "2.0.0"' in new_text

    def test_missing_docs_conf_warns_but_continues(
        self, version_updater, caplog
    ):
        with caplog.at_level("WARNING"):
            version_updater.update_version_number("2.0.0")
        assert "skipping docs version update" in caplog.text

    def test_docs_conf_without_release_field_warns(
        self, version_updater, caplog
    ):
        version_updater.docs_conf_file_path.write_text(
            'project = "CHEMSMART"\n', encoding="utf-8"
        )
        with caplog.at_level("WARNING"):
            version_updater.update_version_number("2.0.0")
        assert "Sphinx version not updated" in caplog.text


class TestServerUpdaterCommentedKeys:
    """Keys missing from a section the user has are added as comments."""

    def _update(self, tmp_path, program_text, scheduler="SLURM", **kwargs):
        """Update a server file; return its report, path and new text."""
        yaml_file = write_server_yaml(
            tmp_path,
            "cluster.yaml",
            f"SERVER:\n    SCHEDULER: {scheduler}\n{program_text}",
        )
        (report,) = ServerUpdater(
            server_dir=yaml_file.parent, **kwargs
        ).update()
        return report, yaml_file, yaml_file.read_text(encoding="utf-8")

    def test_working_section_keeps_its_settings(self, tmp_path):
        """A Gaussian from a module gains no active command, and the
        comments name the user's own folder."""
        section = (
            "GAUSSIAN:\n    EXEFOLDER: /apps/g16\n"
            "    MODULES: |\n        module load gaussian/16\n"
        )
        report, yaml_file, text = self._update(tmp_path, section)

        assert read_yaml_file(yaml_file)["GAUSSIAN"] == {
            "EXEFOLDER": "/apps/g16",
            "MODULES": "module load gaussian/16\n",
        }
        assert dict(report.commented_keys)["GAUSSIAN"] == (
            "LOCAL_RUN",
            "SCRATCH",
            "CONDA_ENV",
            "SCRIPTS",
            "ENVARS",
        )
        assert report.added_keys == ()
        assert f"{section}    {COMMENTED_KEYS_NOTE}\n" in text
        assert "    #     export g16root=/apps/g16\n" in text
        assert "~/bin/g16" not in text

    @pytest.mark.parametrize("name", ("SERVER", "GAUSSIAN"))
    def test_uncommented_lines_give_the_template_values(self, tmp_path, name):
        _, _, text = self._update(
            tmp_path, "GAUSSIAN:\n    EXEFOLDER: ~/bin/g16\n"
        )
        uncommented = "".join(
            line.replace("    # ", "    ", 1) + "\n"
            for line in YAMLSection.find(text, name).lines
            if line.strip() != COMMENTED_KEYS_NOTE
        )

        data = ServerUpdater._yaml().load(uncommented)

        template = ServerUpdater()._load_server_template("SLURM")
        assert data[name] == template[name]

    def test_server_section_keeps_its_settings(self, tmp_path):
        """Commented EXTRA_COMMANDS name the running CHEMSMART, and are not
        taken for the block that the exports are written into."""
        exports = ('export PATH="/new/chemsmart/cli:$PATH"',)
        report, yaml_file, text = self._update(
            tmp_path, "    NUM_CORES: 8\n", extra_commands=exports
        )

        assert read_yaml_file(yaml_file)["SERVER"] == {
            "SCHEDULER": "SLURM",
            "NUM_CORES": 8,
        }
        keys = dict(report.commented_keys)["SERVER"]
        assert {"QUEUE_NAME", "NUM_HOURS", "EXTRA_COMMANDS"} <= set(keys)
        assert not {"SCHEDULER", "NUM_CORES"} & set(keys)
        assert (
            "    # EXTRA_COMMANDS: |\n"
            f"    #     {EXTRA_COMMANDS_MARKER}\n"
            f"    #     {exports[0]}\n"
        ) in text
        assert "~/bin/chemsmart" not in text

        (second,) = ServerUpdater(
            server_dir=yaml_file.parent, extra_commands=exports
        ).update()
        assert second.is_up_to_date
        assert yaml_file.read_text(encoding="utf-8") == text

    @pytest.mark.parametrize("server", ("", "SERVER:\n"))
    def test_file_without_server_settings_gains_none(self, tmp_path, server):
        yaml_file = write_text_file(
            tmp_path / "server" / "x.yaml",
            f"{server}GAUSSIAN:\n    EXEFOLDER: /g16\n",
        )
        (report,) = ServerUpdater(server_dir=yaml_file.parent).update()
        assert "SERVER" not in report.added_programs
        assert "SERVER" not in dict(report.commented_keys)

    @pytest.mark.parametrize("comment", ("    # ", "#    ", "    #"))
    def test_commented_out_keys_are_not_added_again(self, tmp_path, comment):
        section = (
            "NCIPLOT:\n    EXEFOLDER: /apps/nciplot\n    LOCAL_RUN: False\n"
            "    SCRATCH: True\n    CONDA_ENV: Null\n    MODULES: Null\n"
            f"{comment}ENVARS: |\n{comment}    export A=1\n"
        )
        report, _, text = self._update(tmp_path, section)
        assert "NCIPLOT" not in dict(report.commented_keys)
        assert f"{comment}ENVARS: |\n{comment}    export A=1\n" in text
        assert text.count("ENVARS: |\n" + comment) == 1

    def test_second_update_changes_nothing(self, tmp_path):
        _, yaml_file, text = self._update(
            tmp_path,
            "ORCA:\n    EXEFOLDER: /apps/orca\nXTB:\n    SCRATCH: 1\n",
        )
        (report,) = ServerUpdater(server_dir=yaml_file.parent).update()
        assert report.is_up_to_date
        assert yaml_file.read_text(encoding="utf-8") == text

    @pytest.mark.parametrize(
        "last_value",
        [
            "SCRATCH: False",
            "SCRATCH: False  # mine",
            "ENVARS: |\n        export A=1",
        ],
    )
    def test_keys_go_above_the_comment_of_the_next_section(
        self, tmp_path, last_value
    ):
        """A null EXEFOLDER ("use PATH") is safe, so it is added active."""
        report, yaml_file, text = self._update(
            tmp_path,
            f"XTB:\n    {last_value}\n\n# my CREST\nCREST:\n    SCRATCH: 1\n",
        )

        lines = text.splitlines()
        comment = lines.index("# my CREST")
        assert lines[comment - 1 : comment + 2] == ["", "# my CREST", "CREST:"]
        assert lines.index("    # LOCAL_RUN: true") < comment
        assert dict(report.added_keys)["XTB"] == ("EXEFOLDER",)
        data = read_yaml_file(yaml_file)
        assert data["XTB"]["EXEFOLDER"] is None
        assert "LOCAL_RUN" not in data["XTB"]
        if "ENVARS" in last_value:
            assert data["XTB"]["ENVARS"] == "export A=1\n"

    def test_section_in_braces_only_gains_comments(self, tmp_path):
        report, yaml_file, _ = self._update(
            tmp_path, "XTB: {SCRATCH: False}\n"
        )
        assert read_yaml_file(yaml_file)["XTB"] == {"SCRATCH": False}
        assert "EXEFOLDER" in dict(report.commented_keys)["XTB"]

    def test_file_lacking_only_keys_is_not_rewritten(self, tmp_path):
        """Lines outside the added ones stay exactly as written."""
        template = ServerUpdater._server_templates() / "SLURM.yaml"
        original = template.read_text(encoding="utf-8").replace(
            "    LOCAL_RUN: False  # local run False to use parallel_command\n",
            "",
            1,
        )
        yaml_file = tmp_path / "server" / "cluster.yaml"
        write_text_file(yaml_file, original)

        ServerUpdater(server_dir=yaml_file.parent).update()

        lines = yaml_file.read_text(encoding="utf-8").splitlines()
        added = [f"    {COMMENTED_KEYS_NOTE}"] + [
            "    # LOCAL_RUN: false  # local run False to use parallel_command"
        ]
        assert [line for line in lines if line not in added] == (
            original.splitlines()
        )


class TestServerUpdaterExtraCommandsMarker:
    """Older files have CHEMSMART exports without the marker comment."""

    EXPORTS = (
        'export PATH="/new:$PATH"',
        'export PATH="/new/chemsmart/cli:$PATH"',
        'export PATH="/new/chemsmart/scripts:$PATH"',
        'export PYTHONPATH="/new:$PYTHONPATH"',
    )

    def _update(self, yaml_file, **kwargs):
        kwargs.setdefault("extra_commands", self.EXPORTS)
        (report,) = ServerUpdater(
            server_dir=yaml_file.parent, **kwargs
        ).update()
        return report, read_yaml_file(yaml_file)["SERVER"]

    def test_old_exports_are_replaced_in_place(
        self, tmp_path, server_yaml_file
    ):
        original = Path(server_yaml_file).read_text(encoding="utf-8")
        original = original.replace(
            "    EXTRA_COMMANDS: |\n",
            "    EXTRA_COMMANDS: |\n        module load first\n",
        ).replace(
            "$HOME/bin/chemsmart:$PYTHONPATH\n",
            "$HOME/bin/chemsmart:$PYTHONPATH\n"
            "        export PATH=/my/tool:$PATH\n",
        )
        yaml_file = write_text_file(
            tmp_path / "server" / "server.yaml", original
        )
        before = read_yaml_file(yaml_file)["SERVER"]

        report, server = self._update(yaml_file)

        assert report.extra_commands_updated
        assert server.pop("EXTRA_COMMANDS").splitlines() == [
            "module load first",
            EXTRA_COMMANDS_MARKER,
            *self.EXPORTS,
            "export PATH=/my/tool:$PATH",
        ]
        before.pop("EXTRA_COMMANDS")
        assert server == before

        text = yaml_file.read_text(encoding="utf-8")
        second, _ = self._update(yaml_file)
        assert second.is_up_to_date
        assert yaml_file.read_text(encoding="utf-8") == text

    @pytest.mark.parametrize(
        "extra_commands",
        (
            "    EXTRA_COMMANDS: |\n        module load mine\n",
            "    EXTRA_COMMANDS: Null\n",
            "    EXTRA_COMMANDS: |\n        module load mine\n"
            "    NOTE: |\n        export PATH=/old/chemsmart/cli:$PATH\n",
            "",
        ),
    )
    def test_block_without_chemsmart_exports_is_left_alone(
        self, tmp_path, extra_commands
    ):
        yaml_file = write_text_file(
            tmp_path / "server" / "local.yaml",
            f"SERVER:\n    SCHEDULER: Null\n{extra_commands}",
        )
        before = read_yaml_file(yaml_file)["SERVER"]
        report, server = self._update(yaml_file)
        assert not report.extra_commands_updated
        assert server == before

    def test_exports_in_other_sections_are_kept(self, tmp_path):
        """Only ``SERVER.EXTRA_COMMANDS`` is CHEMSMART's to clean up."""
        old = 'export PATH="/old/chemsmart/cli:$PATH"'
        yaml_file = write_text_file(
            tmp_path / "local.yaml",
            f"SERVER:\n    EXTRA_COMMANDS: |\n        {old}\n"
            f"GAUSSIAN:\n    ENVARS: |\n        {old}\n",
        )

        report, server = self._update(yaml_file)

        assert report.extra_commands_updated
        assert "/old/" not in server["EXTRA_COMMANDS"]
        assert read_yaml_file(yaml_file)["GAUSSIAN"]["ENVARS"] == f"{old}\n"

    @pytest.mark.parametrize(
        ("text", "commands"),
        (
            ("GAUSSIAN:\n    EXEFOLDER: /g16\n", EXPORTS),
            (
                "SERVER:\n    EXTRA_COMMANDS: |\n"
                "        export PATH=/old/chemsmart/cli:$PATH\n",
                (),
            ),
        ),
    )
    def test_no_marker_without_a_server_section_or_commands(
        self, text, commands
    ):
        server_file = ServerFile(Path("A.yaml"), text, {}, "local", {})
        assert not server_file.update(extra_commands=commands).changed
        assert server_file.text == text


class TestTemplateUpdater:
    def test_copies_top_level_files_but_programs_only_folders(
        self, tmp_path, monkeypatch
    ):
        """TemplateUpdater copies every top-level entry but ``server``;
        ProgramUpdater only the program folders."""
        template_root = tmp_path / "templates" / ".chemsmart"
        write_text_file(template_root / "gaussian" / "a.yaml", "a\n")
        write_text_file(template_root / "usersettings.yaml", "u\n")
        write_text_file(template_root / "server" / "PBS.yaml", "s\n")
        monkeypatch.setattr(
            TemplateUpdater,
            "_template_config_dir",
            staticmethod(lambda: template_root),
        )

        programs_only = tmp_path / "programs"
        assert ProgramUpdater(programs_only).update() == ("gaussian",)
        assert not (programs_only / "usersettings.yaml").exists()

        everything = tmp_path / "all"
        assert TemplateUpdater(everything).update() == (
            "gaussian",
            "usersettings.yaml",
        )
        assert (everything / "usersettings.yaml").read_text() == "u\n"
        assert not (everything / "server").exists()

    def test_errors_are_template_update_errors(self, tmp_path):
        target = write_text_file(tmp_path / "file", "x\n")
        with pytest.raises(TemplateUpdateError, match="Expected a directory"):
            TemplateUpdater(target).update()
        with pytest.raises(ProgramUpdateError):
            ProgramUpdater(target).update()


class TestUserSettingsUpdater:
    TEMPLATE = Path(PACKAGED_CONFIG_DIR) / "usersettings.yaml"

    def _update(self, tmp_path, text):
        path = write_text_file(tmp_path / "usersettings.yaml", text)
        added = UserSettingsUpdater(tmp_path).update()
        return added, path.read_text(encoding="utf-8")

    def test_missing_settings_are_added_as_comments(self, tmp_path):
        original = (
            "# mine\nPROJECT: 42  # keep\n"
            "CCDC:\n    CSDHOME: /ccdc\n    GOLD_DIR: /gold\n"
            "#    CCDC_MOGUL_DATA: /mogul\nOTHER: 1\n"
        )
        added, text = self._update(tmp_path, original)

        assert added[:2] == ("SCRATCH", "EMAIL")
        assert not {"PROJECT", "CSDHOME", "GOLD_DIR", "CCDC_MOGUL_DATA"} & set(
            added
        )
        assert "CCDC_CROSSMINER_DATABASE" in added
        assert yaml.safe_load(text) == yaml.safe_load(original)
        lines = text.splitlines()
        assert lines[2].startswith("##SCRATCH: ")
        assert lines[3].startswith("##EMAIL: ")
        assert [
            line for line in lines if line in original.splitlines()
        ] == original.splitlines()
        # uncommenting, by removing the "#", gives valid settings
        uncommented = yaml.safe_load(text.replace("\n#  ", "\n  "))
        assert set(added[2:]) <= set(uncommented["CCDC"])

        assert self._update(tmp_path, text) == ((), text)

    @pytest.mark.parametrize("original", ("", "# note\n", "EMAIL: a@b.c"))
    def test_file_without_ccdc_gains_it_as_comments(self, tmp_path, original):
        added, text = self._update(tmp_path, original)

        assert added[-1] == "CCDC"
        assert yaml.safe_load(text) == yaml.safe_load(original)
        block = text[text.index("#CCDC:") :]
        uncommented = "".join(
            line[1:] for line in block.splitlines(keepends=True)
        )
        assert "CSDHOME" in yaml.safe_load(uncommented)["CCDC"]
        assert self._update(tmp_path, text) == ((), text)

    @pytest.mark.parametrize(
        "ccdc", ("CCDC: {CSDHOME: /ccdc}\n", "# CCDC:\n#   CSDHOME: /x\n")
    )
    def test_ccdc_in_braces_or_commented_out_is_left_alone(
        self, tmp_path, ccdc
    ):
        added, text = self._update(tmp_path, ccdc)
        assert added == ("PROJECT", "SCRATCH", "EMAIL")
        assert text.endswith(ccdc)

    def test_template_is_up_to_date_and_sets_nothing_personal(self, tmp_path):
        template = self.TEMPLATE.read_text(encoding="utf-8")
        assert self._update(tmp_path, template) == ((), template)
        assert list(yaml.safe_load(template)) == ["CCDC"]

    def test_missing_file_is_not_created(self, tmp_path):
        assert UserSettingsUpdater(tmp_path).update() == ()
        assert not list(tmp_path.iterdir())

    def test_command_updates_it_unless_files_are_selected(self, tmp_path):
        write_server_yaml(tmp_path, "A.yaml", "SERVER:\n    NUM_CORES: 1\n")
        settings = write_text_file(
            tmp_path / "usersettings.yaml", "EMAIL: a@b.c\n"
        )

        selected = invoke_update_server(tmp_path, ["-s", "A"])
        assert selected.exit_code == 0, selected.output
        assert settings.read_text(encoding="utf-8") == "EMAIL: a@b.c\n"

        result = invoke_update_server(tmp_path)
        assert result.exit_code == 0, result.output
        assert (
            "usersettings.yaml:\n  added as comments (uncomment and edit if "
            "needed): PROJECT, SCRATCH, CCDC\n"
        ) in result.output

    def test_command_warns_about_an_invalid_file(self, tmp_path, caplog):
        write_server_yaml(tmp_path, "A.yaml", "SERVER:\n    NUM_CORES: 1\n")
        settings = write_text_file(tmp_path / "usersettings.yaml", "- a\n")
        with caplog.at_level("WARNING"):
            result = invoke_update_server(tmp_path)
        assert result.exit_code == 0, result.output
        assert "Could not update usersettings.yaml" in caplog.text
        assert settings.read_text(encoding="utf-8") == "- a\n"


@pytest.mark.parametrize("name", ("PBS", "SLURM", "local", "small"))
def test_server_templates_set_no_project(name):
    """PROJECT is read from usersettings.yaml, not from a server file."""
    path = Path(PACKAGED_CONFIG_DIR) / "server" / f"{name}.yaml"
    assert "PROJECT" not in read_yaml_file(path)["SERVER"]


class TestServerUpdaterForThisMachine:
    def test_uses_detected_conda_and_chemsmart_exports(self, tmp_path):
        with (
            patch(
                "chemsmart.utils.environment.conda_folder",
                return_value="/opt/conda",
            ),
            patch(
                "chemsmart.utils.environment.chemsmart_export_lines",
                return_value=["export X=1"],
            ),
        ):
            updater = ServerUpdater.for_this_machine("PBS", tmp_path)

        assert updater.conda_folder == "/opt/conda"
        assert updater.extra_commands == ("export X=1",)
        assert updater.server_dir == tmp_path

    def test_conda_not_found_leaves_conda_paths_alone(self):
        with patch(
            "chemsmart.utils.environment.conda_folder",
            side_effect=FileNotFoundError(),
        ):
            assert ServerUpdater.for_this_machine().conda_folder is None


class TestServerUpdateReportSummary:
    def test_lists_every_change(self, tmp_path):
        report = ServerUpdateReport(
            path=tmp_path / "PBS.yaml",
            template="PBS",
            added_programs=("ORCA",),
            added_keys=(("XTB", ("EXEFOLDER",)),),
            commented_keys=(("XTB", ("LOCAL_RUN", "SCRATCH")),),
            extra_commands_updated=True,
            conda_updated=True,
            changed=True,
        )
        assert report.summary_lines("/opt/conda") == [
            "PBS.yaml (template PBS.yaml):",
            "  added program: ORCA",
            "  added to XTB: EXEFOLDER",
            "  added to XTB as comments (uncomment and edit if needed): "
            "LOCAL_RUN, SCRATCH",
            "  updated CHEMSMART exports in EXTRA_COMMANDS",
            "  updated conda paths to /opt/conda",
        ]

    def test_unchanged_file_is_up_to_date(self, tmp_path):
        report = ServerUpdateReport(path=tmp_path / "local.yaml")
        assert report.summary_lines() == [
            "local.yaml (template local.yaml):",
            "  already up to date",
        ]


class TestProgramUpdaterSymlinkAndTypeErrors:
    def test_ensure_directory_rejects_symlinked_config_dir(self, tmp_path):
        real_dir = tmp_path / "real"
        real_dir.mkdir()
        link = tmp_path / "link"
        link.symlink_to(real_dir, target_is_directory=True)

        with pytest.raises(ProgramUpdateError, match="Refusing to update"):
            ProgramUpdater()._ensure_directory(link)

    def test_copy_missing_rejects_symlinked_source(self, tmp_path):
        real_file = write_text_file(tmp_path / "real.yaml", "content\n")
        source_link = tmp_path / "source_link.yaml"
        source_link.symlink_to(real_file)
        destination = tmp_path / "dest" / "source_link.yaml"

        with pytest.raises(ProgramUpdateError, match="Refusing to update"):
            ProgramUpdater().copy_missing(source_link, destination)

    def test_copy_missing_rejects_symlinked_destination(self, tmp_path):
        source = write_text_file(tmp_path / "source.yaml", "content\n")
        real_dest_target = write_text_file(
            tmp_path / "elsewhere.yaml", "other\n"
        )
        destination = tmp_path / "dest_link.yaml"
        destination.symlink_to(real_dest_target)

        with pytest.raises(ProgramUpdateError, match="Refusing to update"):
            ProgramUpdater().copy_missing(source, destination)

    def test_copy_of_a_read_only_template_is_writable(self, tmp_path):
        """Otherwise `chemsmart config` could not configure the copies."""
        source = write_text_file(tmp_path / "source.yaml", "content\n")
        source.chmod(0o444)
        destination = tmp_path / "copy.yaml"
        assert ProgramUpdater().copy_missing(source, destination)
        assert os.access(destination, os.W_OK)

    def test_copy_missing_rejects_unsupported_source_entry(
        self, tmp_path, monkeypatch
    ):
        source = write_text_file(tmp_path / "fifo_like", "")
        destination = tmp_path / "dest" / "fifo_like"

        monkeypatch.setattr(Path, "is_dir", lambda self: False)
        monkeypatch.setattr(Path, "is_file", lambda self: False)

        with pytest.raises(
            ProgramUpdateError, match="Unsupported template entry"
        ):
            ProgramUpdater().copy_missing(source, destination)

    def test_copy_missing_rejects_destination_that_is_a_directory(
        self, tmp_path
    ):
        source = write_text_file(tmp_path / "source.yaml", "content\n")
        destination = tmp_path / "dest.yaml"
        destination.mkdir()

        with pytest.raises(ProgramUpdateError, match="Expected a file"):
            ProgramUpdater().copy_missing(source, destination)

    def test_copy_missing_cleans_up_partial_file_when_open_fails_early(
        self, tmp_path, monkeypatch
    ):
        """When destination.open('xb') itself fails (before any bytes are
        written), `created` is still False, so the except handler skips
        straight to re-raising without attempting an unlink."""
        source = write_text_file(tmp_path / "source.yaml", "content\n")
        destination = tmp_path / "dest.yaml"

        real_open = Path.open

        def failing_open(self, mode="r", *args, **kwargs):
            if "x" in mode:
                raise OSError("cannot create destination")
            return real_open(self, mode, *args, **kwargs)

        monkeypatch.setattr(Path, "open", failing_open)

        with pytest.raises(OSError, match="cannot create destination"):
            ProgramUpdater().copy_missing(source, destination)
        assert not destination.exists()

    def test_copy_missing_ignores_filenotfound_when_cleaning_up(
        self, tmp_path, monkeypatch
    ):
        """If the partially-written destination is already gone by the
        time the except handler tries to unlink it, that FileNotFoundError
        is swallowed and the original error still propagates."""
        source = write_text_file(tmp_path / "source.yaml", "content\n")
        destination = tmp_path / "dest.yaml"

        def failing_copystat(src, dst, *args, **kwargs):
            os.unlink(dst)
            raise OSError("copystat failed")

        monkeypatch.setattr(update_module.shutil, "copystat", failing_copystat)

        with pytest.raises(OSError, match="copystat failed"):
            ProgramUpdater().copy_missing(source, destination)
        assert not destination.exists()


class TestServerUpdaterInit:
    def test_none_server_gives_empty_tuple(self):
        assert ServerUpdater(server=None).servers == ()

    def test_string_server_becomes_single_element_tuple(self):
        assert ServerUpdater(server="A.yaml").servers == ("A.yaml",)

    def test_sequence_server_becomes_tuple(self):
        updater = ServerUpdater(server=["A.yaml", "B.yaml"])
        assert updater.servers == ("A.yaml", "B.yaml")


class TestSelectServerYamlFiles:
    def test_duplicate_server_names_are_deduplicated(self, tmp_path):
        server_dir = tmp_path / "server"
        server_dir.mkdir()
        (server_dir / "A.yaml").write_text("SERVER: {}\n", encoding="utf-8")

        updater = ServerUpdater(server=["A.yaml", "A.yaml", "A"])
        selected = updater._select_server_yaml_files(
            server_dir, updater.servers
        )
        assert selected == [server_dir / "A.yaml"]

    def test_missing_named_server_raises(self, tmp_path):
        server_dir = tmp_path / "server"
        server_dir.mkdir()

        updater = ServerUpdater(server="missing")
        with pytest.raises(ServerUpdateError, match="not found"):
            updater._select_server_yaml_files(server_dir, updater.servers)

    def test_missing_server_directory_raises(self, tmp_path):
        server_dir = tmp_path / "does_not_exist"
        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="not found"):
            updater._select_server_yaml_files(server_dir, ())

    def test_glob_oserror_wrapped_in_config_update_error(
        self, tmp_path, monkeypatch
    ):
        server_dir = tmp_path / "server"
        server_dir.mkdir()

        def failing_glob(self, pattern):
            raise OSError("glob failed")

        monkeypatch.setattr(Path, "glob", failing_glob)

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="Could not read"):
            updater._select_server_yaml_files(server_dir, ())


class TestNormalizeServerFilename:
    def test_empty_server_raises(self):
        with pytest.raises(ServerUpdateError, match="must not be empty"):
            ServerUpdater._normalize_server_filename("")

    def test_path_with_directory_component_raises(self):
        with pytest.raises(ServerUpdateError, match="not a path"):
            ServerUpdater._normalize_server_filename("sub/A.yaml")

    def test_wrong_suffix_raises(self):
        with pytest.raises(ServerUpdateError, match="must name a .yaml"):
            ServerUpdater._normalize_server_filename("A.txt")

    def test_appends_yaml_suffix_when_absent(self):
        assert ServerUpdater._normalize_server_filename("A") == ("A.yaml")

    def test_leaves_yaml_suffix_as_is(self):
        assert ServerUpdater._normalize_server_filename("A.yaml") == ("A.yaml")


class TestLoadServerTemplate:
    def test_loads_real_bundled_template_successfully(self):
        data = ServerUpdater()._load_server_template()
        assert isinstance(data, Mapping)
        assert len(data) > 0

    def test_yaml_error_wrapped_in_config_update_error(self, monkeypatch):
        from ruamel.yaml.error import YAMLError

        updater = ServerUpdater()
        monkeypatch.setattr(
            updater,
            "_yaml",
            lambda: FakeYamlParser(load_error=YAMLError("bad yaml")),
        )
        with pytest.raises(ServerUpdateError, match="not valid YAML"):
            updater._load_server_template()

    def test_read_text_oserror_wrapped_in_config_update_error(
        self, monkeypatch
    ):
        class _FakeTemplatePath:
            def __truediv__(self, other):
                return self

            def read_text(self, encoding="utf-8"):
                raise OSError("cannot read bundled template")

            @property
            def name(self):
                return "server.yaml"

        monkeypatch.setattr(
            ServerUpdater,
            "_server_templates",
            staticmethod(lambda: _FakeTemplatePath()),
        )

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="Could not read"):
            updater._load_server_template()

    def test_non_mapping_template_raises(self, monkeypatch):
        updater = ServerUpdater()
        monkeypatch.setattr(
            updater, "_yaml", lambda: FakeYamlParser(load_result=["a", "b"])
        )
        with pytest.raises(ServerUpdateError, match="must contain a mapping"):
            updater._load_server_template()


class TestLoadUserYaml:
    def test_malformed_yaml_wrapped_in_config_update_error(self, tmp_path):
        bad_yaml = write_text_file(tmp_path / "bad.yaml", "key: [unclosed\n")

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="not valid YAML"):
            updater._load_user_yaml(bad_yaml)

    def test_read_oserror_wrapped_in_config_update_error(
        self, monkeypatch, tmp_path
    ):
        yaml_file = write_text_file(tmp_path / "A.yaml", "SERVER: {}\n")

        def failing_read_text(self, encoding=None):
            raise OSError("cannot read")

        monkeypatch.setattr(Path, "read_text", failing_read_text)

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="Could not read"):
            updater._load_user_yaml(yaml_file)

    def test_non_mapping_yaml_raises(self, tmp_path):
        list_yaml = write_text_file(tmp_path / "list.yaml", "- a\n- b\n")

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="YAML mapping"):
            updater._load_user_yaml(list_yaml)


class TestIsInteractive:
    def test_returns_false_under_pytest(self):
        # stdin is never a real tty during a pytest run.
        assert ServerUpdater._is_interactive() is False

    def test_prompt_program_exefolders_returns_empty_when_not_interactive(
        self,
    ):
        updater = ServerUpdater()
        template_data = {"FAKE": {"EXEFOLDER": None}}
        server_file = ServerFile(
            path=Path("A.yaml"),
            text="SERVER: {}\n",
            data={},
            template="local",
            template_data=template_data,
        )
        assert updater._prompt_program_exefolders([server_file]) == {}


class TestServerFileExefolder:
    def test_missing_program_section_without_exefolder_key(self):
        template_data = {"FAKE": {"LOCAL_RUN": True}}
        server_file = ServerFile(
            path=Path("A.yaml"),
            text="SERVER: {}\n",
            data={},
            template="local",
            template_data=template_data,
        )
        report = server_file.update()
        assert server_file.data["FAKE"] == {"LOCAL_RUN": True}
        assert report.added_programs == ("FAKE",)

    def test_missing_program_section_with_non_none_exefolder_kept_as_is(
        self,
    ):
        template_data = {"FAKE": {"EXEFOLDER": "/opt/fake"}}
        server_file = ServerFile(
            path=Path("A.yaml"),
            text="SERVER: {}\n",
            data={},
            template="local",
            template_data=template_data,
        )
        server_file.update()
        assert server_file.data["FAKE"]["EXEFOLDER"] == "/opt/fake"


class TestServerFileWriting:
    def test_rejects_symlinked_server_yaml(self, tmp_path):
        """A linked file that was selected by name is an error."""
        real_file = write_text_file(tmp_path / "real.yaml", "SERVER: {}\n")
        link = tmp_path / "link.yaml"
        link.symlink_to(real_file)

        with pytest.raises(ServerUpdateError, match="symbolic link"):
            ServerUpdater("link", server_dir=tmp_path).update()
        assert real_file.read_text(encoding="utf-8") == "SERVER: {}\n"

    def test_symlinked_file_does_not_stop_the_others(self, tmp_path):
        text = "SERVER:\n    NUM_CORES: 1\n"
        real_file = write_text_file(tmp_path / "real.yaml", text)
        plain = write_text_file(tmp_path / "server" / "a.yaml", text)
        link = plain.with_name("b.yaml")
        link.symlink_to(real_file)

        updated, skipped = ServerUpdater(server_dir=plain.parent).update()

        assert updated.changed and plain.read_text(encoding="utf-8") != text
        assert skipped.skipped and not skipped.is_up_to_date
        assert "symbolic link" in "\n".join(skipped.summary_lines())
        assert link.is_symlink()
        assert real_file.read_text(encoding="utf-8") == text

    def test_read_only_file_is_left_alone(self, tmp_path):
        """Skipped with the other files updated, or refused by name."""
        text = "SERVER:\n    NUM_CORES: 1\n"
        locked = write_text_file(tmp_path / "a.yaml", text)
        plain = write_text_file(tmp_path / "b.yaml", text)
        locked.chmod(0o444)

        skipped, updated = ServerUpdater(server_dir=tmp_path).update()

        summary = "\n".join(skipped.summary_lines())
        assert "not updated: " in summary
        assert "The file is read-only" in summary
        assert updated.changed and plain.read_text(encoding="utf-8") != text
        with pytest.raises(ServerUpdateError, match="read-only"):
            ServerUpdater("a", server_dir=tmp_path).update()
        assert locked.read_text(encoding="utf-8") == text

        (report,) = ServerUpdater("a", tmp_path, with_read_only=True).update()
        assert report.changed and locked.read_text(encoding="utf-8") != text
        assert not os.access(locked, os.W_OK)

    def test_command_updates_read_only_files_on_request(self, tmp_path):
        """``usersettings.yaml`` included."""
        files = [
            write_text_file(tmp_path / "server" / "a.yaml", "SERVER: {}\n"),
            write_text_file(tmp_path / "usersettings.yaml", "PROJECT: 1\n"),
        ]
        before = [file.read_text() for file in files]
        for file in files:
            file.chmod(0o444)

        result = invoke_update_server(tmp_path)
        assert result.exit_code == 0, result.output
        assert [file.read_text() for file in files] == before

        result = invoke_update_server(tmp_path, ["--with-read-only"])
        assert result.exit_code == 0, result.output
        for file, old in zip(files, before):
            assert file.read_text() != old
            assert not os.access(file, os.W_OK)

    def test_dump_failure_wrapped_in_config_update_error(self):
        from ruamel.yaml.error import YAMLError

        server_file = ServerFile(
            path=Path("A.yaml"),
            text="SERVER: {}\n",
            data={"SERVER": {}},
            template="local",
            template_data={"FAKE": {"LOCAL_RUN": True}},
        )
        with (
            patch.object(ServerFile, "_dump_yaml", side_effect=YAMLError()),
            pytest.raises(ServerUpdateError, match="Could not update A.yaml"),
        ):
            server_file.update()

    def test_no_actual_text_change_is_up_to_date(self):
        """Additions whose dumped YAML equals the original text."""
        server_file = ServerFile(
            path=Path("A.yaml"),
            text="SERVER: {}\n",
            data={"SERVER": {}},
            template="local",
            template_data={"FAKE": {"LOCAL_RUN": True}},
        )
        with patch.object(
            ServerFile, "_dump_yaml", return_value="SERVER: {}\n"
        ):
            report = server_file.update()

        assert report.is_up_to_date
        assert server_file.text == server_file.original_text


class TestAtomicWrite:
    def test_atomic_write_text_rejects_symlink(self, tmp_path):
        real_file = write_text_file(tmp_path / "real.yaml", "content\n")
        link = tmp_path / "link.yaml"
        link.symlink_to(real_file)

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="symbolic link"):
            updater._atomic_write_text(link, "new content\n")

    def test_atomic_write_text_rejects_read_only_file(self, tmp_path):
        """Replacing it would succeed, as the folder is writable."""
        target = write_text_file(tmp_path / "A.yaml", "old content\n")
        target.chmod(0o444)
        with pytest.raises(ServerUpdateError, match="read-only"):
            ServerUpdater()._atomic_write_text(target, "new content\n")
        assert target.read_text(encoding="utf-8") == "old content\n"

    def test_failed_write_keeps_the_file_read_only(
        self, tmp_path, monkeypatch
    ):
        target = write_text_file(tmp_path / "A.yaml", "old content\n")
        target.chmod(0o444)
        monkeypatch.setattr(
            update_module.os, "replace", MagicMock(side_effect=OSError("no"))
        )
        with pytest.raises(ServerUpdateError, match="Could not update"):
            ServerUpdater(with_read_only=True)._atomic_write_text(
                target, "new\n"
            )
        assert list(tmp_path.iterdir()) == [target]
        assert target.read_text(encoding="utf-8") == "old content\n"
        assert not os.access(target, os.W_OK)

    def test_atomic_write_text_cleans_up_tmp_file_on_oserror(
        self, tmp_path, monkeypatch
    ):
        target = write_text_file(tmp_path / "A.yaml", "old content\n")

        def failing_replace(src, dst):
            raise OSError("replace failed")

        monkeypatch.setattr(update_module.os, "replace", failing_replace)

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="Could not update"):
            updater._atomic_write_text(target, "new content\n")

        # the temporary file created via tempfile.mkstemp must have been
        # cleaned up, leaving only the original target file behind.
        leftovers = [p for p in tmp_path.iterdir() if p.name != "A.yaml"]
        assert leftovers == []
        assert target.read_text(encoding="utf-8") == "old content\n"

    def test_atomic_write_text_failure_before_tmp_file_created(
        self, monkeypatch, tmp_path
    ):
        """When the failure happens before tempfile.mkstemp() runs (e.g.
        path.stat() itself fails), tmp_name is still None, so the cleanup
        branch is skipped entirely."""
        target = write_text_file(tmp_path / "A.yaml", "old content\n")

        real_stat = Path.stat

        def failing_stat(self, *args, **kwargs):
            # is_symlink() internally calls stat(follow_symlinks=False);
            # only fail the real "get file mode" call at line ~841.
            if kwargs.get("follow_symlinks", True) is False:
                return real_stat(self, *args, **kwargs)
            raise OSError("stat failed")

        monkeypatch.setattr(Path, "stat", failing_stat)

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="Could not update"):
            updater._atomic_write_text(target, "new content\n")

    def test_atomic_write_text_ignores_filenotfound_during_tmp_cleanup(
        self, tmp_path, monkeypatch
    ):
        """If the temp file created via mkstemp is already gone by the
        time the except handler tries to unlink it, that
        FileNotFoundError is swallowed and the original error still
        propagates."""
        target = write_text_file(tmp_path / "A.yaml", "old content\n")

        def failing_replace(src, dst):
            os.unlink(src)
            raise OSError("replace failed")

        monkeypatch.setattr(update_module.os, "replace", failing_replace)

        updater = ServerUpdater()
        with pytest.raises(ServerUpdateError, match="Could not update"):
            updater._atomic_write_text(target, "new content\n")

        leftovers = [p for p in tmp_path.iterdir() if p.name != "A.yaml"]
        assert leftovers == []
        assert target.read_text(encoding="utf-8") == "old content\n"


class TestFormatError:
    def test_oserror_with_strerror_returns_strerror(self):
        exc = OSError(2, "No such file or directory")
        assert ServerUpdater._format_error(exc) == "No such file or directory"

    def test_non_oserror_returns_str(self):
        exc = ValueError("something else")
        assert ServerUpdater._format_error(exc) == "something else"

    def test_oserror_without_strerror_returns_str(self):
        exc = OSError("plain message")
        exc.strerror = None
        assert ServerUpdater._format_error(exc) == str(exc)


class TestConfigsCliServerUpdateError:
    def test_config_update_error_becomes_click_exception(self, tmp_path):
        # No server yaml files exist at all under tmp_path, so
        # ServerUpdater.update() raises ServerUpdateError for the
        # missing server config directory, which the CLI must catch and
        # convert to a ClickException rather than letting it propagate
        # as a raw traceback.
        result = invoke_update_server(tmp_path)

        assert result.exit_code != 0
        assert "Traceback" not in result.output
        assert "not found" in result.output


class TestConfigsCliModuleNotFoundError:
    def test_unrelated_module_not_found_error_propagates(
        self, tmp_path, monkeypatch
    ):
        def raise_unrelated(self):
            raise ModuleNotFoundError(name="some_other_module")

        monkeypatch.setattr(
            update_module.ServerUpdater, "update", raise_unrelated
        )

        result = invoke_update_server(tmp_path)

        assert result.exit_code != 0
        assert isinstance(result.exception, ModuleNotFoundError)
        assert result.exception.name == "some_other_module"


class TestConfigsCliUpToDateReport:
    def test_already_up_to_date_server_prints_message(
        self,
        tmp_path,
        monkeypatch,
    ):
        template = {"FAKE_PROGRAM": {"LOCAL_RUN": True}}
        monkeypatch.setattr(
            ServerUpdater,
            "_load_server_template",
            lambda self, name="local": template,
        )
        write_server_yaml(
            tmp_path,
            "A.yaml",
            """
            SERVER:
                USER_VALUE: preserved
            FAKE_PROGRAM:
                LOCAL_RUN: true
            """,
        )

        result = invoke_update_server(tmp_path, ["-s", "A"])

        assert result.exit_code == 0, result.output
        assert "A.yaml (template local.yaml):" in result.output
        assert "already up to date" in result.output


class TestServerTemplateSync:
    """Server files follow their scheduler's bundled template."""

    @pytest.mark.parametrize(
        "scheduler, template",
        [
            ("PBS", "PBS"),
            ("slurm", "SLURM"),
            (None, "local"),
            ("LSF", "local"),
        ],
    )
    def test_template_name_follows_scheduler(self, scheduler, template):
        data = {"SERVER": {"SCHEDULER": scheduler}}
        assert ServerUpdater()._template_name(data) == template

    def test_template_name_without_server_section_is_local(self):
        assert ServerUpdater()._template_name({}) == "local"

    @pytest.mark.parametrize("name", ["PBS", "SLURM", "local"])
    def test_bundled_scheduler_templates_load(self, name):
        data = ServerUpdater()._load_server_template(name)
        assert data["SERVER"]
        assert "PYSCF" in data

    def test_update_merges_scheduler_template_and_conda(self, tmp_path):
        """A PBS file gains PBS.yaml's sections, and its keys as comments,
        keeps its own values, and all its conda paths point at the given
        conda."""
        yaml_file = write_server_yaml(
            tmp_path,
            "cluster.yaml",
            """
            SERVER:
                SCHEDULER: PBS
                MEM_GB: 400
                EXTRA_COMMANDS: |
                    #extra commands to activate chemsmart environment in submission script
                    export A=1
                    export A=1
            GAUSSIAN:
                EXEFOLDER: ~/programs/g16
                CONDA_ENV: |
                    source ~/anaconda3/etc/profile.d/conda.sh
                    conda activate chemsmart
            XTB:
                EXEFOLDER: Null  # use xtb from PATH
                CONDA_ENV: |
                    source ~/anaconda3/etc/profile.d/conda.sh
                    conda activate ~/anaconda3/envs/chemsmart
            PYSCF:
                EXEFOLDER: "/env/bin"
            """,
        )
        updater = ServerUpdater(
            server_dir=yaml_file.parent,
            conda_folder="/opt/conda",
            extra_commands=["export A=1"],
        )

        (report,) = updater.update()

        assert report.template == "PBS"
        assert set(report.added_programs) == {"ORCA", "CREST", "NCIPLOT"}
        assert ("PYSCF", ("LOCAL_RUN", "SCRATCH", "CONDA_ENV")) in (
            report.commented_keys
        )
        assert report.extra_commands_updated and report.conda_updated
        text = yaml_file.read_text(encoding="utf-8")
        data = read_yaml_file(yaml_file)
        template = ServerUpdater()._load_server_template("PBS")
        assert data["SERVER"]["MEM_GB"] == 400
        assert "EXTRA_SCHEDULER_DIRECTIVES" not in data["SERVER"]
        assert data["GAUSSIAN"]["EXEFOLDER"] == "~/programs/g16"
        assert "MODULES" not in data["GAUSSIAN"]
        assert data["ORCA"]["MODULES"] == template["ORCA"]["MODULES"]
        assert data["PYSCF"]["EXEFOLDER"] == "/env/bin"
        assert data["XTB"]["EXEFOLDER"] is None
        assert "EXEFOLDER: Null  # use xtb from PATH" in text
        assert text.count("export A=1") == 1
        assert "anaconda3" not in text and "~/miniconda3" not in text
        assert "source /opt/conda/etc/profile.d/conda.sh" in text
        assert "conda activate /opt/conda/envs/chemsmart" in text
        assert "conda activate chemsmart\n" in text

        (second,) = updater.update()
        assert second.is_up_to_date
        assert yaml_file.read_text(encoding="utf-8") == text

    def test_update_without_conda_keeps_conda_paths(self, tmp_path):
        yaml_file = write_server_yaml(
            tmp_path,
            "local.yaml",
            """
            GAUSSIAN:
                CONDA_ENV: |
                    source ~/anaconda3/etc/profile.d/conda.sh
            """,
        )

        (report,) = ServerUpdater(server_dir=yaml_file.parent).update()

        assert report.template == "local"
        assert not report.conda_updated
        assert "source ~/anaconda3/etc/profile.d/conda.sh" in (
            yaml_file.read_text(encoding="utf-8")
        )

    def test_empty_program_section_receives_template_section(self, tmp_path):
        yaml_file = write_server_yaml(
            tmp_path, "local.yaml", "SERVER:\n    SCHEDULER: null\nXTB:\n"
        )

        (report,) = ServerUpdater(server_dir=yaml_file.parent).update()

        assert "XTB" in report.added_programs
        assert read_yaml_file(yaml_file)["XTB"]["LOCAL_RUN"] is True

    @pytest.mark.parametrize("header", ("#PYSCF:", "## PYSCF:  # unused"))
    def test_commented_out_program_is_not_added(self, tmp_path, header):
        yaml_file = write_text_file(
            tmp_path / "local.yaml",
            "SERVER:\n    SCHEDULER: null\n"
            f"{header}\n#    EXEFOLDER: /env/bin\n# ORCA: see the wiki\n",
        )

        (report,) = ServerUpdater(server_dir=tmp_path).update()

        assert "PYSCF" not in report.added_programs
        assert "ORCA" in report.added_programs  # a note, not a section
        text = yaml_file.read_text(encoding="utf-8")
        assert f"{header}\n#    EXEFOLDER: /env/bin\n" in text
        assert "PYSCF" not in read_yaml_file(yaml_file)
        (second,) = ServerUpdater(server_dir=tmp_path).update()
        assert second.is_up_to_date

    def test_non_mapping_program_section_is_left_alone(self):
        """A program section that is a scalar (``GAUSSIAN: g16``) is the
        user's own value: it is neither replaced nor given template keys."""
        server_file = ServerFile(
            path=Path("local.yaml"),
            text="GAUSSIAN: g16\nXTB:\n    LOCAL_RUN: True\n",
            data={"GAUSSIAN": "g16", "XTB": {"LOCAL_RUN": True}},
            template="local",
            template_data={
                "GAUSSIAN": {"EXEFOLDER": None},
                "XTB": {"LOCAL_RUN": True, "EXEFOLDER": None},
            },
        )

        assert server_file.missing_programs == ()
        assert server_file.missing_keys == (("XTB", ("EXEFOLDER",)),)


class TestUpdateCLI:
    def test_deps_command_calls_update_pyproject_toml(self):
        runner = CliRunner()
        with patch(
            "chemsmart.cli.update.DependencyUpdater"
        ) as mock_updater_cls:
            mock_updater = MagicMock()
            mock_updater_cls.return_value = mock_updater
            result = runner.invoke(update, ["deps"], obj={})

        assert result.exit_code == 0, result.output
        mock_updater.update.assert_called_once()

    def test_version_command_requires_version_number(self):
        runner = CliRunner()
        result = runner.invoke(update, ["version"], obj={})
        assert result.exit_code != 0

    def test_version_command_calls_update_version_number(self):
        runner = CliRunner()
        with patch("chemsmart.cli.update.VersionUpdater") as mock_updater_cls:
            mock_updater = MagicMock()
            mock_updater_cls.return_value = mock_updater
            result = runner.invoke(update, ["version", "-v", "3.2.1"], obj={})

        assert result.exit_code == 0, result.output
        mock_updater_cls.assert_called_once_with("3.2.1")
        mock_updater.update.assert_called_once()
