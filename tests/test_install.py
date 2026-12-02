"""Generic plugin bootstrapping and installer discovery."""

import subprocess
import sys
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

import click
import pytest
from click.testing import CliRunner

from chemsmart.cli.install import PluginInstallGroup, install


def test_local_source_upgrade(tmp_path):
    with (
        patch("chemsmart.cli.install.entry_points", return_value=[]),
        patch("chemsmart.cli.install.subprocess.run") as run,
    ):
        result = CliRunner().invoke(
            install, ["ml", "--source", str(tmp_path), "--upgrade"]
        )
    assert result.exit_code == 0, result.output
    run.assert_called_once_with(
        [
            sys.executable,
            "-m",
            "pip",
            "install",
            "--upgrade",
            str(tmp_path.resolve()),
        ],
        check=True,
    )


@pytest.mark.parametrize(
    "error",
    [
        OSError("pip unavailable"),
        subprocess.CalledProcessError(1, "pip"),
    ],
    ids=["pip-unavailable", "pip-exited-unsuccessfully"],
)
def test_bootstrap_pip_failure(error):
    with (
        patch("chemsmart.cli.install.entry_points", return_value=[]),
        patch(
            "chemsmart.cli.install.subprocess.run", side_effect=error
        ) as run,
    ):
        result = CliRunner().invoke(install, ["ml"])
    assert result.exit_code == 1
    assert "Plugin installation failed" in result.output
    assert "Installed." not in result.output
    run.assert_called_once()


def test_duplicate_installers_are_rejected():
    entries = [
        SimpleNamespace(name="example"),
        SimpleNamespace(name="example"),
    ]
    with (
        patch("chemsmart.cli.install.entry_points", return_value=entries),
        patch("chemsmart.cli.install.subprocess.run") as run,
    ):
        result = CliRunner().invoke(install, ["example"])
    assert result.exit_code == 1
    assert "Multiple install commands" in result.output
    run.assert_not_called()


def test_broken_installer_is_reported():
    entry = SimpleNamespace(
        name="example", load=Mock(side_effect=ImportError("missing backend"))
    )
    with (
        patch("chemsmart.cli.install.entry_points", return_value=[entry]),
        patch("chemsmart.cli.install.subprocess.run") as run,
    ):
        result = CliRunner().invoke(install, ["example"])
    assert result.exit_code == 1
    assert "Cannot load example installer: missing backend" in result.output
    run.assert_not_called()


@pytest.mark.parametrize("invalid", [None, object(), "not-a-command"])
def test_invalid_installer_is_reported_without_falling_back_to_pip(invalid):
    entry = SimpleNamespace(name="ml", load=Mock(return_value=invalid))
    with (
        patch("chemsmart.cli.install.entry_points", return_value=[entry]),
        patch("chemsmart.cli.install.subprocess.run") as run,
    ):
        result = CliRunner().invoke(install, ["ml"])
    assert result.exit_code == 1
    assert "Cannot load ml installer" in result.output
    assert "Click Command" in result.output
    entry.load.assert_called_once_with()
    run.assert_not_called()


def test_builtin_installer_has_precedence():
    command = click.Command("example", callback=lambda: click.echo("builtin"))
    group = PluginInstallGroup(commands={"example": command})
    with patch("chemsmart.cli.install.entry_points") as entries:
        result = CliRunner().invoke(group, ["example"])
    assert result.exit_code == 0
    assert result.output == "builtin\n"
    entries.assert_not_called()


class TestInstall(unittest.TestCase):
    @patch("chemsmart.cli.install.entry_points", return_value=[])
    def test_bootstrap(self, entries):
        with patch("chemsmart.cli.install.subprocess.run") as run:
            result = CliRunner().invoke(install, ["ml"])
        self.assertEqual(result.exit_code, 0, result.output)
        run.assert_called_once_with(
            [
                sys.executable,
                "-m",
                "pip",
                "install",
                "git+https://github.com/TIntt0/chemsmart-ml.git",
            ],
            check=True,
        )

    def test_plugin_command(self):
        @click.command()
        def custom():
            click.echo("plugin-owned help and behavior")

        entry = SimpleNamespace(name="example", load=lambda: custom)
        with patch("chemsmart.cli.install.entry_points", return_value=[entry]):
            result = CliRunner().invoke(install, ["example"])
            help_result = CliRunner().invoke(install, ["--help"])
        self.assertEqual(result.exit_code, 0, result.output)
        self.assertIn("plugin-owned", result.output)
        self.assertIn("example", help_result.output)

    @patch("chemsmart.cli.install.entry_points", return_value=[])
    def test_uninstalled_plugin_is_listed_without_installing(self, entries):
        with patch("chemsmart.cli.install.subprocess.run") as run:
            result = CliRunner().invoke(install, ["--help"])
        self.assertEqual(result.exit_code, 0, result.output)
        self.assertIn("ml", result.output)
        self.assertIn("Molecular energy", result.output)
        run.assert_not_called()

    @patch("chemsmart.cli.install.entry_points", return_value=[])
    def test_unknown_plugin_is_rejected(self, entries):
        with patch("chemsmart.cli.install.subprocess.run") as run:
            result = CliRunner().invoke(install, ["unknown"])
        self.assertNotEqual(result.exit_code, 0)
        run.assert_not_called()
