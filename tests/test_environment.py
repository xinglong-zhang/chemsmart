"""Tests for chemsmart.utils.environment."""

import logging
import os
from unittest.mock import patch

from chemsmart.utils import environment


class TestCHEMSMARTPackagePath:
    def test_is_the_folder_holding_the_package(self):
        root = environment.chemsmart_package_path()
        assert os.path.isfile(os.path.join(root, "chemsmart", "__init__.py"))


class TestCHEMSMARTExportLines:
    def test_lines_for_a_given_install_folder(self):
        with patch("platform.system", return_value="Linux"):
            assert environment.chemsmart_export_lines("/pkg") == [
                'export PATH="/pkg:$PATH"',
                'export PATH="/pkg/chemsmart/cli:$PATH"',
                'export PATH="/pkg/chemsmart/scripts:$PATH"',
                'export PYTHONPATH="/pkg:$PYTHONPATH"',
            ]

    def test_defaults_to_the_running_installation(self):
        root = environment.chemsmart_package_path()
        with patch("platform.system", return_value="Darwin"):
            lines = environment.chemsmart_export_lines()
        assert lines[0] == f'export PATH="{root}:$PATH"'

    def test_none_on_native_windows(self, monkeypatch):
        monkeypatch.delenv("SHELL", raising=False)
        with patch("platform.system", return_value="Windows"):
            assert not environment.posix_shell_active()
            assert environment.chemsmart_export_lines("/pkg") == []

    def test_git_bash_on_windows_counts_as_posix(self, monkeypatch):
        monkeypatch.setenv("SHELL", "/usr/bin/bash")
        with patch("platform.system", return_value="Windows"):
            assert environment.posix_shell_active()
            assert len(environment.chemsmart_export_lines("/pkg")) == 4


class TestFindCondaFolder:
    def test_returns_the_detected_folder(self):
        with patch.object(
            environment, "conda_folder", return_value="/opt/conda"
        ):
            assert environment.find_conda_folder() == "/opt/conda"

    def test_none_with_a_message_when_conda_is_missing(self, caplog):
        with (
            patch.object(
                environment, "conda_folder", side_effect=FileNotFoundError()
            ),
            caplog.at_level(logging.INFO, logger=environment.__name__),
        ):
            assert environment.find_conda_folder() is None
        assert "left unchanged" in caplog.text
