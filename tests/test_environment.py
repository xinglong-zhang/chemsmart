"""Tests for chemsmart.utils.environment."""

import logging
import os
from pathlib import Path
from unittest.mock import patch

import pytest

from chemsmart.utils import environment
from tests.helpers import (
    conda_sources,
    make_conda_installation,
    write_text_file,
)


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


class TestCondaFolder:
    def test_conda_executable_returns_which_result_when_found(self):
        with (
            patch(
                "chemsmart.utils.environment.shutil.which",
                return_value="/opt/conda/bin/conda",
            ),
            patch(
                "chemsmart.utils.environment.os.path.exists", return_value=True
            ),
        ):
            assert environment.conda_executable() == "/opt/conda/bin/conda"

    def test_conda_executable_raises_when_not_on_path(self):
        with patch(
            "chemsmart.utils.environment.shutil.which", return_value=None
        ):
            with pytest.raises(FileNotFoundError, match="Conda not found"):
                environment.conda_executable()

    def test_conda_executable_raises_when_which_result_does_not_exist(self):
        """shutil.which can return a stale path (e.g. deleted shim)."""
        with (
            patch(
                "chemsmart.utils.environment.shutil.which",
                return_value="/no/such/conda",
            ),
            patch(
                "chemsmart.utils.environment.os.path.exists",
                return_value=False,
            ),
        ):
            with pytest.raises(FileNotFoundError, match="Conda not found"):
                environment.conda_executable()

    @pytest.mark.parametrize(
        "prefix_parts", [("mine",), ("mine", "envs", "chemsmart")]
    )
    def test_conda_folder_is_that_of_the_running_environment(
        self, tmp_path, prefix_parts
    ):
        """Another conda in the shell does not own the environment that
        jobs activate."""
        make_conda_installation(tmp_path / "mine")
        other = make_conda_installation(tmp_path / "other")
        prefix = tmp_path.joinpath(*prefix_parts)
        (prefix / "conda-meta").mkdir(parents=True)
        with conda_sources(prefix, other, str(other)):
            assert environment.conda_folder() == str(tmp_path / "mine")

    @pytest.mark.parametrize(
        "prefix_parts",
        [(".conda", "envs", "chemsmart"), ("scratch", "chemsmart")],
    )
    def test_conda_folder_of_an_environment_kept_outside_conda(
        self, tmp_path, prefix_parts
    ):
        """``~/.conda/envs`` and ``conda create -p`` environments are not
        inside the installation, so ``$CONDA_EXE`` gives it."""
        shared = make_conda_installation(tmp_path / "shared")
        prefix = tmp_path.joinpath(*prefix_parts)
        (prefix / "conda-meta").mkdir(parents=True)
        with conda_sources(prefix, shared, "/other/bin/conda"):
            assert environment.conda_folder() == str(tmp_path / "shared")

    @pytest.mark.parametrize("source", ("conda_exe", "on_path"))
    def test_conda_folder_from_an_executable(self, tmp_path, source):
        conda = make_conda_installation(tmp_path / "miniconda3")
        with conda_sources(tmp_path, **{source: str(conda)}):
            assert environment.conda_folder() == str(tmp_path / "miniconda3")

    @pytest.mark.parametrize("source", ("conda_exe", "on_path"))
    def test_conda_folder_follows_a_linked_executable(self, tmp_path, source):
        """``~/bin/conda`` linking to conda does not make ``~`` its root."""
        conda = make_conda_installation(tmp_path / "miniconda3")
        link = tmp_path / "home" / "bin" / "conda"
        link.parent.mkdir(parents=True)
        link.symlink_to(conda)
        with conda_sources(tmp_path, **{source: str(link)}):
            root = Path(environment.conda_folder())
        assert root == (tmp_path / "miniconda3").resolve()

    def test_conda_folder_keeps_the_name_of_a_linked_installation(
        self, tmp_path
    ):
        make_conda_installation(tmp_path / "disk2" / "conda")
        link = tmp_path / "miniconda3"
        link.symlink_to(tmp_path / "disk2" / "conda")
        on_path = str(link / "bin" / "conda")
        with conda_sources(tmp_path, on_path=on_path):
            assert environment.conda_folder() == str(link)

    def test_conda_folder_skips_an_executable_outside_conda(self, tmp_path):
        """A wrapper script in ``$CONDA_EXE`` gives way to ``PATH``."""
        wrapper = write_text_file(tmp_path / "tools" / "bin" / "conda", "")
        conda = make_conda_installation(tmp_path / "miniconda3")
        with conda_sources(tmp_path, wrapper, str(conda)):
            assert environment.conda_folder() == str(tmp_path / "miniconda3")

    @pytest.mark.parametrize("with_wrapper", (False, True))
    def test_conda_folder_raises_without_any_conda(
        self, tmp_path, with_wrapper
    ):
        wrapper = str(write_text_file(tmp_path / "bin" / "conda", ""))
        sources = (wrapper, wrapper) if with_wrapper else ()
        with (
            conda_sources(tmp_path, *sources),
            pytest.raises(FileNotFoundError, match="No conda installation"),
        ):
            environment.conda_folder()
