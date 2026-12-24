"""Tests for chemsmart.utils.environment."""

import logging
import os
import site
import sys
import sysconfig
from pathlib import Path
from unittest.mock import MagicMock, patch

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


class TestIsSitePackagesPath:
    @pytest.mark.parametrize(
        "path",
        [
            "/home/user/miniconda3/envs/chemsmart/lib/python3.10/site-packages",
            "/usr/lib/python3/dist-packages",
            r"C:\Users\user\miniconda3\envs\chemsmart\Lib\site-packages",
            r"C:\Python311\Lib\Site-Packages",
            Path("/opt/conda/lib/python3.11/site-packages"),
            Path("/usr/local/lib/python3.10/dist-packages"),
            "/opt/conda/lib/python3.11/site-packages/",
            "/usr/lib/python3/dist-packages///",
            "C:\\Users\\user\\miniconda3\\Lib\\site-packages\\",
            "C:\\Users\\user\\miniconda3\\Lib\\site-packages\\\\",
        ],
    )
    def test_recognizes_site_and_dist_packages_paths(self, path):
        assert environment.is_site_packages_path(path) is True

    @pytest.mark.parametrize("scheme_key", ["purelib", "platlib"])
    def test_recognizes_running_python_sysconfig_paths(self, scheme_key):
        lib_path = sysconfig.get_path(scheme_key)
        assert lib_path
        assert environment.is_site_packages_path(lib_path) is True

    def test_recognizes_running_python_user_site_packages(self):
        user_site = site.getusersitepackages()
        assert user_site
        assert environment.is_site_packages_path(user_site) is True

    @pytest.mark.parametrize("target_kind", ["purelib", "platlib", "usersite"])
    def test_recognizes_custom_named_sysconfig_or_usersite_directory(
        self, tmp_path, monkeypatch, target_kind
    ):
        """Even when a distribution names its library folder something other
        than ``site-packages`` or ``dist-packages``, matching ``sysconfig``
        or ``site.getusersitepackages()`` identifies it."""
        custom_dir = tmp_path / f"custom_{target_kind}"
        custom_dir.mkdir()
        monkeypatch.setattr(
            sysconfig,
            "get_path",
            lambda key: str(custom_dir) if key == target_kind else None,
        )
        monkeypatch.setattr(site, "getsitepackages", lambda: [])
        monkeypatch.setattr(
            site,
            "getusersitepackages",
            lambda: str(custom_dir) if target_kind == "usersite" else "",
        )
        assert environment.is_site_packages_path(custom_dir) is True

    @pytest.mark.parametrize(
        "path",
        [
            "/home/user/Project/chemsmart",
            "/pkg",
            r"C:\Users\user\Project\chemsmart",
            r"relative\dir",
            r"relative\sub\chemsmart",
            Path("/home/user/chemsmart"),
            "/opt/conda/lib/python3.11/site-packages/chemsmart",
            "",
            "   ",
            "/",
            "\\",
        ],
    )
    def test_false_for_source_checkouts_and_non_site_paths(self, path):
        assert environment.is_site_packages_path(path) is False

    def test_posix_and_unc_paths_under_simulated_windows_os_name(
        self, monkeypatch
    ):
        """When ``os.name == 'nt'``, single-slash POSIX paths normalize via
        ``posixpath`` while ``//server/share`` paths take the default branch.
        """
        monkeypatch.setattr(environment.os, "name", "nt")
        monkeypatch.setattr(
            sysconfig,
            "get_path",
            lambda key: "/posix/custom_purelib" if key == "purelib" else None,
        )
        monkeypatch.setattr(site, "getsitepackages", lambda: [])
        monkeypatch.setattr(site, "getusersitepackages", lambda: "")

        assert environment.is_site_packages_path("/posix/checkout") is False
        assert (
            environment.is_site_packages_path("/posix/custom_purelib/") is True
        )
        assert (
            environment.is_site_packages_path("//server/share/checkout")
            is False
        )

    def test_falls_back_cleanly_when_site_helpers_are_unavailable(
        self, tmp_path, monkeypatch
    ):
        """Minimal or embedded Python builds lacking ``site.getsitepackages``
        or ``site.getusersitepackages`` still match ``sysconfig`` paths."""
        custom_purelib = tmp_path / "embedded_purelib"
        custom_purelib.mkdir()
        monkeypatch.setattr(
            sysconfig,
            "get_path",
            lambda key: str(custom_purelib) if key == "purelib" else None,
        )
        monkeypatch.delattr(site, "getsitepackages", raising=False)
        monkeypatch.delattr(site, "getusersitepackages", raising=False)

        assert environment.is_site_packages_path(custom_purelib) is True
        assert environment.is_site_packages_path(tmp_path / "repo") is False


class TestCHEMSMARTExportLines:
    def test_lines_for_a_given_install_folder(self):
        with patch("platform.system", return_value="Linux"):
            assert environment.chemsmart_export_lines("/pkg") == [
                'export PATH="/pkg:$PATH"',
                'export PATH="/pkg/chemsmart/cli:$PATH"',
                'export PATH="/pkg/chemsmart/scripts:$PATH"',
                'export PYTHONPATH="/pkg:$PYTHONPATH"',
            ]

    @pytest.mark.parametrize(
        "root",
        [
            "/home/user/miniconda3/envs/chemsmart/lib/python3.10/site-packages",
            "/usr/lib/python3/dist-packages",
        ],
    )
    def test_lines_for_site_packages_export_only_scripts_path(self, root):
        with patch("platform.system", return_value="Linux"):
            lines = environment.chemsmart_export_lines(root)
        assert lines == [f'export PATH="{root}/chemsmart/scripts:$PATH"']
        assert all("PYTHONPATH" not in line for line in lines)

    def test_defaults_to_the_running_installation(self):
        root = environment.chemsmart_package_path()
        with patch("platform.system", return_value="Darwin"):
            lines = environment.chemsmart_export_lines()
        if environment.is_site_packages_path(root):
            assert lines == [f'export PATH="{root}/chemsmart/scripts:$PATH"']
        else:
            assert lines == [
                f'export PATH="{root}:$PATH"',
                f'export PATH="{root}/chemsmart/cli:$PATH"',
                f'export PATH="{root}/chemsmart/scripts:$PATH"',
                f'export PYTHONPATH="{root}:$PYTHONPATH"',
            ]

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
            site_pkg = "/c/conda/envs/chemsmart/Lib/site-packages"
            assert environment.chemsmart_export_lines(site_pkg) == [
                f'export PATH="{site_pkg}/chemsmart/scripts:$PATH"'
            ]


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


class TestWindowsEnv:
    """``windows_registry`` holds the variables as ``{name: (value, type)}``."""

    def test_entries_skip_empty_parts_and_unset_variables(
        self, windows_registry
    ):
        windows_registry["PATH"] = (r"C:\a;; ;C:\b;", "REG_EXPAND_SZ")
        with environment.WindowsEnv.open() as env:
            assert env.entries("PATH") == [r"C:\a", r"C:\b"]
            assert env.entries("PYTHONPATH") == []

    def test_add_appends_only_new_folders(self, windows_registry):
        windows_registry["PATH"] = (r"%USERPROFILE%\bin", "REG_EXPAND_SZ")
        for _ in range(2):
            with environment.WindowsEnv.open() as env:
                env.add("PATH", [r"C:\new", r"%USERPROFILE%\bin"])
                env.add("PYTHONPATH", [r"C:\lib"])
        assert windows_registry == {
            "PATH": (r"%USERPROFILE%\bin;C:\new", "REG_EXPAND_SZ"),
            "PYTHONPATH": (r"C:\lib", "REG_SZ"),
        }

    def test_warn_if_present_ignores_case_and_slashes(
        self, windows_registry, caplog
    ):
        before = {"PYTHONPATH": (r"C:\mine;c:/Env/site-packages/", "REG_SZ")}
        windows_registry.update(before)
        with environment.WindowsEnv.open() as env:
            env.warn_if_present("PYTHONPATH", [r"C:\env\Site-Packages"])
        assert "c:/Env/site-packages/" in caplog.text
        assert r"C:\mine" not in caplog.text
        assert windows_registry == before


class TestUpdateWindowsEnvBranches:
    def test_missing_winreg_module_is_a_no_op(self):
        with pytest.MonkeyPatch.context() as mp:
            mp.setitem(sys.modules, "winreg", None)
            # Should not raise even though winreg import fails.
            environment.update_windows_env(["/some/path"], "/some/pypath")

    @pytest.mark.parametrize("pythonpath_entry", [None, ""])
    def test_none_or_empty_pythonpath_skips_registry_pythonpath(
        self, pythonpath_entry
    ):
        """When ``pythonpath_entry`` is ``None`` or empty, ``PYTHONPATH`` is
        neither queried nor written in the Windows registry."""
        mock_key = MagicMock()
        mock_key.__enter__.return_value = mock_key
        mock_key.__exit__.return_value = False

        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.REG_EXPAND_SZ = 2
        mock_winreg.REG_SZ = 1
        mock_winreg.OpenKey.return_value = mock_key
        mock_winreg.QueryValueEx.side_effect = FileNotFoundError
        mock_ctypes = MagicMock()

        scripts_dir = (
            r"C:\conda\envs\chemsmart\Lib\site-packages\chemsmart\scripts"
        )
        with pytest.MonkeyPatch.context() as mp:
            mp.setitem(sys.modules, "winreg", mock_winreg)
            mp.setitem(sys.modules, "ctypes", mock_ctypes)
            environment.update_windows_env([scripts_dir], pythonpath_entry)

        queried_names = [
            call.args[1] for call in mock_winreg.QueryValueEx.call_args_list
        ]
        written_names = [
            call.args[1] for call in mock_winreg.SetValueEx.call_args_list
        ]
        assert queried_names == ["PATH"]
        assert written_names == ["PATH"]
        mock_winreg.SetValueEx.assert_called_once_with(
            mock_key,
            "PATH",
            0,
            mock_winreg.REG_EXPAND_SZ,
            scripts_dir,
        )

    def test_warns_about_stale_windows_path_and_pythonpath_without_deleting(
        self, caplog
    ):
        """When stale ``site-packages`` entries remain in Windows user
        ``PATH`` or ``PYTHONPATH``, ``update_windows_env`` logs warnings
        naming them and leaves existing registry entries intact."""
        mock_key = MagicMock()
        mock_key.__enter__.return_value = mock_key
        mock_key.__exit__.return_value = False

        site_pkg = r"C:\conda\envs\chemsmart\Lib\site-packages"
        cli_dir = r"C:\conda\envs\chemsmart\Lib\site-packages\chemsmart\cli"
        scripts_dir = (
            r"C:\conda\envs\chemsmart\Lib\site-packages\chemsmart\scripts"
        )
        stale_root_in_reg = "c:/conda/envs/chemsmart/lib/site-packages/"
        stale_cli_in_reg = (
            r"c:\conda\envs\chemsmart\lib\site-packages\chemsmart\cli"
        )
        existing_path = f"C:\\Tools;{stale_root_in_reg};{stale_cli_in_reg};"
        existing_pypath = f"C:\\OtherLib;{stale_root_in_reg};"

        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.REG_EXPAND_SZ = 2
        mock_winreg.REG_SZ = 1
        mock_winreg.OpenKey.return_value = mock_key
        mock_winreg.QueryValueEx.side_effect = lambda _k, name: (
            (existing_path, 2) if name == "PATH" else (existing_pypath, 1)
        )
        mock_ctypes = MagicMock()

        with (
            pytest.MonkeyPatch.context() as mp,
            caplog.at_level("WARNING", logger="chemsmart.utils.environment"),
        ):
            mp.setitem(sys.modules, "winreg", mock_winreg)
            mp.setitem(sys.modules, "ctypes", mock_ctypes)
            environment.update_windows_env(
                [scripts_dir],
                None,
                stale_path_entries=("", site_pkg, cli_dir),
                stale_pythonpath_entries=(site_pkg,),
            )

        assert stale_root_in_reg in caplog.text
        assert stale_cli_in_reg in caplog.text
        assert "Windows user PATH" in caplog.text
        assert "Windows user PYTHONPATH" in caplog.text
        mock_winreg.DeleteValue.assert_not_called()
        written_calls = mock_winreg.SetValueEx.call_args_list
        assert len(written_calls) == 1
        assert written_calls[0].args[1] == "PATH"
        assert written_calls[0].args[4] == (
            f"C:\\Tools;{stale_root_in_reg};{stale_cli_in_reg};{scripts_dir}"
        )

    @pytest.mark.parametrize("registry_missing", [True, False])
    def test_stale_check_emits_no_warning_when_registry_clean_or_absent(
        self, caplog, registry_missing
    ):
        """Read-only stale checks emit no warning when registry keys are
        absent or contain only unrelated user paths."""
        mock_key = MagicMock()
        mock_key.__enter__.return_value = mock_key
        mock_key.__exit__.return_value = False

        site_pkg = r"C:\conda\envs\chemsmart\Lib\site-packages"
        cli_dir = r"C:\conda\envs\chemsmart\Lib\site-packages\chemsmart\cli"
        scripts_dir = (
            r"C:\conda\envs\chemsmart\Lib\site-packages\chemsmart\scripts"
        )

        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.REG_EXPAND_SZ = 2
        mock_winreg.REG_SZ = 1
        mock_winreg.OpenKey.return_value = mock_key
        if registry_missing:
            mock_winreg.QueryValueEx.side_effect = FileNotFoundError
        else:
            mock_winreg.QueryValueEx.side_effect = lambda _k, name: (
                (f"C:\\Tools;{scripts_dir}", 2)
                if name == "PATH"
                else ("C:\\OtherLib;", 1)
            )
        mock_ctypes = MagicMock()

        with (
            pytest.MonkeyPatch.context() as mp,
            caplog.at_level("WARNING", logger="chemsmart.utils.environment"),
        ):
            mp.setitem(sys.modules, "winreg", mock_winreg)
            mp.setitem(sys.modules, "ctypes", mock_ctypes)
            environment.update_windows_env(
                [scripts_dir],
                None,
                stale_path_entries=(site_pkg, cli_dir),
                stale_pythonpath_entries=(site_pkg,),
            )

        assert caplog.text == ""
        mock_winreg.DeleteValue.assert_not_called()

    def test_paths_already_present_logs_no_change(self, mocker):
        mock_key = MagicMock()
        mock_key.__enter__ = MagicMock(return_value=mock_key)
        mock_key.__exit__ = MagicMock(return_value=False)

        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.REG_EXPAND_SZ = 2
        mock_winreg.REG_SZ = 1
        mock_winreg.OpenKey.return_value = mock_key

        def fake_query_value_ex(key, name):
            if name == "PATH":
                return "/already/here", 2
            if name == "PYTHONPATH":
                return "/already/here/py", 1
            raise FileNotFoundError

        mock_winreg.QueryValueEx.side_effect = fake_query_value_ex

        mock_ctypes = MagicMock()

        with pytest.MonkeyPatch.context() as mp:
            mp.setitem(sys.modules, "winreg", mock_winreg)
            mp.setitem(sys.modules, "ctypes", mock_ctypes)
            environment.update_windows_env(
                ["/already/here"], "/already/here/py"
            )

        # Nothing new to add, so SetValueEx should not have been called.
        mock_winreg.SetValueEx.assert_not_called()

    def test_permission_error_is_caught_and_warned(self, mocker):
        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.OpenKey.side_effect = PermissionError("denied")

        with pytest.MonkeyPatch.context() as mp:
            mp.setitem(sys.modules, "winreg", mock_winreg)
            # Should not raise; permission error is caught and logged.
            environment.update_windows_env(["/some/path"], "/some/pypath")

    def test_generic_exception_is_caught_and_warned(self, mocker):
        mock_winreg = MagicMock()
        mock_winreg.HKEY_CURRENT_USER = 0x80000001
        mock_winreg.KEY_READ = 0x20019
        mock_winreg.KEY_WRITE = 0x20006
        mock_winreg.OpenKey.side_effect = RuntimeError("unexpected")

        with pytest.MonkeyPatch.context() as mp:
            mp.setitem(sys.modules, "winreg", mock_winreg)
            environment.update_windows_env(["/some/path"], "/some/pypath")
