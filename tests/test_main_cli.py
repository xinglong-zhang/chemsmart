"""
Direct unit tests for the ``chemsmart.cli.main`` entry point group,
beyond the ``--version`` flag already covered in ``test_version.py``.

Focuses on the ``verbose``/banner-printing branches, which are
otherwise unexercised since every other test invokes CLI groups
directly (``gaussian``, ``orca``, ...) rather than through
``entry_point``.
"""

import importlib
import os
import subprocess
import sys

import click
import pytest
from click.testing import CliRunner

from chemsmart.cli.main import entry_point
from chemsmart.cli.run import run
from chemsmart.cli.sub import sub


class TestMainEntryPoint:
    def test_group_callback_runs_and_prints_banner(self):
        # ``--help`` alone short-circuits before the group callback runs,
        # so invoke a real subcommand (itself also just showing --help)
        # to actually execute entry_point()'s body, including the
        # ASCII banner logging.
        runner = CliRunner()
        result = runner.invoke(entry_point, ["update", "--help"])
        assert result.exit_code == 0
        # ASCII-art banner lines (no literal "CHEMSMART" text appears).
        assert "____ _   _ _____ __  __ ____" in result.output

    def test_registers_expected_subcommands(self):
        runner = CliRunner()
        result = runner.invoke(entry_point, ["--help"])
        assert result.exit_code == 0
        for subcommand in ["run", "sub", "config", "update"]:
            assert subcommand in result.output

    def test_verbose_false_branch_via_direct_callback_invocation(self):
        """Documents BUGS_FOUND.md #51: --verbose is a plain is_flag
        option (not --verbose/--no-verbose), so there is no real CLI
        invocation that produces verbose=False. The else branch is
        reached here only by calling the callback directly."""
        ctx = click.Context(entry_point)
        ctx.ensure_object(dict)
        with ctx:
            entry_point.callback(verbose=False)  # should not raise


class TestLazyCommandLoading:
    """The CLI imports only the subcommand chain that a call dispatches."""

    @pytest.mark.parametrize(
        "name, target",
        [
            pytest.param(name, target, id=f"{group.name}-{name}")
            for group in (entry_point, run, sub)
            for name, target in sorted(group.lazy_subcommands.items())
        ],
    )
    def test_registered_target_is_the_named_command(self, name, target):
        module_name, attr = target.split(":")
        command = getattr(importlib.import_module(module_name), attr)
        assert isinstance(command, click.Command)
        assert command.name == name

    def test_gaussian_call_skips_other_programs_and_heavy_imports(
        self, local_server_config_dir
    ):
        """Start a fresh interpreter so nothing is already imported.

        ``run``'s callback creates a job runner before the subcommand's
        ``--help`` is handled, and that reads the current server, so the
        subprocess needs a config directory with ``local.yaml``.
        """
        script = (
            "import sys\n"
            "from chemsmart.cli.main import main\n"
            "sys.argv = ['chemsmart', 'run', 'gaussian', '--help']\n"
            "try:\n"
            "    main()\n"
            "except SystemExit:\n"
            "    pass\n"
            "print(sorted(set(sys.modules) & {\n"
            "    'pandas', 'ase.io', 'scipy.cluster', 'pymol',\n"
            "    'chemsmart.cli.orca', 'chemsmart.cli.config',\n"
            "    'chemsmart.jobs.grouper',\n"
            "}), file=sys.stderr)\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", script],
            capture_output=True,
            text=True,
            env={
                **os.environ,
                "CHEMSMART_CONFIG_DIR": local_server_config_dir,
            },
        )
        assert result.returncode == 0, result.stderr
        assert result.stderr.strip().splitlines()[-1] == "[]"
