"""
Direct unit tests for the ``chemsmart.cli.main`` entry point group,
beyond the ``--version`` flag already covered in ``test_version.py``.

Focuses on the ``verbose``/banner-printing branches, which are
otherwise unexercised since every other test invokes CLI groups
directly (``gaussian``, ``orca``, ...) rather than through
``entry_point``.
"""

import importlib

import click
import pytest
from click.testing import CliRunner

from chemsmart.cli.main import entry_point
from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from tests.helpers import modules_loaded_by_cli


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

    @pytest.mark.parametrize(
        "group, name",
        [
            pytest.param(group, name, id=f"{group.name}-{name}")
            for group in (entry_point, run, sub)
            for name in group.lazy_subcommands
        ],
    )
    def test_listed_help_is_the_commands_own(self, group, name):
        """``lazy_help`` repeats each command's description; keep them equal."""
        module_name, attr = group.lazy_subcommands[name].split(":")
        command = getattr(importlib.import_module(module_name), attr)
        assert group.lazy_help[name] == command.get_short_help_str(limit=1000)

    def test_gaussian_call_skips_other_programs_and_heavy_imports(
        self, local_server_config_dir
    ):
        """``run``'s callback creates a job runner before the subcommand's
        ``--help`` is handled, so this also covers starting a job."""
        loaded = modules_loaded_by_cli(
            ["run", "gaussian", "--help"],
            {
                "pandas",
                "ase.io",
                "scipy.cluster",
                "pymol",
                "chemsmart.cli.orca",
                "chemsmart.cli.config",
                "chemsmart.jobs.grouper",
            },
            local_server_config_dir,
        )
        assert loaded == []

    @pytest.mark.parametrize("command", ["run", "sub"])
    def test_listing_programs_imports_none_of_them(
        self, command, local_server_config_dir
    ):
        programs = {
            target.split(":")[0] for target in run.lazy_subcommands.values()
        }
        loaded = modules_loaded_by_cli(
            [command, "--help"],
            programs
            | {"rdkit", "networkx", "chemsmart.io.molecules.structure"},
            local_server_config_dir,
        )
        assert loaded == []
