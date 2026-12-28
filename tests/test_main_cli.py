"""
Direct unit tests for the ``chemsmart.cli.main`` entry point group,
beyond the ``--version`` flag already covered in ``test_version.py``.

Focuses on the ``verbose``/banner-printing branches, which are
otherwise unexercised since every other test invokes CLI groups
directly (``gaussian``, ``orca``, ...) rather than through
``entry_point``.
"""

from unittest.mock import MagicMock

import click
import pytest
from click.testing import CliRunner

from chemsmart.cli.logger import VERBOSE_META_KEY, stream_default
from chemsmart.cli.main import entry_point
from chemsmart.settings.server import Server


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

    def test_no_verbose_keeps_banner_without_log_prefix(self):
        result = CliRunner().invoke(
            entry_point, ["--no-verbose", "update", "--help"]
        )
        assert result.exit_code == 0, result.output
        assert "____ _   _ _____ __  __ ____" in result.output
        assert "INFO" not in result.output
        assert "Usage:" in result.output

    @pytest.mark.parametrize(
        ("main_options", "run_options", "expected"),
        (
            ([], [], True),
            (["--verbose"], [], True),
            (["--no-verbose"], [], False),
            (["--no-verbose"], ["--stream"], True),
            ([], ["--no-stream"], False),
        ),
    )
    def test_run_follows_main_verbose_option(
        self, monkeypatch, main_options, run_options, expected
    ):
        """``run`` sets up logging again, so it must not undo
        ``chemsmart --no-verbose``."""
        logger_kwargs = {}
        monkeypatch.setattr(
            "chemsmart.cli.run.create_logger",
            lambda **kwargs: logger_kwargs.update(kwargs),
        )
        monkeypatch.setattr("chemsmart.cli.run.JobRunner", MagicMock())

        result = CliRunner().invoke(
            entry_point,
            [*main_options, "run", *run_options, "gaussian", "--help"],
        )

        assert result.exit_code == 0, result.output
        assert logger_kwargs["stream"] is expected

    @pytest.mark.parametrize(
        ("sub_options", "expected"),
        (([], "--stream"), (["--no-stream"], "--no-stream")),
    )
    def test_no_verbose_sub_keeps_the_log_of_the_job(
        self,
        monkeypatch,
        single_molecule_xyz_file,
        gaussian_yaml_settings_gas_solv_project_name,
        sub_options,
        expected,
    ):
        """Only the submission is quiet; the job script still logs unless
        ``--no-stream`` is given."""
        submitted = {}
        server = Server(name="dummy")
        server.submit = lambda job, cli_args=None, **kwargs: submitted.update(
            cli_args=cli_args
        )
        monkeypatch.setattr(
            "chemsmart.settings.server.Server.from_servername",
            lambda name: server,
        )

        result = CliRunner().invoke(
            entry_point,
            ["--no-verbose", "sub", "--test", "-s", "dummy", *sub_options]
            + ["gaussian", "-p", gaussian_yaml_settings_gas_solv_project_name]
            + ["-f", single_molecule_xyz_file, "-c", "0", "-m", "1", "opt"],
        )

        assert result.exit_code == 0, result.output
        assert expected in submitted["cli_args"]


class TestStreamDefault:
    def test_true_without_a_context_or_setting(self):
        assert stream_default() is True
        with click.Context(click.Command("run")):
            assert stream_default() is True

    @pytest.mark.parametrize("verbose", (True, False))
    def test_subcommand_follows_the_main_command(self, verbose):
        parent = click.Context(click.Group("chemsmart"))
        parent.meta[VERBOSE_META_KEY] = verbose
        with click.Context(click.Command("run"), parent=parent):
            assert stream_default() is verbose

    @pytest.mark.parametrize(
        ("options", "expected"),
        (
            (["--no-verbose", "run", "--stream"], True),
            (["run", "--no-stream"], False),
            (["--no-verbose", "run"], False),
            (["run"], True),
        ),
    )
    def test_nested_command_keeps_the_stream_setting_of_run(
        self, mocker, tmp_path, single_molecule_xyz_file, options, expected
    ):
        """``convert`` sets up logging again after ``run``."""
        create_logger = mocker.patch("chemsmart.cli.convert.create_logger")
        output = str(tmp_path / "molecule.pdb")
        result = CliRunner().invoke(
            entry_point,
            [*options, "convert", "-i", single_molecule_xyz_file]
            + ["-o", output],
        )
        assert result.exit_code == 0, result.output
        assert create_logger.call_args.kwargs["stream"] is expected
