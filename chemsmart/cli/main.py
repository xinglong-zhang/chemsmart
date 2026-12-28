"""
CLI interface for chemsmart project.

This module provides the main entry point for the chemsmart command-line
interface, organizing various subcommands and providing the ASCII art
banner display.
"""

import click

from chemsmart import __version__
from chemsmart.cli.logger import VERBOSE_META_KEY
from chemsmart.utils.cli import LazyMyGroup

# Descriptions shown by ``chemsmart --help``; see
# ``chemsmart.cli.subcommands.subcommand_help``.
_COMMAND_HELP = {
    "config": "Set up configuration files and environment variables.",
    "run": "Main command for running chemsmart jobs.",
    "sub": "Main command for submitting chemsmart jobs to queuing systems.",
    "update": "Manage updates in the chemsmart package.",
}
_COMMANDS = {name: f"chemsmart.cli.{name}:{name}" for name in _COMMAND_HELP}

# ASCII art for CHEMSMART
BANNER_LINES = (
    "\n",
    " " * 28 + r"  ____ _   _ _____ __  __ ____  __  __    _    ____ _____ ",
    " " * 28 + r" / ___| | | | ____|  \/  / ___||  \/  |  / \  |  _ \_   _|",
    " " * 28 + r"| |   | |_| |  _| | |\/| \___ \| |\/| | / _ \ | |_) || |  ",
    " " * 28 + r"| |___|  _  | |___| |  | |___) | |  | |/ ___ \|  _ < | |  ",
    " " * 28
    + r" \____|_| |_|_____|_|  |_|____/|_|  |_/_/   \_\_| \_\|_|  "
    + "\n",
)


@click.group(
    cls=LazyMyGroup, lazy_subcommands=_COMMANDS, lazy_help=_COMMAND_HELP
)
@click.pass_context
@click.version_option(version=__version__, prog_name="CHEMSMART")
@click.option(
    "--verbose/--no-verbose",
    default=True,
    help="Show log messages. --no-verbose hides them; the banner, results, "
    "warnings and errors are still shown.",
    show_default=True,
)
def entry_point(ctx, verbose):
    """
    Main entry point for the chemsmart CLI.
    """
    ctx.meta[VERBOSE_META_KEY] = verbose
    # Set up logging
    from chemsmart.utils.logger import create_logger

    logger = create_logger(debug=verbose, stream=verbose)

    # The banner is always shown, as plain text when log messages are hidden
    show = logger.info if verbose else click.echo
    for line in BANNER_LINES:
        show(line)


def main():  # pragma: no cover
    """
    The main function executes on commands:
    ``python -m chemsmart`` and ``$ chemsmart``.

    This is your program's entry point.

    You can change this function to do whatever you want.
    Examples:
        * Run a test suite
        * Run a server
        * Do some other stuff
        * Run a command line application (Click, Typer, ArgParse)
        * List all available tasks
        * Run an application (Flask, FastAPI, Django, etc.)
    """
    obj = {}
    entry_point(obj=obj)


if __name__ == "__main__":
    main()
