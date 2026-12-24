import functools
import logging

import click

logger = logging.getLogger(__name__)

# Key in ``ctx.meta``, which Click shares between a group and its subcommands
VERBOSE_META_KEY = "chemsmart.verbose"


def stream_default():
    """
    Return the default of the ``--stream`` option of a subcommand.

    An explicit ``--stream`` or ``--no-stream`` overrides it, so this does
    not tell whether logging is on.

    Returns:
        bool: False if ``chemsmart --no-verbose`` was given, else True.
    """
    ctx = click.get_current_context(silent=True)
    return True if ctx is None else ctx.meta.get(VERBOSE_META_KEY, True)


def logger_options(f):
    """Logging configuration options."""

    @click.option(
        "--debug/--no-debug",
        default=False,
        help="Turn on debug logging.",
    )
    @click.option(
        "--stream/--no-stream",
        default=stream_default,
        help="Turn on logging to stdout. On by default, unless "
        "'chemsmart --no-verbose' is used.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options
