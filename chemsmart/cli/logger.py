import functools
import logging

import click

logger = logging.getLogger(__name__)

# Key in ``ctx.meta``, which Click shares between a group and its subcommands
VERBOSE_META_KEY = "chemsmart.verbose"


def stream_default():
    """
    Return the default of the ``--stream`` option of a subcommand.

    It follows the nearest parent command with a ``--stream`` option, such
    as ``run`` for ``run convert``, or else ``chemsmart --no-verbose``. An
    explicit ``--stream`` or ``--no-stream`` overrides it, so this does not
    tell whether logging is on.

    Returns:
        bool: The parent's ``--stream`` value if it has one; otherwise
            False if ``chemsmart --no-verbose`` was given, else True.
    """
    ctx = click.get_current_context(silent=True)
    if ctx is None:
        return True
    parent = ctx.parent
    while parent is not None:
        if "stream" in parent.params:
            return parent.params["stream"]
        parent = parent.parent
    return ctx.meta.get(VERBOSE_META_KEY, True)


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
        help="Turn on logging to stdout. On by default, unless turned off "
        "earlier in the command, e.g. by 'chemsmart --no-verbose'.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options
