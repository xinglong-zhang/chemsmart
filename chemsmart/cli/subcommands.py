"""
Program subcommands shared by ``chemsmart run`` and ``chemsmart sub``.

Each entry maps a command name to ``"module:attr"`` and is imported
only when that command is invoked (see `chemsmart.utils.cli.LazyGroup`),
so starting the CLI does not load every program's job modules and
their dependencies.
"""

_PROGRAMS = (
    "convert",
    "crest",
    "database",
    "gaussian",
    "grouper",
    "iterate",
    "mol",
    "nciplot",
    "orca",
    "pka",
    "pyscf",
    "sterimol",
    "thermochemistry",
    "xtb",
)

subcommands = {name: f"chemsmart.cli.{name}:{name}" for name in _PROGRAMS}
