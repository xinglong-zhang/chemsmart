"""
Program subcommands shared by ``chemsmart run`` and ``chemsmart sub``.

Each entry maps a command name to ``"module:attr"`` and is imported
only when that command is invoked (see `chemsmart.utils.cli.LazyGroup`),
so starting the CLI does not load every program's job modules and
their dependencies.
"""

# One-line descriptions shown by ``chemsmart run --help``, which match the
# first sentence of each command's docstring, so that listing the commands
# does not import them.
subcommand_help = {
    "convert": "Convert molecular structure files between formats.",
    "crest": "CLI subcommand for CREST conformational search jobs.",
    "database": "CLI for chemsmart database operations.",
    "gaussian": (
        "CLI subcommand for running Gaussian jobs using the "
        "chemsmart framework."
    ),
    "grouper": (
        "Group/cluster molecular structures based on various "
        "similarity metrics."
    ),
    "iterate": (
        "CLI subcommand for running iterate jobs using the "
        "chemsmart framework."
    ),
    "mol": (
        "CLI subcommand for running PyMOL visualization jobs using "
        "the chemsmart framework."
    ),
    "nciplot": (
        "CLI subcommand for running NCIPLOT jobs using the "
        "chemsmart framework."
    ),
    "orca": (
        "Main CLI command group for running ORCA jobs using the "
        "chemsmart framework."
    ),
    "pka": "Backend-independent pKa output analysis.",
    "pyscf": (
        "CLI subcommand for running PySCF jobs using the chemsmart "
        "framework."
    ),
    "sterimol": "Calculate Sterimol parameters L, B1 and B5 of a substituent.",
    "thermochemistry": (
        "CLI subcommand for running thermochemistry jobs using the "
        "chemsmart framework."
    ),
    "xtb": "CLI subcommand for xTB semiempirical quantum chemistry jobs.",
}

subcommands = {
    name: f"chemsmart.cli.{name}:{name}" for name in subcommand_help
}
