#!/usr/bin/env python
"""
Wiberg Bond Index (WBI) analysis script.

This script extracts and analyzes Wiberg Bond Indices from Gaussian
output files, providing bond order analysis and molecular bonding
characterization for chemical systems.
"""

import os

import click

from chemsmart.io.gaussian.output import Gaussian16WBIOutput
from chemsmart.utils.cli import echo_atomic_values, get_atomic_value
from chemsmart.utils.logger import create_logger

os.environ["OMP_NUM_THREADS"] = "1"


@click.command()
@click.option(
    "-f",
    "--filename",
    required=True,
    default=None,
    type=str,
    help="Gaussian output file for Wiberg Bond Index analysis.",
)
@click.option(
    "-n",
    "--numbers",
    default=None,
    type=int,
    multiple=True,
    help="Atom numbers from which to obtain data from Wiberg Bond Index "
    "output file. 1-indexed.",
)
def entry_point(filename, numbers):
    """
    Analyze Wiberg Bond Index and Natural Population data.
    """
    create_logger()
    outputfile = Gaussian16WBIOutput(filename=filename)

    natural_charges = outputfile.natural_charges
    # Look the atoms up first, so that a wrong number stops the script early
    selected_charges = [get_atomic_value(n, natural_charges) for n in numbers]

    echo_atomic_values("Natural Charges", natural_charges)
    for number, (_, charge) in zip(numbers, selected_charges):
        click.echo(f"Natural Charge at atom {number} is {charge:.3f}.")


if __name__ == "__main__":
    entry_point()
