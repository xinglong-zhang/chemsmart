#!/usr/bin/env python
"""
Mulliken population analysis script.

This script extracts and analyzes Mulliken atomic charges and populations
from Gaussian and ORCA output files, providing atomic charge distributions
and electron population analysis for molecular systems.
"""

import os

import click

from chemsmart.io.gaussian.output import Gaussian16Output
from chemsmart.io.orca.output import ORCAOutput
from chemsmart.utils.cli import echo_atomic_values, get_atomic_value
from chemsmart.utils.io import get_program_type_from_file
from chemsmart.utils.logger import create_logger

os.environ["OMP_NUM_THREADS"] = "1"


@click.command()
@click.option(
    "-f",
    "--filename",
    required=True,
    default=None,
    type=str,
    help="Gaussian or ORCA output file.",
)
@click.option(
    "-n",
    "--numbers",
    default=None,
    type=int,
    multiple=True,
    help="Atom numbers from which to obtain Mulliken Charges and Spins. "
    "1-indexed.",
)
def entry_point(filename, numbers):
    """
    Extract and display Mulliken charges and spin densities.
    """
    create_logger()

    # Parse output file based on extension
    program = get_program_type_from_file(filename)
    if program == "gaussian":
        outputfile = Gaussian16Output(filename=filename)
    elif program == "orca":
        outputfile = ORCAOutput(filename=filename)
    else:
        raise TypeError(f"File {filename} is of unknown filetype.")

    spin = outputfile.spin
    if spin is None:
        raise ValueError("No spin information found in output file.")

    charges = outputfile.mulliken_atomic_charges
    spins = (
        outputfile.mulliken_spin_densities if spin == "unrestricted" else None
    )
    # Look the atoms up first, so that a wrong number stops the script early
    selected_charges = [get_atomic_value(n, charges) for n in numbers]
    selected_spins = (
        [get_atomic_value(n, spins) for n in numbers] if spins else []
    )

    echo_atomic_values("Mulliken Charges", charges)
    if spins:
        echo_atomic_values("Mulliken Spin densities", spins)
    else:
        click.echo("No Mulliken Spin Densities Found.")
    for atom, charge in selected_charges:
        click.echo(f"Mulliken Charge at {atom} is {charge:.3f}.")
    for atom, spin_density in selected_spins:
        click.echo(f"Mulliken Spin density at {atom} is {spin_density:.3f}.")


if __name__ == "__main__":
    entry_point()
