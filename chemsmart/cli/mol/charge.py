"""Atomic Mulliken visualizations for the mol command."""

import click

from chemsmart.cli.job import click_job_options
from chemsmart.cli.mol.mol import click_population_exports, mol
from chemsmart.utils.cli import MyCommand


def atomic_job(ctx, mode, display, skip_completed, png, csv):
    from chemsmart.jobs.mol.visualize import PyMOLPopulationVisualizationJob

    try:
        return PyMOLPopulationVisualizationJob(
            molecule=ctx.obj["molecules"],
            label=ctx.obj["label"],
            population=mode,
            display=display,
            png=png,
            csv=csv,
            skip_completed=skip_completed,
        )
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc


@mol.command("charge", cls=MyCommand)
@click_job_options
@click_population_exports
@click.option(
    "-L",
    "--labels",
    is_flag=True,
    help="Label heavy atoms with Mulliken charges.",
)
@click.option(
    "-P",
    "--population",
    is_flag=True,
    help="Show signed spheres. With --png, add atom IDs and a table.",
)
@click.pass_context
def charge(ctx, labels, population, skip_completed, png, csv):
    """Show Mulliken charges as colored spheres without labels by default."""
    if labels and population:
        raise click.UsageError("Choose either --labels or --population.")
    display = "labels" if labels else "table" if population else "spheres"
    return atomic_job(
        ctx, "mulliken-charge", display, skip_completed, png, csv
    )
