import ast
import logging

import click

from chemsmart.cli.job import click_job_options
from chemsmart.cli.mol.mol import (
    click_population_exports,
    click_pymol_pml_options,
    click_pymol_visualization_options,
    mol,
)
from chemsmart.utils.cli import MyCommand

logger = logging.getLogger(__name__)


@mol.command("spin", cls=MyCommand)
@click_job_options
@click_pymol_visualization_options
@click_pymol_pml_options
@click_population_exports
@click.option(
    "-P",
    "--population",
    is_flag=True,
    help="Map atomic Mulliken spins. With --png, add atom IDs and a table.",
)
@click.option(
    "--isosurface", is_flag=True, help="Show spatial spin density (default)."
)
@click.option(
    "-L",
    "--labels",
    is_flag=True,
    help="Label heavy atoms with Mulliken spin populations.",
)
@click.pass_context
def spin(
    ctx,
    population,
    png,
    csv,
    isosurface,
    labels,
    file,
    style,
    trace,
    vdw,
    quiet,
    command_line_only,
    coordinates,
    isosurface_value,
    transparency_value,
    surface_quality,
    antialias_value,
    ray_trace_mode,
    skip_completed,
    **kwargs,
):
    """Show spin-density isosurfaces or atomic Mulliken spin populations.

    Only the isosurface mode requires a matching .chk or .fchk file.
    Example usage:
        chemsmart run --debug mol -f phenyldioxazolone.log spin
    This visualizes phenyldioxazolone.log file and saves as
    phenyldioxazolone_spin.pse.
    """

    # get molecule
    molecules = ctx.obj["molecules"]
    logger.info(f"Visualizing spin density of molecule(s): {molecules}.")

    # get label for the job
    label = ctx.obj["label"]
    if sum((population, isosurface, labels)) > 1:
        raise click.UsageError(
            "Choose only one of --isosurface, --labels and --population."
        )
    if population or labels:
        from chemsmart.cli.mol.charge import atomic_job

        if (
            any(
                x is not None
                for x in (
                    file,
                    style,
                    coordinates,
                    isosurface_value,
                    transparency_value,
                    surface_quality,
                    antialias_value,
                    ray_trace_mode,
                )
            )
            or vdw
        ):
            raise click.UsageError(
                "Remove style, coordinate and surface options for atomic spin maps."
            )
        return atomic_job(
            ctx,
            "mulliken-spin",
            "labels" if labels else "table",
            skip_completed,
            png,
            csv,
        )
    if png or csv:
        raise click.UsageError(
            "--png and --csv require --population or --labels for spin."
        )
    source_basename = ctx.obj["source_basename"]
    spin_basename = label if ctx.obj["label_provided"] else None
    if coordinates is not None:
        logger.debug(f"Coordinates for visualization: {coordinates}")
        try:
            coordinates = ast.literal_eval(coordinates)
        except (ValueError, SyntaxError) as e:
            logger.error(
                f"Invalid coordinates input: {coordinates}. Error: {e}"
            )
            raise ValueError(
                "Invalid coordinates input. Please provide a valid Python "
                "literal."
            )
    from chemsmart.jobs.mol.spin import PyMOLSpinJob

    return PyMOLSpinJob(
        molecule=molecules,
        label=label,
        source_basename=source_basename,
        spin_basename=spin_basename,
        pymol_script=file,
        style=style,
        trace=trace,
        vdw=vdw,
        quiet_mode=quiet,
        command_line_only=command_line_only,
        coordinates=coordinates,
        isosurface_value=isosurface_value,
        transparency_value=transparency_value,
        surface_quality=surface_quality,
        antialias_value=antialias_value,
        ray_trace_mode=ray_trace_mode,
        skip_completed=skip_completed,
        **kwargs,
    )
