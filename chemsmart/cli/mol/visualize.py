import ast
import logging

import click

from chemsmart.cli.job import click_job_options
from chemsmart.cli.mol.mol import (
    click_population_exports,
    click_pymol_hybrid_visualization_options,
    click_pymol_visualization_options,
    mol,
)
from chemsmart.jobs.mol.runner import (
    PyMOLVisualizationJobRunner,
    is_pymol_derived_style,
    normalize_pymol_style,
)
from chemsmart.utils.cli import MyCommand
from chemsmart.utils.utils import get_list_from_string_range

logger = logging.getLogger(__name__)


@mol.command(
    "visualize",
    cls=MyCommand,
    context_settings=dict(allow_extra_args=True),
)
@click_job_options
@click_pymol_visualization_options(include_visualize_styles=True)
@click_pymol_hybrid_visualization_options
@click_population_exports
@click.option(
    "--population",
    type=click.Choice(["mulliken-charge", "mulliken-spin"]),
    help="Save an atomic population PSE. Add --png or --csv for exports.",
)
@click.option(
    "--hide-hydrogens",
    is_flag=True,
    default=False,
    help="Hide all PyMOL representations of hydrogen atoms. "
    "Defaults to False.",
)
@click.pass_context
def visualize(
    ctx,
    file,
    style,
    trace,
    vdw,
    quiet,
    command_line_only,
    coordinates,
    skip_completed,
    hybrid,
    hide_hydrogens,
    population,
    png,
    csv,
    **kwargs,
):
    """CLI subcommand for running automatic
    PyMOL visualization and save as PSE file.
    Example usage:
        chemsmart run --debug mol -f phenyldioxazolone.com visualize -v
    This visualizes phenyldioxazolone.com file and saves as
    phenyldioxazolone_visualize.pse with added van der Waal's surface (-v)
    automatically.
        chemsmart run --debug mol -f vhr_ox_modred_ts10.log visualize -c
        [[1,2],[3,4,5],[1,3,4,5],[4,5],[4,6,9]]
    This visualizes vhr_ox_modred_ts10.log file and saves as
    vhr_ox_modred_ts10_visualize.pse and add in additional coordinates
    (bonds, angles and dihedrals) for labelling.

    Use -H surface or -H transparent for hybrid visualization,
    which allows the user to draw different groups in different styles.
    A bare -H selects surface. Example usage:
    chemsmart run mol -f 'structure_file' visualize
    -H transparent -G '233,468-512' -G '308,397-414,416-423'

    Derived styles from zhang_group_scientific_styles.py are selected with -s. Examples:
        chemsmart run mol -f complex.xyz visualize -s glossy
        chemsmart run mol -f complex.xyz visualize -s comic
        chemsmart run mol -f complex.xyz visualize -s editorial-minimal
    """

    molecules = ctx.obj["molecules"]
    logger.info(f"Visualizing molecule(s): {molecules}.")

    label = ctx.obj["label"]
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

    normalized_style = None
    if style is not None:
        normalized_style = normalize_pymol_style(style)

    is_derived_style = is_pymol_derived_style(normalized_style)

    if hybrid and is_derived_style:
        raise click.UsageError(
            "Hybrid visualization (-H/--hybrid) cannot be combined with "
            f"-s {style}."
        )

    from chemsmart.jobs.mol.visualize import (
        PyMOLHybridVisualizationJob,
        PyMOLPopulationVisualizationJob,
        PyMOLScientificStyleVisualizationJob,
        PyMOLVisualizationJob,
    )

    if (png or csv) and not population:
        raise click.UsageError("--png and --csv require --population.")
    if population:
        if any((hybrid, style, file, vdw, coordinates, hide_hydrogens)):
            raise click.UsageError(
                "--population requires all atoms and its own style. Remove "
                "--hybrid, --style, --file (style script), --vdw, "
                "--coordinates and --hide-hydrogens."
            )
        visualization_job = PyMOLPopulationVisualizationJob
        kwargs.update(population=population, png=png, csv=csv)
    elif hybrid:
        visualization_job = PyMOLHybridVisualizationJob
    elif is_derived_style:
        visualization_job = PyMOLScientificStyleVisualizationJob
    else:
        visualization_job = PyMOLVisualizationJob

    mode_options = {
        "surface": {
            "surface_color": "-SC/--surface-color",
            "surface_transparency": "-ST/--surface-transparency",
            "surface_atoms": "-SA/--surface-atoms",
        },
        "transparent": {
            "atom_transparency": "-AT/--atom-transparency",
            "bond_transparency": "-BT/--bond-transparency",
        },
    }
    for mode, options in mode_options.items():
        for name, option in options.items():
            if kwargs[name] in (None, ()):
                del kwargs[name]
            elif hybrid != mode:
                raise click.UsageError(
                    f"{option} requires -H/--hybrid {mode}."
                )

    new_color_options = {
        "new_color_carbon": "-NC/--new-color-carbon",
        "new_color_nitrogen": "-NN/--new-color-nitrogen",
        "new_color_oxygen": "-NO/--new-color-oxygen",
        "new_color_phosphorus": "-NP/--new-color-phosphorus",
        "new_color_sulfur": "-NS/--new-color-sulfur",
    }
    for name, option in new_color_options.items():
        if kwargs[name] is None:
            del kwargs[name]
        elif not hybrid:
            raise click.UsageError(f"{option} requires -H/--hybrid.")

    colors = kwargs.pop("colors")
    palettes = kwargs.pop("palette")
    palette_file = kwargs.pop("palette_file")
    stick_radius = kwargs.pop("stick_radius")
    sphere_scale = kwargs.pop("sphere_scale")

    if colors:
        if not hybrid:
            raise click.UsageError("-C/--colors requires -H/--hybrid.")
        kwargs["colors"] = colors
    if (palettes or palette_file) and colors:
        raise click.UsageError(
            "-C/--colors and -P/--palette cannot be used together."
        )
    if (palettes or palette_file) and not hybrid:
        raise click.UsageError(
            "-P/--palette and --palette-file require -H/--hybrid."
        )
    if stick_radius is not None:
        if not hybrid:
            raise click.UsageError("--stick-radius requires -H/--hybrid.")
        if (
            stick_radius
            <= PyMOLVisualizationJobRunner.HYBRID_BACKGROUND_SIZE_OFFSET
        ):
            raise click.UsageError(
                "--stick-radius must be greater than "
                f"{PyMOLVisualizationJobRunner.HYBRID_BACKGROUND_SIZE_OFFSET}."
            )
        kwargs["stick_radius"] = stick_radius
    if sphere_scale is not None:
        if not hybrid:
            raise click.UsageError("--sphere-scale requires -H/--hybrid.")
        if (
            sphere_scale
            <= PyMOLVisualizationJobRunner.HYBRID_BACKGROUND_SIZE_OFFSET
        ):
            raise click.UsageError(
                "--sphere-scale must be greater than "
                f"{PyMOLVisualizationJobRunner.HYBRID_BACKGROUND_SIZE_OFFSET}."
            )
        kwargs["sphere_scale"] = sphere_scale

    if not hybrid and kwargs["groups"]:
        raise click.UsageError("Groups require -H/--hybrid.")
    if hybrid == "transparent":
        if not kwargs["groups"]:
            raise click.UsageError("-H transparent requires -G/--groups.")
        if vdw:
            raise click.UsageError("-H transparent cannot use -v/--vdw.")
    if palettes or palette_file:
        try:
            schemes = PyMOLHybridVisualizationJob.load_hybrid_palette_schemes(
                palette_file
            )
            if palettes:
                palette_names = palettes
                allow_extra = False
            else:
                palette_names = list(
                    PyMOLHybridVisualizationJob.load_palette_schemes(
                        palette_file
                    )
                )
                allow_extra = True
            kwargs["group_palettes"] = (
                PyMOLHybridVisualizationJob.resolve_group_palettes(
                    palette_names,
                    schemes,
                    len(kwargs["groups"]),
                    allow_extra=allow_extra,
                )
            )
        except ValueError as exc:
            raise click.UsageError(str(exc)) from exc
    molecules_to_check = (
        molecules if isinstance(molecules, list) else [molecules]
    )
    try:
        for group in kwargs["groups"]:
            for molecule in molecules_to_check:
                max_index = (
                    molecule.num_atoms if molecule is not None else None
                )
                get_list_from_string_range(group, max_index=max_index)
    except (TypeError, ValueError) as exc:
        raise click.UsageError(
            f"Invalid -G/--groups selection: {exc}"
        ) from exc
    surface_atoms = kwargs.get("surface_atoms")
    if surface_atoms is not None:
        try:
            for molecule in molecules_to_check:
                get_list_from_string_range(
                    surface_atoms, max_index=molecule.num_atoms
                )
        except (TypeError, ValueError) as exc:
            raise click.UsageError(
                f"Invalid -SA/--surface-atoms selection: {exc}"
            ) from exc
    if hybrid:
        kwargs["hybrid_mode"] = hybrid

    job_kwargs = dict(
        molecule=molecules,
        label=label,
        pymol_script=file,
        trace=trace,
        vdw=vdw,
        quiet_mode=quiet,
        command_line_only=command_line_only,
        coordinates=coordinates,
        skip_completed=skip_completed,
        hide_hydrogens=hide_hydrogens,
        **kwargs,
    )

    if is_derived_style:
        job_kwargs["style"] = normalized_style
    elif style is not None:
        job_kwargs["style"] = style

    try:
        job = visualization_job(**job_kwargs)
    except ValueError as exc:
        if population:
            raise click.UsageError(str(exc)) from exc
        raise

    return job
