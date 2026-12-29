import functools
import glob
import logging
import os

import click

from chemsmart.cli.database.database import click_database_id_options
from chemsmart.cli.job import (
    click_file_label_and_index_options,
    click_filenames_options,
    click_folder_options,
    click_pubchem_options,
)
from chemsmart.database.utils import is_chemsmart_database
from chemsmart.io.folder import BaseFolder
from chemsmart.io.molecules.structure import Molecule, QMMMMolecule
from chemsmart.jobs.mol.runner import PYMOL_VISUALIZE_STYLE_CLI_CHOICES
from chemsmart.utils.cli import MyGroup
from chemsmart.utils.io import select_items_by_index
from chemsmart.utils.labels import JobLabel

logger = logging.getLogger(__name__)


def click_population_exports(func):
    """Optional sidecars for atom-centered Mulliken sessions."""
    func = click.option(
        "--png", is_flag=True, help="Also render a 300 dpi atomic map."
    )(func)
    return click.option(
        "--csv", is_flag=True, help="Also export the per-atom Mulliken data."
    )(func)


def click_pymol_visualization_options(
    func=None, *, include_visualize_styles=False
):
    """Common click options for PyMOL visualization."""

    def decorator(f):
        style_choices = ["pymol", "cylview", "cylview-flat"]
        style_help = (
            'PyMOL render style. Choices include "pymol", "cylview", '
            'or "cylview-flat"'
        )
        if include_visualize_styles:
            style_choices.extend(PYMOL_VISUALIZE_STYLE_CLI_CHOICES)
            style_help += (
                ', or any scientific style such as "editorial-minimal" '
                "(visualize subcommand only; use -H/--hybrid for group highlighting)"
            )

        @click.option(
            "-f",
            "--file",
            type=str,
            default=None,
            help="PyMOL file script or style. If not specified, defaults to "
            "zhang_group_pymol_style.py.",
        )
        @click.option(
            "-s",
            "--style",
            type=click.Choice(style_choices, case_sensitive=False),
            default=None,
            help=style_help + ".",
        )
        @click.option(
            "-t/",
            "--trace/--no-trace",
            type=bool,
            default=True,
            help="PyMOL option to ray trace or not. Defaults to True.",
        )
        @click.option(
            "-v",
            "--vdw",
            is_flag=True,
            default=False,
            help="Add Van der Waals surface. Defaults to False.",
        )
        @click.option(
            "-q",
            "--quiet",
            is_flag=True,
            default=False,
            help="Run PyMOL in quiet mode. Defaults to False.",
        )
        @click.option(
            "--command-line-only/--no-command-line-only",
            is_flag=True,
            default=True,
            help="Run PyMOL in command line only mode. Defaults to True.",
        )
        @click.option(
            "-c",
            "--coordinates",
            default=None,
            help="List of coordinates (bonds, angles, and dihedrals) for "
            "labelling. 1-indexed.",
        )
        @click.option(
            "--label-offset",
            type=str,
            default=None,
            help="Tuple for offsetting label position in mol jobs.",
        )
        @functools.wraps(f)
        def wrapper_common_options(*args, **kwargs):
            return f(*args, **kwargs)

        return wrapper_common_options

    if func is not None:
        return decorator(func)
    return decorator


def click_pymol_hybrid_visualization_options(f):
    """Group all hybrid visualization options for reuse."""

    @click.option(
        "-H",
        "--hybrid",
        type=click.Choice(["surface", "transparent"], case_sensitive=False),
        is_flag=False,
        flag_value="surface",
        default=None,
        help="A bare -H selects surface. Transparent keeps the template "
        "colors unless -C, -P, or --new-color-* is given.",
    )
    @click.option(
        "-AT",
        "--atom-transparency",
        type=click.FloatRange(0, 1),
        help="Background atom transparency for -H transparent (default 0.4).",
    )
    @click.option(
        "-BT",
        "--bond-transparency",
        type=click.FloatRange(0, 1),
        help="Background bond transparency for -H transparent (default 0.8).",
    )
    @click.option(
        "-G",
        "--groups",
        multiple=True,
        type=str,
        help=(
            "Indexes of atoms to select for a group. "
            "Repeatable for multiple groups, "
            "e.g., -G '1-5' -G '6,7,8'."
        ),
    )
    @click.option(
        "-C",
        "--colors",
        multiple=True,
        type=str,
        help=(
            "Color for each group. Repeatable to match -G options. "
            "Example color scheme: ['cbap', 'cbac', 'cbay', 'cbag', ...]."
        ),
    )
    @click.option(
        "-SC",
        "--surface-color",
        type=str,
        default=None,
        help="Surface color for -H surface.",
    )
    @click.option(
        "-ST",
        "--surface-transparency",
        type=str,
        default=None,
        help="Surface transparency for -H surface.",
    )
    @click.option(
        "-SA",
        "--surface-atoms",
        type=str,
        default=None,
        help="Atom indices for a separate -H surface object, "
        "e.g. -SA '27-55,61,64-68'. Defaults to a whole-molecule surface.",
    )
    @click.option(
        "-NC",
        "--new-color-carbon",
        type=str,
        default=None,
        help="Color carbon atoms with user-specified color, "
        "e.g. -NC [0.8, 0.8, 0.9]",
    )
    @click.option(
        "-NN",
        "--new-color-nitrogen",
        type=str,
        default=None,
        help="Color nitrogen atoms with user-specified color, "
        "e.g. -NN [0.6, 0.8, 1.0]",
    )
    @click.option(
        "-NO",
        "--new-color-oxygen",
        type=str,
        default=None,
        help="Color oxygen atoms with user-specified color, "
        "e.g. -NO [1.0, 0.7, 0.7]",
    )
    @click.option(
        "-NS",
        "--new-color-sulfur",
        type=str,
        default=None,
        help="Color sulfur atoms with user-specified color, "
        "e.g. -NS [0.8, 0.8, 0.9]",
    )
    @click.option(
        "-NP",
        "--new-color-phosphorus",
        type=str,
        default=None,
        help="Color phosphorus atoms with user-specified color. "
        "e.g. -NP [1.0, 0.85, 0.6]",
    )
    @click.option(
        "-SR",
        "--stick-radius",
        type=float,
        default=None,
        help="Stick radius for the highlighted hybrid region. "
        "Background sticks use this value minus 0.05.",
    )
    @click.option(
        "-SS",
        "--sphere-scale",
        type=float,
        default=None,
        help="Sphere scale for the highlighted hybrid region. "
        "Background spheres use this value minus 0.05.",
    )
    @click.option(
        "--palette-file",
        type=str,
        default=None,
        help="JSON file of named element-color palettes. Optional. "
        "If omitted, -P/--palette uses the preset schemes in "
        "hybrid_palettes.json. If given, file schemes override "
        "presets with the same name and add new names.",
    )
    @click.option(
        "-P",
        "--palette",
        multiple=True,
        type=str,
        help="Palette name for each -G/--groups group. Repeatable and "
        "ordered to match -G. Use -P after visualize; mol -P is "
        "--pubchem. Preset names: slate, teal, violet, "
        "orange, metal, context. --palette-file can override these "
        "names and add new ones. If --palette-file is given without "
        "-P, the file must contain at least one scheme per -G group; "
        "the first schemes are used in order.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_pymol_nci_options(f):
    """Common click options for PyMOL NCI visualization."""

    @click.option(
        "-i",
        "--isosurface-value",
        type=float,
        default=None,
        help="Isosurface value for NCI plot. Defaults to 0.5.",
    )
    @click.option(
        "-r",
        "--color-range",
        type=float,
        default=1.0,
        help="Ramp range for NCI plot. Defaults to 1.0.",
    )
    @click.option(
        "-b",
        "--binary/--no-binary",
        is_flag=True,
        default=False,
        help="Plot NCI plots with two colors only. Defaults to False.",
    )
    @click.option(
        "--intermediate/--no-intermediate",
        is_flag=True,
        default=False,
        help="Plot NCI plots with intermediate range colors. Defaults to False.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_pymol_mo_options(f):
    """Common click options for PyMOL molecular orbital visualization."""

    @click.option(
        "-n",
        "--number",
        type=int,
        default=None,
        help="Molecular orbital number to be visualized (e.g., 31 will "
        "visualize MO #31). Defaults to None.",
    )
    @click.option(
        "-h",
        "--homo",
        is_flag=True,
        default=False,
        help="Plot the highest occupied molecular orbital (HOMO). "
        "Defaults to False.",
    )
    @click.option(
        "-l",
        "--lumo",
        is_flag=True,
        default=False,
        help="Plot the lowest unoccupied molecular orbital (LUMO). "
        "Defaults to False.",
    )
    @click.option(
        "-sw",
        "--swap",
        is_flag=True,
        default=False,
        help="Swap positive and negative orbital phase colors.",
    )
    @click.option(
        "-cp",
        "--color-positive",
        type=str,
        default=None,
        help="Color for the positive orbital phase isosurface, "
        "e.g. -cp '[0,1,0]' or -cp blue.",
    )
    @click.option(
        "-cn",
        "--color-negative",
        type=str,
        default=None,
        help="Color for the negative orbital phase isosurface, "
        "e.g. -cn '[1,0,0]' or -cn red.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_pymol_pml_options(f):
    """Common click options for PyMOL .pml files."""

    @click.option(
        "-i",
        "--isosurface-value",
        type=float,
        default=None,
        help="Set isosurface value to be used in PyMOL .pml file.",
    )
    @click.option(
        "-tv",
        "--transparency-value",
        type=float,
        default=None,
        help="Set transparency value to be used in PyMOL .pml file. "
        "Value range: 0.0 - 1.0; 0.0 = fully opaque; 1.0 = fully transparent.",
    )
    @click.option(
        "-sq",
        "--surface-quality",
        type=int,
        default=None,
        help="Set surface quality in PyMOL .pml file. Controls the "
        "quality of molecular surfaces. Higher values yield smoother "
        "surfaces but may increase rendering time. 0 = Low quality "
        "(fast, faceted surfaces); 1 = Medium quality (balanced); "
        "2 = High quality (smooth surfaces, slower rendering); "
        "3 = Very high quality (very smooth, longest rendering time); "
        "4 = Ultra quality (maximum smoothness, may be very slow).",
    )
    @click.option(
        "-a",
        "--antialias-value",
        type=int,
        default=None,
        help="Set antialias value in PyMOL .pml file. Controls smoothing of edges "
        "in the 3D rendering (anti-aliasing). Helps remove jagged edges, "
        "especially useful for high-quality figures. 0 = Off (fast, jagged edges); "
        "1 = On (basic anti-aliasing); 2 = Higher quality anti-aliasing. "
        "Some builds allow up to 4.",
    )
    @click.option(
        "-m",
        "--ray-trace-mode",
        type=int,
        default=None,
        help="Set ray trace mode in PyMOL .pml file. Controls quality "
        "of ray-traced images. Higher values yield better quality "
        "but take longer to render. 0 = Normal shading (standard "
        "photorealistic render); 1 = Cartoon/line outlines (black "
        "outlines around objects, like cell-shading); 2 = Black "
        "outline only (no shading, wireframe-like appearance); "
        "3 = White outline mode (for figures on dark backgrounds).",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_pymol_save_options(f):
    """Common click options for PyMOL save options."""

    @click.option(
        "-o",
        "--overwrite",
        is_flag=True,
        default=False,
        help="Overwrite existing files. Defaults to False.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


@click.group(cls=MyGroup)
@click_filenames_options
@click_file_label_and_index_options
@click_database_id_options
@click_folder_options
@click_pubchem_options
@click.pass_context
def mol(
    ctx,
    filenames,
    label,
    append_label,
    index,
    record_index,
    record_id,
    structure_id,
    structure_index,
    molecule_id,
    directory,
    filetype,
    program,
    pubchem,
    **kwargs,
):
    """
    CLI subcommand for running PyMOL visualization
    jobs using the chemsmart framework.

    Example usage:
        chemsmart run mol -f test.xyz visualize -c
        [[413,409],[413,412],[413,505],[413,507]]

    Also supports creating one PyMOL file from all files
        belonging to a filetype in a directory:
        chemsmart run mol -d directory -t log visualize -c
        [[413,409],[413,412],[413,505],[413,507]]
    This creates a PyMOL file visualizing the last structure
        of all .log files in the specified directory.

    Also supports creating one PyMOL file from all output files
        belonging to a program in a directory:
        chemsmart run mol -d directory -p gaussian visualize -c
        [[413,409],[413,412],[413,505],[413,507]]
    This creates a PyMOL file visualizing the last structure
        of all Gaussian output files in the specified directory.
    """
    # Ensure ctx.obj is a dict and initialize molecules variable
    ctx.ensure_object(dict)
    # mark this pipeline as not QMMM by default
    ctx.obj.setdefault("qmmm", False)
    ctx.obj.setdefault("source_basename", None)
    ctx.obj["label_provided"] = label is not None
    molecules = None
    source_basename = None

    # -i/--index and --si/--structure-index are equivalent aliases
    if index is not None and structure_index is not None:
        raise click.UsageError(
            "-i/--index and --si/--structure-index are mutually exclusive. "
            "Use only one to specify the structure index."
        )
    # If --si is given, treat it as -i so all downstream code uses index
    if structure_index is not None:
        index = structure_index

    # Normalize empty tuple to None (click's
    # multiple=True returns () when no -f provided)
    if not filenames:
        filenames = None
    single_filename = None
    if filenames is not None and len(filenames) == 1:
        single_filename = filenames[0]

    is_chemsmart_db = is_chemsmart_database(single_filename)
    if is_chemsmart_db:
        record_selectors = [
            record_index is not None,
            record_id is not None,
        ]
        selector_count = (
            (record_index is not None)
            + (record_id is not None)
            + (structure_id is not None)
            + (molecule_id is not None)
        )
        if selector_count != 1:
            raise click.UsageError(
                "For chemsmart database input, select exactly one of "
                "--ri/--record-index, --rid/--record-id, "
                "--sid/--structure-id, or --mid/--molecule-id."
            )
        if index is not None and not any(record_selectors):
            raise click.UsageError(
                "For chemsmart database input, -i/--index (or --si/--structure-index) "
                "can only be used together with --ri/--record-index or --rid/--record-id."
            )

    # obtain molecule structure
    if directory is not None and filetype is not None:
        ctx.obj["directory"] = directory
        ctx.obj["filetype"] = filetype
        filenames = glob.glob(f"{directory}/*.{filetype}")
        ctx.obj["index"] = index
        ctx.obj["filenames"] = filenames
        mols = []
        for filename in filenames:
            mols.append(Molecule.from_filepath(filename))
        ctx.obj["molecules"] = mols
        if label is None:
            label = (
                f"all_{filetype}_files_in_"
                f"{os.path.basename(os.path.abspath(directory))}"
            )
        ctx.obj["label"] = label
        ctx.obj["qmmm"] = False
        return

    if directory is not None and program is not None:
        ctx.obj["directory"] = directory
        ctx.obj["program"] = program.lower()
        ctx.obj["index"] = index
        folder = BaseFolder(directory)
        filenames = folder.get_all_output_files_in_current_folder_by_program(
            program
        )
        ctx.obj["filenames"] = filenames
        mols = []
        for filename in filenames:
            mols.append(Molecule.from_filepath(filename))
        ctx.obj["molecules"] = mols
        if label is None:
            label = (
                f"all_output_files_from_{program}_in_"
                f"{os.path.basename(os.path.abspath(directory))}"
            )
        ctx.obj["label"] = label
        ctx.obj["qmmm"] = False
        return

    if filenames is None and pubchem is None:
        # this is fine for PyMOL IRC Movie Job and Align job
        logger.warning("[filename] or [pubchem] has not been specified!")
        ctx.obj["molecules"] = None
        ctx.obj["label"] = None
        ctx.obj["qmmm"] = False
        return
    # if both filename and pubchem are specified, raise error
    if filenames and pubchem:
        raise ValueError(
            "Both [filename] and [pubchem] have been specified!\n"
            "Please specify only one of them."
        )

    # if filename is specified, read the file and obtain molecule
    if filenames:
        # Check if this is an align task by looking
        # for " align" in invokded subcommand
        is_align_task = ctx.invoked_subcommand == "align"

        if is_align_task:
            # Multiple filenames - pass to align command
            ctx.obj["filenames"] = filenames
            ctx.obj["index"] = index
            ctx.obj["directory"] = None
            ctx.obj["filetype"] = None
            ctx.obj["molecules"] = None
            ctx.obj["label"] = label
            ctx.obj["qmmm"] = False
            return
        else:
            if len(filenames) == 1:
                filenames = filenames[0]
                source_basename = os.path.splitext(
                    os.path.basename(filenames)
                )[0]
                molecules = Molecule.from_filepath(
                    filepath=filenames, index=":", return_list=True
                )
            if single_filename:
                filenames = single_filename
                if is_chemsmart_db:
                    if molecule_id is not None:
                        molecules = Molecule.from_filepath(
                            filepath=filenames,
                            return_list=True,
                            molecule_id=molecule_id,
                        )
                    elif structure_id is not None:
                        molecules = Molecule.from_filepath(
                            filepath=filenames,
                            return_list=True,
                            structure_id=structure_id,
                        )
                    else:
                        molecules = Molecule.from_filepath(
                            filepath=filenames,
                            index=index or "-1",
                            return_list=True,
                            record_index=record_index,
                            record_id=record_id,
                        )
                else:
                    molecules = Molecule.from_filepath(
                        filepath=filenames, index=":", return_list=True
                    )
                assert (
                    molecules is not None
                ), f"Could not obtain molecule from {filenames}!"
                logger.debug(f"Obtained molecule {molecules} from {filenames}")
            else:
                raise ValueError(
                    f"This task can only process one file, "
                    f"but {len(filenames)} files were provided. "
                )

    # if pubchem is specified, obtain molecule from PubChem
    if pubchem:
        molecules = Molecule.from_pubchem(identifier=pubchem, return_list=True)
        assert (
            molecules is not None
        ), f"Could not obtain molecule from PubChem {pubchem}!"
        logger.debug(f"Obtained molecule {molecules} from PubChem {pubchem}")

    # update labels; long database identifiers are shortened
    source = JobLabel.source_name(
        filenames,
        **(
            dict(
                structure_id=structure_id and structure_id[:12],
                record_id=record_id and record_id[:12],
                record_index=record_index,
                molecule_id=molecule_id and molecule_id[:16],
            )
            if is_chemsmart_db
            else {}
        ),
    )
    label = str(
        JobLabel.from_cli(
            label=label, append_label=append_label, source=source
        )
    )

    logger.info(
        f"Obtained molecules: {molecules} before applying indices,"
        f"with label: {label}"
    )

    # if user has specified an index to use to access particular structure
    # then return that structure as a list
    if index is not None and not is_chemsmart_db:
        logger.debug(f"Using molecule with index: {index}")
        molecules = select_items_by_index(
            molecules,
            index,
            allow_duplicates=False,
            allow_out_of_range=False,
        )
    elif not is_chemsmart_db:
        molecules = [molecules[-1]]  # Default: last molecule as list

    logger.debug(f"Obtained molecules: {molecules}")

    # store objects and ensure qmmm flag is explicit
    ctx.obj["molecules"] = (
        molecules  # molecules as a list, as some jobs requires all structures to be used
    )
    ctx.obj["label"] = label
    ctx.obj["index"] = index
    ctx.obj["directory"] = directory
    ctx.obj["filetype"] = filetype
    ctx.obj["filenames"] = filenames
    ctx.obj["source_basename"] = source_basename
    ctx.obj["qmmm"] = False


@mol.result_callback()
@click.pass_context
def mol_process_pipeline(ctx, *args, **kwargs):
    kwargs.update({"subcommand": ctx.invoked_subcommand})
    ctx.obj[ctx.info_name] = kwargs
    return args[0]


@click.group(cls=MyGroup)
@click_filenames_options
@click_file_label_and_index_options
@click_folder_options
@click_pubchem_options
@click.pass_context
def mol_qmmm(
    ctx,
    filenames,
    label,
    append_label,
    index,
    directory,
    filetype,
    program,
    pubchem,
    **kwargs,
):
    """CLI group for working with QMMM-aware Molecules (QMMMMolecule).

    Mirrors the behaviour of `mol` but ensures the stored molecules are
    instances of `QMMMMolecule` so downstream commands can rely on
    QMMM-specific attributes and methods.
    """
    # Ensure ctx.obj is a dict and mark QMMM mode
    ctx.ensure_object(dict)
    ctx.obj["qmmm"] = True
    molecules = None

    # obtain molecule structure
    if directory is not None and filetype is not None:
        ctx.obj["directory"] = directory
        ctx.obj["filetype"] = filetype
        filenames = glob.glob(f"{directory}/*.{filetype}")
        ctx.obj["index"] = index
        ctx.obj["filenames"] = filenames
        mols = []
        for filename in filenames:
            mols.append(QMMMMolecule.from_filepath(filename))
        ctx.obj["molecules"] = mols
        if label is None:
            label = (
                f"all_{filetype}_files_in_"
                f"{os.path.basename(os.path.abspath(directory))}"
            )
        ctx.obj["label"] = label
        ctx.obj["qmmm"] = True
        return

    if directory is not None and program is not None:
        ctx.obj["directory"] = directory
        ctx.obj["program"] = program
        ctx.obj["index"] = index
        folder = BaseFolder(directory)
        filenames = folder.get_all_output_files_in_current_folder_by_program(
            program
        )
        ctx.obj["filenames"] = filenames
        mols = []
        for filename in filenames:
            mols.append(Molecule.from_filepath(filename))
        ctx.obj["molecules"] = mols
        if label is None:
            label = (
                f"all_output_files_from_{program}_in_"
                f"{os.path.basename(os.path.abspath(directory))}"
            )
        ctx.obj["label"] = label
        ctx.obj["qmmm"] = True
        return

    if filenames is None and pubchem is None:
        logger.warning("[filename] or [pubchem] has not been specified!")
        ctx.obj["molecules"] = None
        ctx.obj["label"] = None
        ctx.obj["qmmm"] = True
        return
    if filenames and pubchem:
        raise ValueError(
            "Both [filename] and [pubchem] have been specified!\n"
            "Please specify only one of them."
        )

    if filenames:
        if len(filenames) == 1:
            filenames = filenames[0]
            molecules = QMMMMolecule.from_filepath(
                filepath=filenames, index=":", return_list=True
            )
            assert (
                molecules is not None
            ), f"Could not obtain molecule from {filenames}!"
            logger.debug(f"Obtained molecule {molecules} from {filenames}")
        else:
            ctx.obj["filenames"] = filenames
            ctx.obj["index"] = index
            ctx.obj["directory"] = None
            ctx.obj["filetype"] = None
            ctx.obj["molecules"] = None
            ctx.obj["label"] = label
            ctx.obj["qmmm"] = True
            return

    if pubchem:
        molecules = QMMMMolecule.from_pubchem(
            identifier=pubchem, return_list=True
        )
        assert (
            molecules is not None
        ), f"Could not obtain molecule from PubChem {pubchem}!"
        logger.debug(f"Obtained molecule {molecules} from PubChem {pubchem}")

    label = str(
        JobLabel.from_cli(
            label=label,
            append_label=append_label,
            source=JobLabel.source_name(filenames),
        )
    )

    logger.debug(f"Obtained molecules: {molecules} before applying indices")

    if index is not None:
        logger.debug(f"Using molecule with index: {index}")
        molecules = select_items_by_index(
            molecules,
            index,
            allow_duplicates=False,
            allow_out_of_range=False,
        )
    else:
        molecules = [molecules[-1]]  # Default: last molecule as list

    logger.debug(f"Obtained molecules: {molecules}")

    # Convert Molecule -> QMMMMolecule for QMMM workflows
    if molecules is not None:
        converted = []
        for m in molecules:
            if isinstance(m, QMMMMolecule):
                converted.append(m)
            else:
                converted.append(QMMMMolecule(molecule=m))
        molecules = converted

    ctx.obj["molecules"] = molecules
    ctx.obj["label"] = label
    ctx.obj["qmmm"] = True


@mol_qmmm.result_callback()
@click.pass_context
def mol_qmmm_process_pipeline(ctx, *args, **kwargs):
    kwargs.update({"subcommand": ctx.invoked_subcommand})
    ctx.obj[ctx.info_name] = kwargs
    # mark that this pipeline used QMMM molecules
    ctx.obj["qmmm"] = True
    return args[0]
