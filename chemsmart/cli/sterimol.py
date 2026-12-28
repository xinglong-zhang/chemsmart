"""
Sterimol parameter CLI.

Registered as ``chemsmart run sterimol`` and ``chemsmart sub sterimol``.
Selects a substituent from a structure file and returns a SterimolJob, so a
wrong selection fails here, before any job is submitted.
"""

import logging

import click

from chemsmart.cli.job import click_file_label_and_index_options
from chemsmart.io.molecules.structure import Molecule
from chemsmart.jobs.batch import prepare_batch_jobs
from chemsmart.jobs.sterimol import SterimolBatchJob, SterimolJob
from chemsmart.utils.cli import MyCommand
from chemsmart.utils.labels import JobLabel
from chemsmart.utils.utils import get_list_from_string_range

logger = logging.getLogger(__name__)


def _read_molecules(filename, index):
    """Return the structures ``index`` selects from ``filename`` and their
    1-based indices; without ``index``, the last structure and ``None``."""
    try:
        if index is None:
            molecules = Molecule.from_filepath(
                filename, index="-1", return_list=True
            )
            indices = None
        else:
            molecules, indices = Molecule.from_filepath_with_indices(
                filepath=filename, index=index
            )
    except IndexError as err:
        raise ValueError(
            f"--index {index} does not select a structure in {filename}."
        ) from err
    if not molecules:
        raise ValueError(f"No structure could be read from {filename}.")
    return molecules, indices


def _parse_explicit_atoms(molecule, atoms, atom1, atom2):
    """Return the sorted atoms of an explicit ``--atoms`` selection."""
    selected = sorted(set(get_list_from_string_range(atoms)))
    invalid = [
        idx
        for idx in (atom1, atom2, *selected)
        if not 1 <= idx <= molecule.num_atoms
    ]
    if invalid:
        raise ValueError(
            f"Atom indices {invalid} are outside the valid 1-based range "
            f"1..{molecule.num_atoms}."
        )
    if atom1 in selected:
        raise ValueError(
            f"--atoms cannot contain the first axis atom ({atom1}), because "
            "it is not part of the substituent."
        )
    if atom2 not in selected:
        raise ValueError(
            f"--atoms must contain the second axis atom ({atom2}), because "
            "it is the first atom of the substituent."
        )
    return selected


def _select_auto_fragment(molecule, atom1, atom2):
    """Return the atoms that cutting the ``atom1``-``atom2`` bond separates."""
    try:
        return molecule.get_substituent_atoms(atom1, atom2)
    except ValueError as err:
        raise ValueError(f"{err} Select the atoms with --atoms.") from err


def _select_atoms(molecule, auto_fragment, atoms, atom1, atom2):
    """Return the selection method and the substituent atoms."""
    if auto_fragment:
        return "auto-fragment", _select_auto_fragment(molecule, atom1, atom2)
    return "explicit", _parse_explicit_atoms(molecule, atoms, atom1, atom2)


@click.command(name="sterimol", cls=MyCommand)
@click.option(
    "-f",
    "--filename",
    "--file",
    "filename",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="Geometry or calculation output file.",
)
@click.option(
    "--axis",
    nargs=2,
    type=click.IntRange(min=1),
    required=True,
    metavar="ATOM1 ATOM2",
    help="1-based parent atom and first substituent atom. "
    "The axis points from ATOM1 to ATOM2.",
)
@click.option(
    "--auto-fragment",
    is_flag=True,
    help="Select the substituent by cutting the ATOM1-ATOM2 bond.",
)
@click.option(
    "--atoms",
    type=str,
    default=None,
    help="Explicit 1-based substituent atoms, including ATOM2, "
    "e.g. '6,7,12-18'. Needed when the bond is in a ring or is not detected.",
)
@click_file_label_and_index_options
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False),
    default=None,
    help="JSON report to write. Defaults to {label}_sterimol.json. "
    "Not with several -i structures, which each write their own.",
)
@click.pass_context
def sterimol(
    ctx,
    filename,
    axis,
    auto_fragment,
    atoms,
    label,
    append_label,
    index,
    output,
):
    """
    Calculate Sterimol parameters L, B1 and B5 of a substituent.

    \b
    Run on this machine:
        chemsmart run sterimol -f molecule.xyz --axis 5 6 --auto-fragment
        chemsmart run sterimol -f molecule.xyz --axis 5 6 --atoms "6,7,12-18"
        chemsmart run sterimol -f traj.xyz -i 3 --axis 5 6 --auto-fragment \\
            -o sterimol.json

    \b
    Labels follow every program: <name>_idx<N>_<atom1>_<atom2>, where <name>
    is the file name, the -l label, or the file name with the -a text, and
    _idx<N> is the -i structure; several -i structures run one job each:
        chemsmart run sterimol -f traj.xyz -i 1,3 --axis 5 6 --auto-fragment

    \b
    Submit to a compute node:
        chemsmart sub -s SERVER sterimol -f molecule.xyz --axis 5 6 \\
            --auto-fragment
    """
    if auto_fragment == (atoms is not None):
        raise click.UsageError(
            "Use exactly one of --auto-fragment or --atoms."
        )

    atom1, atom2 = axis
    try:
        molecules, indices = _read_molecules(filename, index)
        selections = [
            _select_atoms(molecule, auto_fragment, atoms, atom1, atom2)
            for molecule in molecules
        ]
        job_label = JobLabel.from_cli(
            label=label,
            append_label=append_label,
            source=JobLabel.source_name(filename),
            index=JobLabel.selected_index(indices),
        )
    except (ValueError, IndexError, TypeError) as err:
        raise click.ClickException(str(err)) from err
    # The axis is part of every label, as a single point's solvent is.
    job_label = job_label.qualified(f"{atom1}_{atom2}")

    several = len(molecules) > 1
    if several and output is not None:
        raise click.UsageError(
            "-o/--output names one report; several -i structures each "
            "write their own {label}_sterimol.json."
        )
    if indices is None:
        indices = [None]

    jobs = [
        SterimolJob(
            molecule=molecule,
            atom1=atom1,
            atom2=atom2,
            substituent_atoms=selected,
            filename=filename,
            index="-1" if index is None else (str(idx) if several else index),
            selection=selection,
            output=output,
            label=str(job_label.indexed(idx) if several else job_label),
        )
        for molecule, idx, (selection, selected) in zip(
            molecules, indices, selections
        )
    ]
    if not several:
        return jobs[0]
    rewrite_cli = prepare_batch_jobs(
        jobs, indices, job_token=ctx.info_name, options_follow_token=True
    )
    return SterimolBatchJob(
        jobs=jobs, label=f"{job_label}_batch", rewrite_cli=rewrite_cli
    )
