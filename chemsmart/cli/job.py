"""
CLI options for ALL jobs that can be run in this package.

This module provides common command-line interface decorators and options
that are shared across different job types in the chemsmart package.
"""

import functools

import click
import numpy as np


def click_job_options(f):
    """
    Common job control options for all job types.

    Provides standard options for job execution control, including
    the ability to skip completed jobs or force re-execution.
    """

    @click.option(
        "-S/-R",
        "--skip-completed/--no-skip-completed",
        is_flag=True,
        default=True,
        type=bool,
        help="Skip completed jobs. Use -R to rerun completed jobs.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_frequency_check_options(f):
    """Option to check the frequencies of the input structure first."""
    return click.option(
        "--checks-on-frequencies/--no-checks-on-frequencies",
        default=True,
        show_default=True,
        help="For sp, td, resp and irc jobs: stop if the input structure has "
        "the wrong number of imaginary frequencies. It must be 0 after an "
        "optimization, and 1 after a transition-state search or for irc. "
        "Use --no-checks-on-frequencies to run anyway.",
    )(f)


def click_nestable_options(f):
    """Options for nestable jobs (crest/QRC/dias/traj) array child selection."""

    @click.option(
        "--child-index",
        type=int,
        default=None,
        help=(
            "1-based nestable child index. Used by scheduler array "
            "runscripts so each task builds and runs only one child."
        ),
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_pubchem_options(f):
    """
    PubChem integration options for molecular structure retrieval.

    Provides command-line options for querying molecular structures
    from the PubChem database using various identifiers.
    """

    @click.option(
        "-P",
        "--pubchem",
        type=str,
        default=None,
        help="Queries structure from PubChem using name, smiles, cid and "
        "conformer information.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_ccdc_options(f):
    """
    CCDC integration options for molecular structure retrieval.

    Provides command-line options for querying molecular structures
    from the CCDC database using deposition numbers.
    """

    @click.option(
        "-CC",
        "--ccdc",
        type=str,
        default=None,
        help="Queries structure from CCDC database using deposition number "
        "(e.g., 1428476). Note: the short flag is -CC, since -C is "
        "already used for custom solvent input in Gaussian jobs.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_folder_options(f):
    """
    CLI options for directory-based batch processing.
    """

    @click.option(
        "-d",
        "--directory",
        default=None,
        help="Directory in which to run specific jobs for all files.",
    )
    @click.option(
        "-t",
        "--filetype",
        default=None,
        help="Type of file to run specific jobs for, if directory "
        "is specified.",
    )
    @click.option(
        "-p",
        "--program",
        default=None,
        type=str,
        help="Computational chemistry program whose output files should be "
        "processed.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_molecule_vibrational_displacement_options(f):
    """CLI options for the vibrationally_displaced()
    method of Molecule object."""

    @click.option(
        "-m",
        "--mode-idx",
        type=int,
        default=1,
        help="Mode number of vibrational mode. 1-indexed. "
        "Defaults to 1 (first vibrational mode).",
    )
    @click.option(
        "-a",
        "--amp",
        type=float,
        default=0.5,
        help="Amplitude for displacement for the chosen vibrational mode. "
        "Defaults to 0.5 Angstroms.",
    )
    @click.option(
        "-N",
        "--nframes",
        type=int,
        default=None,
        help="Number of frames to create molecules along the vibrational mode. "
        "Defaults to None, for which only one molecule will be created.",
    )
    @click.option(
        "-p",
        "--phase",
        type=float,
        default=np.pi / 2,
        help="Phase angle (radians) for displacement. "
        "Defaults to pi/2 so that sin(phase) = 1.",
    )
    @click.option(
        "--normalize/--no-normalize",
        type=bool,
        default=False,
        help="If True, scale the (un-weighted) mode so its largest "
        "per-atom displacement is 1.0, making `amp` the max displacement. "
        "Defaults to False.",
    )
    @click.option(
        "--return-xyz/--no-return-xyz",
        type=bool,
        default=False,
        help="If True and `nframes` is set, return a multi-frame XYZ string.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_filenames_options(f):
    """Common click options for specifying filenames via CLI."""

    @click.option(
        "-f",
        "--filenames",
        multiple=True,
        default=None,
        help="Filename to be supplied to the job. Accepts multiple values.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_filename_options(f):
    """Common click options for specifying filenames via CLI."""

    @click.option(
        "-f",
        "--filename",
        type=str,
        default=None,
        help="Filename from which new input is prepared.",
    )
    @functools.wraps(f)
    def wrapper_common_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_common_options


def click_label_options(f):
    """Click options ``-l/--label`` and ``-a/--append-label``, which name a
    job's files. ``JobLabel.from_cli`` builds the label from them and
    rejects both together."""
    f = click.option(
        "-a",
        "--append-label",
        type=str,
        default=None,
        help="Name to be appended to file for the job. "
        "Special characters such as apostrophe, comma, asterisk etc should be avoided.",
    )(f)
    return click.option(
        "-l",
        "--label",
        type=str,
        default=None,
        help="Write user input filename for the job (without extension). "
        "Special characters such as apostrophe, comma, asterisk etc should be avoided.",
    )(f)


def click_index_option(f):
    """Click option ``-i/--index``: the 1-based structures to use."""
    return click.option(
        "-i",
        "--index",
        type=str,
        default=None,
        help="Index of molecules to use; 1-based indices. "
        "If not specified, all molecules are passed to the job. "
        "Jobs that need only one molecule will use the last one. "
        "For chemsmart database files (.db), use together with --ri/--rid "
        "to select a structure index within the selected record.",
    )(f)


def click_file_label_and_index_options(f):
    """Common click options for specifying file
    label, append-label, and index via CLI."""
    # Applied innermost first, so --help lists -l, -a, -i in that order.
    return click_label_options(click_index_option(f))
