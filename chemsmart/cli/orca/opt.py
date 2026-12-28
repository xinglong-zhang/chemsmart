"""
ORCA Geometry Optimization CLI Module

This module provides the command-line interface for ORCA geometry
optimization calculations. It supports both unconstrained and constrained
optimizations with options for freezing specific atoms during the
optimization process.
"""

import logging

import click

from chemsmart.cli.job import click_job_options
from chemsmart.cli.orca.orca import click_orca_solvent_options, orca
from chemsmart.cli.orca.qmmm import create_orca_qmmm_subcommand
from chemsmart.cli.utils import build_jobs, freeze_atoms_on_copy
from chemsmart.utils.cli import MyGroup
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@orca.group("opt", cls=MyGroup, invoke_without_command=True)
@click_job_options
@click_orca_solvent_options
@click.option(
    "-f",
    "--freeze-atoms",
    type=str,
    help="Indices of atoms to freeze for constrained optimization. "
    "1-indexed.",
)
@click.option(
    "-i",
    "--invert-constraints/--no-invert-constraints",
    default=False,
    type=bool,
    help="Invert the constraints for frozen atoms in optimization.",
)
@click.pass_context
def opt(
    ctx,
    remove_solvent,
    solvent_model,
    solvent_id,
    solvent_options,
    solventfilename,
    freeze_atoms,
    invert_constraints,
    skip_completed,
    **kwargs,
):
    """
    Run ORCA geometry optimization calculations.

    This command performs geometry optimization using ORCA with support
    for both unconstrained and constrained optimizations. Users can
    specify atoms to freeze during optimization and configure various
    optimization parameters.

    The optimization uses settings from the project configuration merged
    with any command-line overrides. Charge and multiplicity are validated
    before running the calculation.
    """
    # get optimization settings from project configuration
    project_settings = ctx.obj["project_settings"]
    opt_settings = project_settings.opt_settings()
    logger.debug(f"Loaded optimization settings from project: {opt_settings}")

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `chemsmart sub orca -c <user_charge> -m <user_multiplicity> opt`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    # merge project opt settings with job settings from cli keywords
    opt_settings = opt_settings.merge(job_settings, keywords=keywords)
    opt_settings.invert_constraints = invert_constraints

    # cli-supplied solvent model, solvent id, and additional solvent options
    opt_settings.modify_solvent(
        remove_solvent=remove_solvent,
        solvent_model=solvent_model,
        solvent_id=solvent_id,
    )
    if solvent_options is not None:
        opt_settings.additional_solvent_options = solvent_options
    if solventfilename is not None:
        opt_settings.solventfilename = solventfilename

    logger.info(f"Final optimization settings: {opt_settings.__dict__}")

    ctx.obj["parent_skip_completed"] = skip_completed
    ctx.obj["parent_kwargs"] = kwargs
    ctx.obj["parent_settings"] = opt_settings
    ctx.obj["parent_jobtype"] = "opt"

    if ctx.invoked_subcommand is not None:
        return

    # validate charge and multiplicity consistency only for direct opt jobs
    check_charge_and_multiplicity(opt_settings)

    from chemsmart.jobs.orca.batch import ORCABatchJob
    from chemsmart.jobs.orca.opt import ORCAOptJob

    return build_jobs(
        ctx,
        ORCAOptJob,
        opt_settings,
        skip_completed,
        kwargs,
        batch_cls=ORCABatchJob,
        prepare_molecule=freeze_atoms_on_copy(freeze_atoms),
    )


create_orca_qmmm_subcommand(opt)
