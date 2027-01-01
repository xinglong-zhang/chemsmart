"""
ORCA Single Point Calculation CLI Module

This module provides the command-line interface for ORCA single point
energy calculations. Single point calculations compute the energy and
properties of a molecule at a fixed geometry without optimization.
"""

import logging

import click

from chemsmart.cli.job import (
    click_frequency_check_options,
    click_job_options,
)
from chemsmart.cli.orca.orca import click_orca_solvent_options, orca
from chemsmart.cli.orca.qmmm import create_orca_qmmm_subcommand
from chemsmart.cli.utils import build_jobs, check_source_frequencies
from chemsmart.utils.cli import MyGroup
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@orca.group("sp", cls=MyGroup, invoke_without_command=True)
@click_job_options
@click_frequency_check_options
@click_orca_solvent_options
@click.pass_context
def sp(
    ctx,
    remove_solvent,
    solvent_model,
    solvent_id,
    solvent_options,
    solventfilename,
    skip_completed,
    checks_on_frequencies,
    **kwargs,
):
    """
    Run ORCA single point energy calculations.

    This command performs single point energy calculations using ORCA
    at the current molecular geometry without any optimization. It's
    useful for computing energies, electronic properties, and other
    molecular characteristics at a fixed structure.

    The calculation uses settings from the project configuration merged
    with any command-line overrides. Charge and multiplicity are validated
    before running the calculation.
    """
    if checks_on_frequencies:
        check_source_frequencies(ctx, "sp")

    # get single point settings from project configuration
    project_settings = ctx.obj["project_settings"]
    sp_settings = project_settings.sp_settings()
    logger.debug(f"Loaded single point settings from project: {sp_settings}")

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `chemsmart sub orca -c <user_charge> -m <user_multiplicity> sp`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    # merge project sp settings with job settings from cli keywords
    sp_settings = sp_settings.merge(job_settings, keywords=keywords)

    # cli-supplied solvent model, solvent id, and additional solvent options
    sp_settings.modify_solvent(
        remove_solvent=remove_solvent,
        solvent_model=solvent_model,
        solvent_id=solvent_id,
    )
    if solvent_options is not None:
        sp_settings.additional_solvent_options = solvent_options
    if solventfilename is not None:
        sp_settings.solventfilename = solventfilename

    logger.info(f"Final single point settings: {sp_settings.__dict__}")

    ctx.obj["parent_skip_completed"] = skip_completed
    ctx.obj["parent_kwargs"] = kwargs
    ctx.obj["parent_settings"] = sp_settings
    ctx.obj["parent_jobtype"] = "sp"

    if ctx.invoked_subcommand is not None:
        return

    # validate charge and multiplicity consistency only for direct sp jobs
    check_charge_and_multiplicity(sp_settings)

    from chemsmart.jobs.orca.batch import ORCABatchJob
    from chemsmart.jobs.orca.singlepoint import ORCASinglePointJob
    from chemsmart.utils.cli import sp_label_qualifier

    return build_jobs(
        ctx,
        ORCASinglePointJob,
        sp_settings,
        skip_completed,
        kwargs,
        batch_cls=ORCABatchJob,
        finalize_label=lambda label: label.qualified(
            sp_label_qualifier(sp_settings)
        ),
    )


create_orca_qmmm_subcommand(sp)
