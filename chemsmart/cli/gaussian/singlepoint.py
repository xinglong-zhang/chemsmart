import logging

import click

from chemsmart.cli.gaussian.gaussian import (
    click_gaussian_solvent_options,
    gaussian,
)
from chemsmart.cli.gaussian.qmmm import create_qmmm_subcommand
from chemsmart.cli.job import (
    click_frequency_check_options,
    click_job_options,
)
from chemsmart.cli.utils import build_jobs, check_source_frequencies
from chemsmart.utils.cli import MyGroup
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@gaussian.group("sp", cls=MyGroup, invoke_without_command=True)
@click_job_options
@click_frequency_check_options
@click_gaussian_solvent_options
@click.pass_context
def sp(
    ctx,
    remove_solvent,
    solvent_model,
    solvent_id,
    solvent_options,
    skip_completed,
    checks_on_frequencies,
    **kwargs,
):
    """CLI subcommand for running Gaussian single point calculation."""

    if checks_on_frequencies:
        check_source_frequencies(ctx, "sp")

    # get settings from project
    project_settings = ctx.obj["project_settings"]
    sp_settings = project_settings.sp_settings()

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `sub.py gaussian -c <user_charge> -m <user_multiplicity>`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    # merge project settings with job settings from cli keywords from
    # cli.gaussian.py subcommands
    sp_settings = sp_settings.merge(job_settings, keywords=keywords)

    # cli-supplied solvent model and solvent id
    sp_settings.modify_solvent(
        remove_solvent=remove_solvent,
        solvent_model=solvent_model,
        solvent_id=solvent_id,
    )

    if solvent_options is not None:
        sp_settings.additional_solvent_options = solvent_options

    logger.info(
        f"Single point job settings from project: {sp_settings.__dict__}"
    )

    # Store parent context for potential qmmm subcommand
    ctx.obj["parent_skip_completed"] = skip_completed
    ctx.obj["parent_freeze_atoms"] = None  # sp doesn't have freeze_atoms
    ctx.obj["parent_kwargs"] = kwargs
    ctx.obj["parent_settings"] = sp_settings
    ctx.obj["parent_jobtype"] = "sp"

    # If no subcommand invoked, run regular single point
    if ctx.invoked_subcommand is None:
        check_charge_and_multiplicity(sp_settings)

        from chemsmart.jobs.gaussian.batch import GaussianBatchJob
        from chemsmart.jobs.gaussian.singlepoint import GaussianSinglePointJob
        from chemsmart.utils.cli import sp_label_qualifier

        return build_jobs(
            ctx,
            GaussianSinglePointJob,
            sp_settings,
            skip_completed,
            kwargs,
            batch_cls=GaussianBatchJob,
            finalize_label=lambda label: label.qualified(
                sp_label_qualifier(sp_settings)
            ),
        )


# Register qmmm subcommand
create_qmmm_subcommand(sp)
