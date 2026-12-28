import logging

import click

from chemsmart.cli.gaussian.gaussian import (
    click_gaussian_jobtype_options,
    gaussian,
)

# Import and register qmmm subcommand
from chemsmart.cli.gaussian.qmmm import create_qmmm_subcommand
from chemsmart.cli.job import click_job_options
from chemsmart.cli.utils import build_jobs
from chemsmart.utils.cli import MyGroup, get_setting_from_jobtype_for_gaussian
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@gaussian.group("modred", cls=MyGroup, invoke_without_command=True)
@click_job_options
@click_gaussian_jobtype_options
@click.pass_context
def modred(
    ctx, jobtype, coordinates, step_size, num_steps, skip_completed, **kwargs
):
    """CLI subcommand for running Gaussian modred jobs.

    Can be used standalone for regular modred or with the 'qmmm'
    subcommand for QM/MM modred calculations.

    Examples:
        chemsmart sub gaussian modred              # Regular modred
        chemsmart sub gaussian modred qmmm         # QM/MM modred
    """

    if jobtype is None:
        jobtype = "modred"

    # get settings from project
    project_settings = ctx.obj["project_settings"]
    modred_settings = get_setting_from_jobtype_for_gaussian(
        project_settings, jobtype, coordinates, step_size, num_steps
    )

    # Merge gaussian-level CLI overrides (e.g. -c/--charge, -m/--multiplicity).
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]
    modred_settings = modred_settings.merge(job_settings, keywords=keywords)

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `sub.py gaussian -c <user_charge> -m <user_multiplicity>`

    # merge project settings with job settings from cli keywords from
    # cli.gaussian.py subcommands
    # Store parent context for potential qmmm subcommand
    ctx.obj["parent_skip_completed"] = skip_completed
    ctx.obj["parent_freeze_atoms"] = None  # modred doesn't have freeze_atoms
    ctx.obj["parent_kwargs"] = kwargs
    ctx.obj["parent_settings"] = modred_settings
    ctx.obj["modred"] = "modred"
    ctx.obj["parent_jobtype"] = jobtype

    if ctx.invoked_subcommand is None:
        check_charge_and_multiplicity(modred_settings)

        logger.info(
            f"Modred settings from project: {modred_settings.__dict__}"
        )

        # If no subcommand invoked, run regular modred
        from chemsmart.jobs.gaussian.batch import GaussianBatchJob
        from chemsmart.jobs.gaussian.modred import GaussianModredJob

        return build_jobs(
            ctx,
            GaussianModredJob,
            modred_settings,
            skip_completed,
            kwargs,
            batch_cls=GaussianBatchJob,
        )


create_qmmm_subcommand(modred)
