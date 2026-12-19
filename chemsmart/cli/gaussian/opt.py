import logging

import click

from chemsmart.cli.gaussian.gaussian import gaussian

# Import and register qmmm subcommand
from chemsmart.cli.gaussian.qmmm import create_qmmm_subcommand
from chemsmart.cli.job import click_job_options
from chemsmart.cli.utils import build_jobs, freeze_atoms_on_copy
from chemsmart.utils.cli import MyGroup
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@gaussian.group("opt", cls=MyGroup, invoke_without_command=True)
@click_job_options
@click.option(
    "-f",
    "--freeze-atoms",
    type=str,
    help="Indices of atoms to freeze for constrained optimization. 1-indexed.",
)
@click.pass_context
def opt(ctx, freeze_atoms, skip_completed, **kwargs):
    """CLI subcommand for running Gaussian optimization calculation."""

    # get settings from project
    project_settings = ctx.obj["project_settings"]
    opt_settings = project_settings.opt_settings()

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `sub.py gaussian -c <user_charge> -m <user_multiplicity>`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    # merge project opt settings with job settings from cli keywords from
    # cli.gaussian.py subcommands
    opt_settings = opt_settings.merge(job_settings, keywords=keywords)

    logger.info(f"Opt job settings from project: {opt_settings.__dict__}")

    # Store parent context for potential qmmm subcommand
    ctx.obj["parent_skip_completed"] = skip_completed
    ctx.obj["parent_freeze_atoms"] = freeze_atoms
    ctx.obj["parent_kwargs"] = kwargs
    ctx.obj["parent_settings"] = opt_settings
    ctx.obj["parent_jobtype"] = "opt"

    if ctx.invoked_subcommand is not None:
        return

    check_charge_and_multiplicity(opt_settings)

    from chemsmart.jobs.gaussian.batch import GaussianBatchJob
    from chemsmart.jobs.gaussian.opt import GaussianOptJob

    return build_jobs(
        ctx,
        GaussianOptJob,
        opt_settings,
        skip_completed,
        kwargs,
        batch_cls=GaussianBatchJob,
        prepare_molecule=freeze_atoms_on_copy(freeze_atoms),
    )


create_qmmm_subcommand(opt)
