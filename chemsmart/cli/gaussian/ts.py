import logging

import click

from chemsmart.cli.gaussian.gaussian import gaussian
from chemsmart.cli.gaussian.qmmm import create_qmmm_subcommand
from chemsmart.cli.job import click_job_options
from chemsmart.cli.utils import build_jobs, freeze_atoms_on_copy
from chemsmart.utils.cli import MyGroup
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@gaussian.group("ts", cls=MyGroup, invoke_without_command=True)
@click_job_options
@click.option(
    "-f",
    "--freeze-atoms",
    type=str,
    help="Indices of atoms to freeze for constrained optimization. 1-indexed.",
)
@click.pass_context
def ts(ctx, freeze_atoms, skip_completed, **kwargs):
    """CLI subcommand for running Gaussian transition state calculation."""

    # get settings from project
    project_settings = ctx.obj["project_settings"]
    ts_settings = project_settings.ts_settings()

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `sub.py gaussian -c <user_charge> -m <user_multiplicity>`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    # merge project opt settings with job settings from cli keywords from
    # cli.gaussian.py subcommands
    ts_settings = ts_settings.merge(job_settings, keywords=keywords)

    logger.info(f"TS job settings from project: {ts_settings.__dict__}")

    # Store parent context for potential qmmm subcommand
    ctx.obj["parent_skip_completed"] = skip_completed
    ctx.obj["parent_freeze_atoms"] = freeze_atoms
    ctx.obj["parent_kwargs"] = kwargs
    ctx.obj["parent_settings"] = ts_settings
    ctx.obj["parent_jobtype"] = "ts"

    if ctx.invoked_subcommand is not None:
        return

    check_charge_and_multiplicity(ts_settings)

    from chemsmart.jobs.gaussian.batch import GaussianBatchJob
    from chemsmart.jobs.gaussian.ts import GaussianTSJob

    return build_jobs(
        ctx,
        GaussianTSJob,
        ts_settings,
        skip_completed,
        kwargs,
        batch_cls=GaussianBatchJob,
        prepare_molecule=freeze_atoms_on_copy(freeze_atoms),
    )


create_qmmm_subcommand(ts)
