import logging

import click

from chemsmart.cli.gaussian.gaussian import (
    click_gaussian_irc_options,
    gaussian,
)
from chemsmart.cli.job import click_frequency_check_options, click_job_options
from chemsmart.cli.utils import check_source_frequencies
from chemsmart.utils.cli import MyCommand, update_irc_label
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@gaussian.command("irc", cls=MyCommand)
@click_job_options
@click_frequency_check_options
@click_gaussian_irc_options
@click.pass_context
def irc(
    ctx,
    flat_irc,
    predictor,
    recorrect,
    recalc_step,
    maxpoints,
    maxcycles,
    stepsize,
    direction,
    skip_completed,
    checks_on_frequencies,
    **kwargs,
):
    """CLI subcommand for running Gaussian IRC jobs."""
    if checks_on_frequencies:
        check_source_frequencies(ctx, "irc", last_only=True)

    # get jobrunner for running Gaussian IRC jobs
    jobrunner = ctx.obj["jobrunner"]

    # get settings from project
    project_settings = ctx.obj["project_settings"]
    irc_project_settings = project_settings.irc_settings()

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `sub.py gaussian -c <user_charge> -m <user_multiplicity>`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    # merge project irc settings with job settings from cli keywords from
    # cli.orca.py subcommands
    irc_settings = irc_project_settings.merge(job_settings, keywords=keywords)

    # update irc_settings if any attribute is specified in cli options
    # suppose project has a non None value,
    # and user does not specify a value (None),
    # then the project value should be used
    # and unmodified, ie, should not be merged.
    # update value only if user specifies a value for the attribute:
    if predictor is not None:
        irc_settings.predictor = predictor
    if recorrect is not None:
        irc_settings.recorrect = recorrect
    if recalc_step is not None:
        irc_settings.recalc_step = recalc_step
    if maxpoints is not None:
        irc_settings.maxpoints = maxpoints
    if maxcycles is not None:
        irc_settings.maxcycles = maxcycles
    if stepsize is not None:
        irc_settings.stepsize = stepsize
    if flat_irc is not None:
        irc_settings.flat_irc = flat_irc
    if direction is not None:
        irc_settings.direction = direction

    check_charge_and_multiplicity(irc_settings)

    # get molecule
    molecules = ctx.obj[
        "molecules"
    ]  # use all molecules as a list for crest jobs
    molecule = molecules[-1]  # get last molecule from list of molecules

    # get label for the job
    label = ctx.obj["label"]
    label = update_irc_label(
        label=label,
        direction=irc_settings.direction,
        flat_irc=irc_settings.flat_irc,
    )

    logger.debug(f"Label for job: {label}")

    logger.info(f"IRC job settings from project: {irc_settings.__dict__}")

    from chemsmart.jobs.gaussian.irc import GaussianIRCJob

    return GaussianIRCJob(
        molecule=molecule,
        settings=irc_settings,
        label=label,
        jobrunner=jobrunner,
        skip_completed=skip_completed,
        **kwargs,
    )
