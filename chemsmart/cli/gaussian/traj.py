import logging

import click

from chemsmart.cli.gaussian.crest import click_grouper_sub_options
from chemsmart.cli.gaussian.gaussian import (
    click_gaussian_jobtype_options,
    gaussian,
)
from chemsmart.cli.grouper.grouper import click_grouper_common_options
from chemsmart.cli.job import (
    click_frequency_check_options,
    click_job_options,
    click_nestable_options,
)
from chemsmart.cli.utils import check_source_frequencies
from chemsmart.jobs.gaussian import GaussianTrajJob
from chemsmart.utils.cli import (
    MyCommand,
    get_setting_from_jobtype_for_gaussian,
)
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@gaussian.command(cls=MyCommand)
@click_job_options
@click_frequency_check_options
@click_nestable_options
@click_gaussian_jobtype_options
@click_grouper_common_options
@click_grouper_sub_options
@click.option(
    "-ns",
    "--num-structures-to-run",
    type=int,
    default=None,
    help="Number of structures from the end of trajectory to submit "
    "for calculation. If not specified, all conformers will be submitted.",
)
@click.option(
    "-x",
    "--proportion-structures-to-use",
    type=float,
    default=0.1,
    help="Proportion of structures from the end of trajectory to use. \n"
    "Values ranges from 0.0 < x <=1.0. Defaults to 0.1 (last 10% of "
    "structures).",
)
@click.pass_context
def traj(
    ctx,
    skip_completed,
    child_index,
    jobtype,
    coordinates,
    step_size,
    num_steps,
    ignore_hydrogens,
    num_procs,
    threshold,
    num_groups,
    representative,
    grouping_strategy,
    inversion,
    fingerprint_type,
    use_weights,
    max_dev,
    num_structures_to_run,
    proportion_structures_to_use,
    checks_on_frequencies,
    **kwargs,
):
    """CLI subcommand for running Gaussian set jobs."""
    if checks_on_frequencies:
        check_source_frequencies(ctx, jobtype, last_only=True)

    # Validate mutual exclusivity of -g and -ns
    if grouping_strategy is not None and num_structures_to_run is not None:
        raise click.UsageError(
            "Options -g/--grouping-strategy and -ns/--num-structures-to-run are mutually exclusive. "
            "Use -g to group structures, or -ns to select number of structures, but not both."
        )

    # get jobrunner for running Gaussian set jobs
    jobrunner = ctx.obj["jobrunner"]

    # get settings from project
    project_settings = ctx.obj["project_settings"]
    structure_set_settings = get_setting_from_jobtype_for_gaussian(
        project_settings, jobtype, coordinates, step_size, num_steps
    )

    # job setting from filename or default, with updates from user in cli
    # specified in keywords
    # e.g., `sub.py gaussian -c <user_charge> -m <user_multiplicity>`
    job_settings = ctx.obj["job_settings"]
    keywords = ctx.obj["keywords"]

    structure_set_settings = structure_set_settings.merge(
        job_settings, keywords=keywords
    )

    check_charge_and_multiplicity(structure_set_settings)

    # get molecule
    molecules = ctx.obj[
        "molecules"
    ]  # use all molecules as a list for crest jobs

    # get label for the job
    label = ctx.obj["label"]
    label = f"{label}_{jobtype}"
    logger.debug(f"Label for job: {label}")

    logger.info(
        f"Simulated annealing {jobtype} settings from project: "
        f"{structure_set_settings.__dict__}"
    )

    return GaussianTrajJob(
        molecules=molecules,
        settings=structure_set_settings,
        label=label,
        jobrunner=jobrunner,
        grouping_strategy=grouping_strategy,
        num_procs=num_procs,
        num_structures_to_run=num_structures_to_run,
        proportion_structures_to_use=proportion_structures_to_use,
        num_groups=num_groups,
        representative_strategy=representative,
        ignore_hydrogens=ignore_hydrogens,
        use_weights=use_weights,
        max_dev=max_dev,
        threshold=threshold,
        fingerprint_type=fingerprint_type,
        inversion=inversion,
        skip_completed=skip_completed,
        child_index=child_index,
        **kwargs,
    )
