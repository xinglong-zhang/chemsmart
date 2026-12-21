import logging
import os
import platform
from multiprocessing import set_start_method
from pathlib import Path

import click

from chemsmart.cli.jobrunner import click_jobrunner_options
from chemsmart.cli.logger import logger_options
from chemsmart.cli.subcommands import subcommands
from chemsmart.jobs.batch import (
    BatchExecutionError,
    BatchJob,
    warn_legacy_job_list,
)
from chemsmart.jobs.job import Job, JobFailedError
from chemsmart.jobs.runner import JobRunner
from chemsmart.settings.server import Server
from chemsmart.utils.logger import create_logger

logger = logging.getLogger(__name__)


system_type = platform.system()

if system_type == "Darwin":
    try:
        set_start_method("fork")
    except RuntimeError as e:
        logger.error(f"Failed to set start method to 'fork' on Darwin: {e}")
elif system_type == "Windows":
    try:
        set_start_method("spawn")
    except RuntimeError as e:
        logger.error(f"Failed to set start method to 'spawn' on Windows: {e}")
else:
    pass


@click.group(name="run")
@click.pass_context
@click.option(
    "--batch-label",
    type=str,
    default=None,
    hidden=True,
)
@click.option("--batch-source", hidden=True)
@click.option("--batch-index", type=int, hidden=True)
@click_jobrunner_options(entry_point="run")
@logger_options
def run(
    ctx,
    batch_label,
    batch_source,
    batch_index,
    server,
    num_cores,
    num_gpus,
    mem_gb,
    array_concurrency,
    fake,
    scratch,
    delete_scratch,
    run_in_parallel,
    debug,
    stream,
):
    """
    Main command for running chemsmart jobs.

    This command sets up the job runner with specified computational
    resources and executes jobs directly in the current environment.
    """
    # Set up logging
    create_logger(debug=debug, stream=stream)
    logger.info("Entering main program")

    # Instantiate the jobrunner with CLI options
    if server is not None:
        server = Server.from_servername(server)
    jobrunner = JobRunner(
        server=server,
        scratch=scratch,
        delete_scratch=delete_scratch,
        fake=fake,
        no_run_in_parallel=not run_in_parallel,
        num_cores=num_cores,
        num_gpus=num_gpus,
        mem_gb=mem_gb,
        array_concurrency=array_concurrency,
    )

    # Log the scratch value for debugging purposes
    logger.debug(f"Scratch value passed from CLI: {scratch}")

    # Store the jobrunner and other options in the context object
    ctx.ensure_object(dict)  # Ensure ctx.obj is initialized as a dict
    ctx.obj["jobrunner"] = jobrunner
    ctx.obj["batch_label"] = batch_label
    ctx.obj["batch_source"] = batch_source
    ctx.obj["batch_index"] = batch_index


def _prepare_runner(single_job, jobrunner):
    return jobrunner.from_job(
        job=single_job,
        server=jobrunner.server,
        scratch=jobrunner.scratch,
        fake=jobrunner.fake,
        delete_scratch=jobrunner.delete_scratch,
        no_run_in_parallel=jobrunner.no_run_in_parallel,
        num_cores=jobrunner.num_cores,
        num_gpus=jobrunner.num_gpus,
        mem_gb=jobrunner.mem_gb,
        num_nodes=jobrunner.num_nodes,
    )


def _run_single_job(job, jobrunner):
    job.jobrunner = _prepare_runner(job, jobrunner)
    job.run()


@run.result_callback()
@click.pass_context
def process_pipeline(ctx, *args, **kwargs):
    """
    Process the job returned by subcommands.
    """
    logger.debug(f"Processing pipeline with args: {args}, kwargs: {kwargs}")
    # will give the following error if without **kwargs:
    # TypeError: process_pipeline() got an unexpected keyword argument
    # 'stream'

    # Retrieve the jobrunner from context
    # jobrunner at this stage is an instance of JobRunner class
    jobrunner = ctx.obj["jobrunner"]

    # Get the job (some command paths intentionally return no job object)
    if not args:
        logger.debug("No pipeline output returned. Skipping job execution.")
        return None
    job = args[0]
    logger.debug(f"Job to be run: {job}")
    batch_label = ctx.obj.get("batch_label")
    is_batch_task = (
        batch_label is not None or ctx.obj.get("batch_index") is not None
    )
    if is_batch_task:
        if isinstance(job, BatchJob):
            raise ValueError(
                "A batch subtask must resolve to a single job, not a BatchJob."
            )
        target_job = None
        if isinstance(job, list):
            if len(job) != 1:
                raise ValueError(
                    "A batch subtask must resolve to exactly one job."
                )
            target_job = job[0]
        elif isinstance(job, Job):
            target_job = job

        if target_job is not None:
            if batch_label is not None:
                target_job.label = batch_label
            label_file = os.environ.get("CHEMSMART_BATCH_LABEL_FILE")
            if label_file:
                Path(label_file).write_text(target_job.label)
            if os.environ.get("CHEMSMART_BATCH_RETRY") == "1":
                target_job.skip_completed = False

    # Handle None return (e.g., from post-processing subcommands like
    # boltzmann)
    if job is None:
        logger.debug(
            "No job to process (None returned). Skipping job execution."
        )
        return None

    # Handle list of jobs
    if isinstance(job, list):
        if not job:
            logger.debug("Empty job list. Skipping job execution.")
            return None
        if not all(isinstance(single_job, Job) for single_job in job):
            raise ValueError("Expected a list of Job instances.")
        warn_legacy_job_list(stacklevel=2)
        logger.info(
            f"Running {len(job)} jobs serially (legacy list path; "
            "prefer BatchJob)"
        )
        # One failed structure must not abandon the rest of the batch.
        failures = []
        for single_job in job:
            label = getattr(single_job, "label", single_job)
            logger.info(f"Running job: {label}")
            try:
                _run_single_job(single_job, jobrunner)
                if is_batch_task and not single_job.is_complete():
                    raise RuntimeError(
                        f"Batch task {single_job.label} did not complete."
                    )
            except Exception as exc:
                logger.error(
                    f"Job {label} failed in list execution: {exc}",
                    exc_info=not isinstance(exc, JobFailedError),
                )
                failures.append(f"- {label}: {exc}")
        if failures:
            raise click.ClickException(
                f"{len(failures)} of {len(job)} jobs failed:\n"
                + "\n".join(failures)
            )
        return None

    # Bind an engine runner from the first child so BatchJob can propagate
    # copies onto each child job.
    if isinstance(job, BatchJob):
        if not job.jobs:
            raise ValueError(f"BatchJob {job} has no child jobs to run.")
        job.jobrunner = _prepare_runner(job.jobs[0], jobrunner)
        try:
            job.run()
        except (BatchExecutionError, JobFailedError) as e:
            raise click.ClickException(str(e)) from e
        return None

    # Instantiate a specific jobrunner based on job type
    # jobrunner at this stage is an instance of specific JobRunner subclass
    # to run the job
    if isinstance(job, Job):
        # Attach jobrunner to job and run the job with the jobrunner
        try:
            _run_single_job(job, jobrunner)
        except JobFailedError as e:
            raise click.ClickException(str(e)) from e
        if is_batch_task and not job.is_complete():
            raise RuntimeError(f"Batch task {job.label} did not complete.")
    else:
        raise ValueError(f"Invalid job type: {type(job)}.")


for subcommand in subcommands:
    run.add_command(subcommand)


if __name__ == "__main__":
    obj: dict[str, str] = {}
    try:
        run(obj=obj)
    except KeyboardInterrupt as e:
        raise e
