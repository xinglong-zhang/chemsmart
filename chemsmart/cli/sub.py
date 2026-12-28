"""
Submission of jobs to queuing system via cli.

This module provides command-line interface for submitting jobs to
various queuing systems and cluster schedulers.
"""

import copy
import logging

import click
from click.core import ParameterSource

from chemsmart.cli.jobrunner import click_jobrunner_options
from chemsmart.cli.logger import logger_options
from chemsmart.cli.subcommands import subcommand_help, subcommands
from chemsmart.jobs.batch import (
    BatchJob,
    get_nestable_array_children,
    prepare_nestable_batch_jobs,
    resolve_array_cli_args,
    warn_legacy_job_list,
)
from chemsmart.jobs.job import Job
from chemsmart.jobs.runner import JobRunner
from chemsmart.settings.server import (
    NodeBatchPolicy,
    SchedulerArrayPolicy,
    Server,
)
from chemsmart.utils.cli import CtxObjArguments, LazyMyGroup
from chemsmart.utils.logger import create_logger

logger = logging.getLogger(__name__)


@click.group(
    name="sub",
    cls=LazyMyGroup,
    lazy_subcommands=subcommands,
    lazy_help=subcommand_help,
)
@click.pass_context
@click_jobrunner_options(entry_point="sub")
@logger_options
@click.option(
    "-t",
    "--time-hours",
    type=float,
    default=None,
    help="Time limit in hours for the job (e.g., 48.0).",
)
@click.option("-q", "--queue", type=str, help="Queue name for job submission.")
@click.option(
    "-N",
    "--num-nodes",
    type=click.IntRange(min=1),
    default=None,
    help="Run all jobs in one scheduler allocation (SLURM, PBS or LSF) of "
    "this many nodes. -n/-m/-g "
    "then set the resources of each job (-m defaults to the node's memory "
    "in proportion to -n; -g defaults to 0), each node runs as many jobs "
    "at once as they allow, and a job starts as soon as another finishes. "
    "Always runs jobs in parallel; -M does not apply.",
)
@click.option(
    "--test/--no-test",
    default=False,
    help="If true, job will not be submitted; only run and submit "
    "scripts will be written.",
)
@click.option(
    "--print-command/--no-print-command",
    default=False,
    help="Print the generated command.",
)
def sub(
    ctx,
    server,
    num_cores,
    num_gpus,
    mem_gb,
    array_concurrency,
    fake,
    scratch,
    delete_scratch,
    debug,
    stream,
    time_hours,
    queue,
    num_nodes,
    test,
    print_command,
    **kwargs,
):
    """
    Main command for submitting chemsmart jobs to queuing systems.

    This command prepares and submits jobs to cluster schedulers with
    specified resource requirements and queue parameters.
    """
    # Set up logging
    create_logger(debug=debug, stream=stream)
    logger.info("Entering main program")

    # Resolve one shared Server instance for both JobRunner and Submitter.
    server = (
        Server.current() if server is None else Server.from_servername(server)
    )
    if time_hours is not None:
        server.num_hours = time_hours
    if queue is not None:
        server.queue_name = queue
    if num_nodes is not None:
        # The server keeps describing one whole node; -n/-m/-g describe
        # each job packed onto it.
        if mem_gb is None:
            task_cores = num_cores or server.num_cores
            mem_gb = max(1, server.mem_gb * task_cores // server.num_cores)
        if num_gpus is None:
            num_gpus = 0
        if array_concurrency is not None:
            logger.warning(
                "-M/--max-tasks throttles scheduler arrays; it is ignored "
                "with -N/--num-nodes."
            )
    else:
        if num_cores is not None:
            server.kwargs["NUM_CORES"] = num_cores
        if num_gpus is not None:
            server.kwargs["NUM_GPUS"] = num_gpus
        if mem_gb is not None:
            server.kwargs["MEM_GB"] = mem_gb

    jobrunner = JobRunner(
        server=server,
        scratch=scratch,
        delete_scratch=delete_scratch,
        fake=fake,
        no_run_in_parallel=not kwargs.get("run_in_parallel", False),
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
    ctx.obj["num_nodes"] = num_nodes
    # Commands that calculate as they parse must return a job here instead
    ctx.obj["submitting"] = True


@sub.result_callback(replace=True)
@click.pass_context
def process_pipeline(ctx, *args, **kwargs):
    """
    Process the job for submission to queuing system.

    This callback function handles job submission by reconstructing
    command-line arguments and interfacing with the appropriate
    scheduler system.
    """

    def _clean_command_list(commands):
        """
        Remove keywords used in sub.py but not in run.py from a command list.

        Specifically: Some keywords/options (like queue, test, etc.)
        are only relevant to sub.py and not applicable to run.py.
        """
        # Get "sub" command and assert that there is exactly one.
        command = next(
            (
                subcommand
                for subcommand in commands
                if subcommand["name"] == "sub"
            ),
            None,
        )

        if command:
            # Find the keywords that are valid in sub.py
            # but should not be passed to run.py and remove those
            keywords_not_in_run = [
                "time_hours",
                "queue",
                "test",
                "print_command",
                "array_concurrency",
                "num_nodes",
            ]

            # "chemsmart --no-verbose sub" quiets the submission only; the
            # job keeps its log unless --no-stream was given.
            stream = command["kwargs"].get("stream")
            if (
                stream is not None
                and ctx.get_parameter_source("stream")
                == ParameterSource.DEFAULT
            ):
                stream["value"] = True

            for keyword in keywords_not_in_run:
                # Remove keyword if it exists
                command["kwargs"].pop(keyword, None)
            if ctx.obj.get("num_nodes") is not None:
                # Each task must run with its own memory and GPU share,
                # rather than inheriting the whole node's defaults.
                runner = ctx.obj["jobrunner"]
                for key, value in (
                    ("mem_gb", runner.mem_gb),
                    ("num_gpus", runner.num_gpus),
                ):
                    option = command["kwargs"].get(key)
                    if option is not None:
                        option["value"] = value

    def _clean_command(ctx):
        """
        Remove keywords used in sub.py but not in run.py.
        """
        if "subcommand" in ctx.obj:
            _clean_command_list(ctx.obj["subcommand"])
        return ctx

    def _reconstruct_cli_args(ctx, job=None):
        """
        Get cli args that reconstruct the command line.

        Rebuilds the command-line arguments from the context object
        for job submission purposes.
        """
        commands = ctx.obj["subcommand"]
        from chemsmart.jobs.gaussian.fragment import GaussianFragmentJob

        if (
            isinstance(job, GaussianFragmentJob)
            and job.submission_index is not None
        ):
            # A script for one structure must replay only that selection.
            commands = copy.deepcopy(commands)
            gaussian = next(
                command
                for command in commands
                if command["name"] == "gaussian"
            )
            gaussian["kwargs"]["index"]["value"] = str(job.submission_index)
            gaussian["kwargs"]["structure_index"]["value"] = None
        args = CtxObjArguments(commands, entry_point="sub")
        cli_args = args.reconstruct_command_line()[
            1:
        ]  # remove the first element 'sub'

        if kwargs.get("print_command"):
            if isinstance(job, BatchJob) and job.rewrite_cli is not None:
                commands = resolve_array_cli_args(
                    job.jobs, cli_args, job.rewrite_cli
                )
                if commands and isinstance(commands[0], list):
                    for command in commands:
                        print(command)
                else:
                    print(commands)
            else:
                print(cli_args)
        return cli_args

    def _batch_policy():
        """Return how batches run: packed onto -N nodes, or as an array."""
        if ctx.obj.get("num_nodes") is not None:
            return NodeBatchPolicy.from_jobrunner(
                jobrunner, ctx.obj["num_nodes"]
            )
        return SchedulerArrayPolicy.from_jobrunner(jobrunner)

    def _process_node_batch(jobs, cli_args):
        """Submit standalone *jobs* as one -N node batch.

        *cli_args* holds one replay CLI per job.
        """
        if kwargs.get("test"):
            logger.warning('Not submitting as "test" flag specified.')
        jobrunner.server.submit_batch(
            BatchJob(jobs=jobs, label=jobs[0].label, jobrunner=jobrunner),
            policy=_batch_policy(),
            test=kwargs.get("test"),
            cli_args=cli_args,
        )

    def _process_single_job(job):
        if kwargs.get("test"):
            logger.warning('Not submitting as "test" flag specified.')

        cli_args = _reconstruct_cli_args(ctx, job)

        jobrunner.server.submit(
            job=job,
            test=kwargs.get("test"),
            cli_args=cli_args,
        )

    def _invoked_job_token(ctx):
        """Return the engine job-group token of the invoked command."""
        names = [s["name"] for s in ctx.obj["subcommand"]]
        job_token = next(
            (
                names[i + 1]
                for i, name in enumerate(names)
                if name in ("gaussian", "orca") and i + 1 < len(names)
            ),
            None,
        )
        if job_token is None:
            raise ValueError(
                "Could not determine the engine job-group token from the "
                f"invoked commands {names!r}."
            )
        return job_token

    def _process_nestable_array_job(parent_job, children):
        """Submit the nestable *children* of *parent_job* as a scheduler array.

        Each array task re-runs the parent CLI with ``--child-index`` selecting
        one nested child. *children* is the non-empty list already built by
        ``get_nestable_array_children``.
        """
        if kwargs.get("test"):
            logger.warning('Not submitting as "test" flag specified.')

        rewrite_cli = prepare_nestable_batch_jobs(
            children, job_token=_invoked_job_token(ctx)
        )
        # A container for submission only: submit_batch reads its children,
        # label and rewriter, so the engine-neutral base class serves every
        # program.
        batch_label = (
            parent_job.label
            if ctx.obj.get("num_nodes") is not None
            else f"{parent_job.label}_array"
        )
        batch_job = BatchJob(
            jobs=children,
            label=batch_label,
            jobrunner=jobrunner,
            rewrite_cli=rewrite_cli,
        )
        shared_cli_args = _reconstruct_cli_args(ctx, batch_job)
        logger.info(
            "Expanding nestable job %r into array of %s child task(s) "
            "(parallel)",
            parent_job.label,
            len(children),
        )
        # Submit through the configured server so CLI resource overrides
        # (-n/-m/-g/-t/-q) reach the scheduler directives.
        jobrunner.server.submit_batch(
            batch_job,
            policy=_batch_policy(),
            test=kwargs.get("test"),
            cli_args=shared_cli_args,
        )

    def _process_batch_job(batch_job):
        """Submit a top-level BatchJob via ``Server.submit_batch``."""
        if kwargs.get("test"):
            logger.warning('Not submitting as "test" flag specified.')

        shared_cli_args = _reconstruct_cli_args(ctx, batch_job)
        # Submit through the configured server so CLI resource overrides
        # (-n/-m/-g/-t/-q) reach the scheduler directives.
        jobrunner.server.submit_batch(
            batch_job,
            policy=_batch_policy(),
            test=kwargs.get("test"),
            cli_args=shared_cli_args,
        )

    ctx = _clean_command(ctx)
    jobrunner = ctx.obj["jobrunner"]
    job = args[0]

    # Handle list of jobs (legacy path; prefer BatchJob from CLI fan-out)
    if isinstance(job, list):
        if not job:
            logger.debug("Empty job list. Skipping job submission.")
            return
        if not all(isinstance(single_job, Job) for single_job in job):
            raise ValueError("Expected a list of Job instances.")
        warn_legacy_job_list(stacklevel=2)
        logger.info(
            "Processing %s jobs individually (legacy list path; prefer BatchJob)",
            len(job),
        )
        for single_job in job:
            single_job.jobrunner = jobrunner
        if ctx.obj.get("num_nodes") is not None:
            _process_node_batch(
                job,
                [_reconstruct_cli_args(ctx, single_job) for single_job in job],
            )
            return
        for single_job in job:
            _process_single_job(job=single_job)
    elif isinstance(job, BatchJob):
        if not job.jobs:
            raise ValueError(f"BatchJob {job} has no child jobs to submit.")
        job.jobrunner = jobrunner
        _process_batch_job(job)
    else:
        job.jobrunner = jobrunner
        # Default / --no-run-in-parallel: one parent job with nested serial
        # children, so don't build them here. --run-in-parallel or -N: expand
        # nestable parents to parallel tasks, building each child once.
        num_nodes = ctx.obj.get("num_nodes")
        nestable_children = None
        if num_nodes is not None or not jobrunner.no_run_in_parallel:
            nestable_children = get_nestable_array_children(job)
        if nestable_children is not None:
            _process_nestable_array_job(job, nestable_children)
        elif num_nodes is not None:
            _process_node_batch([job], [_reconstruct_cli_args(ctx, job)])
        else:
            _process_single_job(job=job)
