#!/usr/bin/env python
"""
Job submission script.

This script provides command-line functionality to submit computational
chemistry jobs to job schedulers or computing clusters, reading job
files from a list and handling batch submissions.
"""

import logging
import os
import shlex
import subprocess

import click

from chemsmart.utils.logger import create_logger

logger = logging.getLogger(__name__)
os.environ["OMP_NUM_THREADS"] = "1"


@click.command()
@click.option(
    "-f",
    "--filename",
    required=True,
    type=str,
    help=".txt file containing the names of files to be submitted.",
)
@click.option(
    "-c",
    "--command",
    type=str,
    required=True,
    default=None,
    help="submission command for all jobs.",
)
def entry_point(filename, command):
    """Script for submitting a list of jobs from a .txt file.
    The .txt file contains the names of the files to be submitted.
    Usage:
    submit_jobs.py -f filename.txt -c "command"
    where "command" is the submission command for all files, e.g.,
    "chemsmart sub gaussian -p test -f file sp" where "file" is the placeholder
    (required) for all filenames in the .txt file.
    """
    create_logger()
    logger.info(f"Reading filenames from {filename}")

    # Read filenames from the input file
    with open(filename, "r", encoding="utf-8") as f:
        filenames = f.readlines()
    # Skip blank lines, which would submit a job without a filename
    filenames = [name.strip() for name in filenames if name.strip()]

    # Submit every job, then report the ones that failed
    failed = []
    for filename in filenames:
        logger.info(f"Submitting job for {filename}")
        cmd = command.replace("file", filename)
        logger.info(f"Command executed: {cmd}")
        try:
            returncode = subprocess.run(shlex.split(cmd)).returncode
        except OSError as e:
            logger.error(f"Cannot run the command for {filename}: {e}")
            failed.append(filename)
            continue
        if returncode != 0:
            logger.error(
                f"Submission of {filename} failed with exit code "
                f"{returncode}."
            )
            failed.append(filename)
            continue
        logger.info(f"Job submitted for {filename}")

    if failed:
        raise click.ClickException(
            f"{len(failed)} of {len(filenames)} jobs were not submitted: "
            f"{', '.join(failed)}"
        )


if __name__ == "__main__":
    entry_point()
