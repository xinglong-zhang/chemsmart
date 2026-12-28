"""Sterimol ``BatchJob`` for running a collection of Sterimol jobs."""

from chemsmart.jobs.batch import BatchJob


class SterimolBatchJob(BatchJob):
    """Batch controller for a collection of Sterimol child jobs."""

    PROGRAM = "Sterimol"
