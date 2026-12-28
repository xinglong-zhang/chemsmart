"""xTB ``BatchJob`` for running a collection of xTB jobs."""

from chemsmart.jobs.batch import BatchJob


class XTBBatchJob(BatchJob):
    """Batch controller for a collection of xTB child jobs."""

    PROGRAM = "xtb"
