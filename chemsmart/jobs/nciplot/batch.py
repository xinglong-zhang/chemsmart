"""NCIPLOT ``BatchJob`` for running a collection of NCIPLOT jobs."""

from chemsmart.jobs.batch import BatchJob


class NCIPLOTBatchJob(BatchJob):
    """Batch controller for a collection of NCIPLOT child jobs."""

    PROGRAM = "NCIPLOT"
