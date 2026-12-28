"""CREST ``BatchJob`` for running a collection of CREST jobs."""

from chemsmart.jobs.batch import BatchJob


class CRESTBatchJob(BatchJob):
    """Batch controller for a collection of CREST child jobs."""

    PROGRAM = "crest"
