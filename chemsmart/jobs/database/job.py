from chemsmart.jobs.job import Job


class DatabaseJob(Job):
    """Submission metadata for a CHEMSMART database CLI command."""

    PROGRAM = "database"

    def __init__(self, label, jobrunner):
        super().__init__(
            molecule=None,
            label=label,
            jobrunner=jobrunner,
            skip_completed=False,
        )

    def is_complete(self):
        return False
