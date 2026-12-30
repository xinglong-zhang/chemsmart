import logging
import os
from datetime import datetime
from typing import TYPE_CHECKING, Optional, Type

from chemsmart.jobs.iterate.report import IterateReportFile
from chemsmart.jobs.iterate.settings import (
    DEFAULT_OUTPUT_MODE,
    IterateJobSettings,
    normalize_output_mode,
    resolve_iterate_outputfile,
)
from chemsmart.jobs.job import Job, JobFailedError

if TYPE_CHECKING:
    from chemsmart.jobs.iterate.runner import IterateRunSummary

logger = logging.getLogger(__name__)


class IterateExecutionError(JobFailedError):
    """Raised when an Iterate run completes with a non-zero result."""

    def __init__(self, summary: "IterateRunSummary"):
        self.summary = summary
        if summary.summary_write_error:
            detail = f"report write failed: {summary.summary_write_error}"
        elif summary.error_codes:
            detail = f"error codes: {', '.join(summary.error_codes)}"
        else:
            detail = "see the Iterate run report for details"
        super().__init__(
            f"Iterate terminated with exit code {summary.exit_code} "
            f"({detail})."
        )


class IterateJob(Job):
    """Job for generating molecular structures by attaching substituents.

    Holds configuration from :class:`IterateJobSettings` and delegates
    execution to :class:`IterateJobRunner` through the standard :class:`Job`
    template hooks.
    """

    PROGRAM = "Iterate"
    TYPE = "iterate"

    def __init__(
        self,
        settings=None,
        jobrunner=None,
        nprocs=1,
        timeout=120,
        outputfile=None,
        output_mode=DEFAULT_OUTPUT_MODE,
        command_line=None,
        skip_completed=True,
        local=False,
        scratch_parent_folder=None,
    ):
        """Initialize an Iterate structure-generation job.

        Parameters
        ----------
        settings : IterateJobSettings or None, optional
            Job settings describing skeletons, substituents, algorithm, and
            combination bounds. Defaults to a fresh
            :class:`IterateJobSettings`.
        jobrunner : IterateJobRunner or JobRunner or None, optional
            Runner used to execute the job. Defaults to ``None``.
        nprocs : int, optional
            Number of parallel worker processes for combination execution.
            Defaults to ``1``.
        timeout : float, optional
            Per-combination worker timeout in seconds. Defaults to ``120``.
        outputfile : str or os.PathLike or None, optional
            Target output path or stem. When ``None``, defaults to
            ``<label>.xyz`` in ``merged`` mode or ``<label>.zip`` in ``zip``
            mode.
        output_mode : str, optional
            Output container format (``"merged"`` or ``"zip"``). Defaults to
            ``DEFAULT_OUTPUT_MODE``.
        command_line : str or None, optional
            Reconstructed CLI invocation recorded in the run report.
        skip_completed : bool, optional
            If ``True`` (default), skip execution when a matching completed
            report and output file already exist on disk.
        local : bool, optional
            Whether to force local execution on the base :class:`Job`.
            Defaults to ``False``.
        scratch_parent_folder : str or None, optional
            Optional parent scratch grouping folder passed to :class:`Job`.
        """
        logger.debug("Initializing IterateJob")
        self.settings = (
            settings if settings is not None else IterateJobSettings()
        )
        label = self._build_label(settings=self.settings)

        super().__init__(
            molecule=None,
            label=label,
            jobrunner=jobrunner,
            local=local,
            scratch_parent_folder=scratch_parent_folder,
            skip_completed=skip_completed,
        )

        self.nprocs = nprocs
        self.timeout = timeout
        self.output_mode = normalize_output_mode(output_mode)
        self._outputfile = resolve_iterate_outputfile(
            outputfile, self.output_mode, default_stem=label
        )
        self.command_line = command_line
        self.run_summary: Optional["IterateRunSummary"] = None

    @classmethod
    def settings_class(cls) -> Type[IterateJobSettings]:
        """Return the settings class for iterate jobs."""
        return IterateJobSettings

    @property
    def outputfile(self) -> str:
        """Return the resolved output path (.xyz in merged, .zip in zip)."""
        if os.path.isabs(self._outputfile):
            return self._outputfile
        return os.path.join(self.folder, self._outputfile)

    @property
    def reportfile(self) -> str:
        """Return the absolute path of the Iterate run report."""
        return os.path.join(
            os.path.dirname(self.outputfile), f"{self.label}.out"
        )

    def create_backup_folder_name(self, prefix: str = "bk") -> str:
        """Return a non-existent ``bk.<timestamp>[_N]`` path next to report."""
        report_dir = os.path.dirname(self.reportfile)
        timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
        base_name = f"{prefix}.{timestamp}"
        candidate = os.path.join(report_dir, base_name)
        if not os.path.exists(candidate):
            return candidate

        suffix = 1
        while True:
            disambiguated = os.path.join(report_dir, f"{base_name}_{suffix}")
            if not os.path.exists(disambiguated):
                return disambiguated
            suffix += 1

    @staticmethod
    def _build_label(settings: IterateJobSettings) -> str:
        """Build ``<config_stem>_iterate`` following other CLI jobs."""
        from chemsmart.utils.labels import JobLabel

        return str(
            JobLabel.from_cli(
                label=None,
                append_label=None,
                source=JobLabel.source_name(
                    settings.config_file, default="iterate"
                ),
                subcommand="iterate",
            )
        )

    def _output(self) -> Optional[IterateReportFile]:
        """Return the :class:`IterateReportFile` when present on disk."""
        report = IterateReportFile(self.reportfile)
        if not report.exists:
            return None
        return report

    def _job_is_complete(self) -> bool:
        """Return whether a matching normal report and output exist."""
        try:
            output = self._output()
            if output is None or not output.normal_termination:
                return False

            expected_fingerprint = self.settings.configuration_fingerprint
            if (
                expected_fingerprint is None
                or output.configuration_fingerprint != expected_fingerprint
            ):
                return False

            if output.output_mode != self.output_mode:
                return False

            if (
                output.min_substituted_sites
                != self.settings.min_substituted_sites
            ):
                return False

            if (
                output.max_substituted_sites
                != self.settings.max_substituted_sites
            ):
                return False

            structures_written = output.structures_written
            if structures_written is None:
                return False

            resolved_output = self.outputfile
            if structures_written == 0:
                return not os.path.exists(resolved_output)

            if not os.path.isfile(resolved_output):
                return False
            if not output.output_location:
                return False
            return os.path.basename(
                output.output_location
            ) == os.path.basename(resolved_output)
        except (OSError, TypeError, ValueError) as error:
            logger.debug(f"Could not inspect Iterate completion: {error}")
            return False

    def _run(self, progress_callback=None, **kwargs) -> None:
        """Delegate execution to :class:`IterateJobRunner`."""
        self.run_summary = None
        logger.debug(f"Running IterateJob with {self.nprocs} process(es)")

        if self.jobrunner is not None:
            runner = self.jobrunner
        else:
            from chemsmart.jobs.iterate.runner import IterateJobRunner

            runner = IterateJobRunner()

        summary = runner.run(
            self, progress_callback=progress_callback, **kwargs
        )
        self.run_summary = summary
        if summary.exit_code != 0:
            raise IterateExecutionError(summary)

    def _create_backup_folder_name(self, prefix: str = "bk") -> str:
        """Delegate base :class:`Job` backup-folder hook to public API."""
        return self.create_backup_folder_name(prefix=prefix)

    def _backup_files(self, **kwargs) -> None:
        """Back up the structure output and run report into one folder."""
        folder = self.create_backup_folder_name()
        self.backup_file(self.outputfile, folder=folder, **kwargs)
        self.backup_file(self.reportfile, folder=folder, **kwargs)
