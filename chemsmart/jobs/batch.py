"""
Shared batch job infrastructure.

Provides the abstract ``BatchJob`` base class for orchestrating collections
of engine-specific jobs, plus submit-time helpers for scheduler arrays:

- serial local child-job execution with full resources per child
- array-task execution of a single child (scheduler array env)
- fault-tolerant execution with aggregated failures
- ``batch_entry`` attach and per-task CLI rewrite for array runscripts
- nestable single-child invoke via ``--child-index`` / lazy child factories
- ``NestableJobMixin`` shared ``get_array_child_job`` / ``get_array_child_jobs`` API
"""

import hashlib
import json
import logging
import os
import re
import subprocess
import sys
import threading
from concurrent.futures import (
    FIRST_COMPLETED,
    ThreadPoolExecutor,
    as_completed,
    wait,
)
from contextlib import contextmanager
from enum import Enum
from functools import partial
from pathlib import Path
from typing import (
    Any,
    Callable,
    Collection,
    Iterator,
    Mapping,
    Optional,
    Sequence,
    Type,
    TypeVar,
)

from chemsmart.jobs.job import Job

logger = logging.getLogger(__name__)

BatchJobT = TypeVar("BatchJobT", bound="BatchJob")
RewriteCliFn = Callable[
    [Sequence[str], Optional[Mapping[str, Any]]],
    list[str],
]


class BatchExecutionMode(str, Enum):
    """How ``BatchJob.run()`` executes children.

    ``LOCAL_BATCH``
        Run all children in-process (serial policy by default).
    ``ARRAY_TASK``
        Run one child selected by the scheduler array task id.
    """

    LOCAL_BATCH = "local_batch"
    ARRAY_TASK = "array_task"


_ARRAY_TASK_ID_ENV_VARS = (
    "SLURM_ARRAY_TASK_ID",
    "PBS_ARRAYID",
    "LSB_JOBINDEX",
)


def resolve_array_task_id() -> Optional[int]:
    """Return the 1-based scheduler array task id, or ``None`` if unset.

    Checks ``SLURM_ARRAY_TASK_ID``, ``PBS_ARRAYID``, then ``LSB_JOBINDEX``.
    """
    for key in _ARRAY_TASK_ID_ENV_VARS:
        value = os.environ.get(key)
        if value is None or value == "":
            continue
        try:
            return int(value)
        except ValueError as exc:
            raise ValueError(
                f"Invalid {key}={value!r}; expected an integer task id."
            ) from exc
    return None


@contextmanager
def cleared_array_task_env() -> Iterator[None]:
    """Temporarily remove scheduler array task id environment variables.

    Used so nested serial ``BatchJob.run()`` stays in ``local_batch`` mode when
    an outer scheduler array task id is present.
    """
    saved: dict[str, str] = {}
    for key in _ARRAY_TASK_ID_ENV_VARS:
        if key in os.environ:
            saved[key] = os.environ.pop(key)
    try:
        yield
    finally:
        os.environ.update(saved)


def resolve_batch_execution_mode() -> BatchExecutionMode:
    """Return ``ARRAY_TASK`` when a scheduler array task id is set.

    Otherwise return ``LOCAL_BATCH``.
    """
    if resolve_array_task_id() is not None:
        return BatchExecutionMode.ARRAY_TASK
    return BatchExecutionMode.LOCAL_BATCH


class BatchExecutionError(RuntimeError):
    """Raised when one or more child jobs fail in a batch run."""


_LEGACY_JOB_LIST_DEPRECATION = (
    "Returning a bare list of Job instances from CLI is deprecated; "
    "return a BatchJob instead."
)


def warn_legacy_job_list(*, stacklevel: int = 2) -> None:
    """Emit the deprecation warning for bare ``list[Job]`` CLI results."""
    import warnings

    warnings.warn(
        _LEGACY_JOB_LIST_DEPRECATION,
        DeprecationWarning,
        stacklevel=stacklevel,
    )


class NestableJobMixin:
    """Shared array-child API for crest/QRC/dias/traj nestable parents.

    Subclasses set ``child_index`` (1-based, optional) in ``__init__`` and
    implement:

    - ``num_array_children`` — child count without necessarily building them
    - ``get_array_child_job(index)`` — build one 0-based child lazily

    ``get_array_child_jobs`` defaults to mapping those primitives. Override it
    only when a bulk build is cheaper (e.g. DI-AS phase concatenation).
    """

    child_index: Optional[int] = None

    @property
    def num_array_children(self) -> int:
        """Return the number of nestable array children."""
        raise NotImplementedError(
            f"{type(self).__name__} must implement num_array_children"
        )

    def get_array_child_job(self, index: int) -> Job:
        """Build the nestable child at 0-based *index*."""
        raise NotImplementedError(
            f"{type(self).__name__} must implement get_array_child_job"
        )

    def validate_array_child_index(self, index: int) -> int:
        """Validate 0-based *index*; return ``num_array_children``."""
        total = self.num_array_children
        if index < 0 or index >= total:
            raise ValueError(
                f"Array child index {index} out of range for {total} "
                f"child job(s) of {self.label!r}; expected 0..{total - 1}."
            )
        return total

    def get_array_child_jobs(self) -> list[Job]:
        """Return all nestable children for scheduler array submission."""
        return [
            self.get_array_child_job(i) for i in range(self.num_array_children)
        ]


class BatchJob(Job):
    """
    Abstract controller for running a batch of child jobs.

    Orchestration is engine-agnostic. Subclasses set ``PROGRAM`` and hold
    the child job list.

    ``run()`` selects execution mode from the environment:

    - ``array_task`` — one child at the 1-based scheduler array task id,
      with full resources
    - ``local_batch`` — all children serially with full resources

    ``rewrite_cli`` is the optional per-task CLI rewriter used by
    ``chemsmart sub`` when submitting this batch as a scheduler array.
    """

    PROGRAM: Optional[str] = None
    REGISTERABLE: bool = False

    def __init__(
        self,
        jobs: Optional[Sequence[Job]],
        write_outcome_logs: bool = False,
        label: str = "batch_job",
        jobrunner: Any = None,
        rewrite_cli: Optional[RewriteCliFn] = None,
        **kwargs,
    ) -> None:
        super().__init__(
            molecule=None,
            label=label,
            jobrunner=jobrunner,
            **kwargs,
        )
        self.jobs: list[Job] = list(jobs) if jobs is not None else []
        self.write_outcome_logs = bool(write_outcome_logs)
        self.rewrite_cli = rewrite_cli
        self._last_batch_outcomes: list[dict[str, Any]] = []

    def run(self, **kwargs: Any) -> None:
        """Run this batch in ``local_batch`` or ``array_task`` mode."""
        mode = resolve_batch_execution_mode()
        if mode is BatchExecutionMode.ARRAY_TASK:
            self._run_array_task(**kwargs)
            return
        self._run_local_batch(**kwargs)

    def _run_array_task(self, **kwargs: Any) -> None:
        """Run the single child selected by the scheduler array task id.

        ``SLURM_ARRAY_TASK_ID`` / ``PBS_ARRAYID`` / ``LSB_JOBINDEX`` are
        treated as 1-based indexes into ``self.jobs``. Array-task environment
        variables are cleared around ``child.run()`` so nested serial
        ``BatchJob.run()`` stays in ``local_batch`` mode.
        """
        task_id = resolve_array_task_id()
        if task_id is None:
            raise RuntimeError(
                "array_task mode requires SLURM_ARRAY_TASK_ID, "
                "PBS_ARRAYID, or LSB_JOBINDEX."
            )
        total_jobs = len(self.jobs)
        if total_jobs == 0:
            raise ValueError(f"BatchJob {self} has no child jobs to run.")
        child_index = task_id - 1  # use 1-based task id
        if child_index < 0 or child_index >= total_jobs:
            raise ValueError(
                f"Array task id {task_id} out of range for {total_jobs} "
                f"child job(s); expected 1..{total_jobs}."
            )

        child = self.jobs[child_index]

        logger.info(
            "BatchJob %r: execution=%s, task=%s/%s, cores=%s, "
            "mem_gb=%s, child=%s",
            self.label,
            BatchExecutionMode.ARRAY_TASK.value,
            task_id,
            total_jobs,
            *self._runner_resources(),
            child.label,
        )
        with cleared_array_task_env():
            outcome = self._submit_job(child, **kwargs)
        self._finish_batch_run([outcome])

    def _run_local_batch(self, **kwargs: Any) -> None:
        """Run all children serially with full resources per child."""
        total_jobs = len(self.jobs)
        logger.info(
            "BatchJob %r: execution=%s, children=%s, policy=serial, "
            "cores=%s, mem_gb=%s",
            self.label,
            BatchExecutionMode.LOCAL_BATCH.value,
            total_jobs,
            *self._runner_resources(),
        )
        outcomes = [self._submit_job(job, **kwargs) for job in self.jobs]
        self._finish_batch_run(outcomes)

    def _runner_resources(self) -> tuple[Optional[Any], Optional[Any]]:
        """Return ``(num_cores, mem_gb)`` from the batch runner, if set."""
        runner = self.jobrunner
        if runner is None:
            return None, None
        return runner.num_cores, runner.mem_gb

    def _finish_batch_run(
        self,
        outcomes: Sequence[dict[str, Any]],
    ) -> None:
        """Store outcomes, optionally log them, and raise on failures."""
        self._last_batch_outcomes = list(outcomes)
        if self.write_outcome_logs:
            self._write_outcome_logs(outcomes)
        self._raise_if_failures(outcomes)

    def _raise_if_failures(self, outcomes: Sequence[dict[str, Any]]) -> None:
        """Raise ``BatchExecutionError`` summarizing failed outcomes."""
        failures = [item for item in outcomes if not item["success"]]
        if not failures:
            return

        lines = [f"- {item['label']}: {item['error']}" for item in failures]
        summary = f"{len(failures)} of {len(outcomes)} batch job(s) failed"
        raise BatchExecutionError(summary + ":\n" + "\n".join(lines))

    def _submit_job(
        self,
        job: Job,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """Configure a runner copy and execute a single child job."""
        try:
            self._build_jobrunner(job)
            job.run(**kwargs)
            if not job.is_complete():
                msg = "job incomplete after execution"
                logger.error(f"Job {job.label}: {msg}")
                return {
                    "label": job.label,
                    "success": False,
                    "error": msg,
                }
            return {
                "label": job.label,
                "success": True,
                "error": "",
            }
        except Exception as e:
            logger.error(
                f"Job {job.label} failed during batch execution: {e}",
                exc_info=True,
            )
            return {
                "label": job.label,
                "success": False,
                "error": str(e),
            }

    def _build_jobrunner(self, job: Job) -> Any:
        """Propagate the batch runner onto *job* with full resources."""
        return Job._propagate_runner(self.jobrunner, job)

    def _write_outcome_logs(self, outcomes: Sequence[dict[str, Any]]) -> None:
        """Write batch outcomes to success.log and failed.log."""
        success_path = os.path.join(self.folder, "success.log")
        failed_path = os.path.join(self.folder, "failed.log")

        successes = [item for item in outcomes if item["success"]]
        failures = [item for item in outcomes if not item["success"]]

        with open(success_path, "w") as fh:
            for item in successes:
                fh.write(f"{item['label']}\n")

        with open(failed_path, "w") as fh:
            for item in failures:
                error = item["error"] or "unknown error"
                fh.write(f"{item['label']}\t{error}\n")

    def _backup_files(self) -> None:
        pass

    def is_complete(self) -> bool:
        """Return True when all child jobs are complete."""
        if not self.jobs:
            return True
        return all(job.is_complete() for job in self.jobs)


def run_nestable_job(parent: Job, run_local: Callable[[], None]) -> None:
    """Run a nestable parent in single-child or local serial mode.

    Nestable parents (crest/QRC/dias/traj) call this from ``_run``.

    When ``parent.child_index`` is set (1-based, typically from ``--child-index``
    rewritten into array runscripts), only that child runs. Otherwise *run_local*
    runs the full serial nested workflow.

    Selected children are built via ``parent.get_array_child_job`` so siblings
    are not constructed.
    """
    child_index = parent.child_index
    if child_index is not None:
        _run_one_nestable_child(parent, int(child_index))
        return
    run_local()


def run_child_jobs_as_batch(
    *,
    batch_cls: Type[BatchJobT],
    jobs: Sequence[Job],
    parent: Job,
    label_suffix: str = "_batch",
) -> BatchJobT:
    """Run sibling jobs serially through an engine ``BatchJob``.

    Each child uses the parent jobrunner's full ``num_cores`` and ``mem_gb``.
    Returns the completed ``BatchJob`` instance.
    """
    runner = parent.jobrunner
    if runner is not None:
        cores = runner.num_cores
        mem_gb = runner.mem_gb
    else:
        cores = None
        mem_gb = None
    logger.info(
        "Running nested batch of %s child job(s) serially "
        "(full parent resources per child: cores=%s, mem_gb=%s).",
        len(jobs),
        cores,
        mem_gb,
    )
    batch_job = batch_cls(
        jobs=jobs,
        label=f"{parent.label}{label_suffix}",
        jobrunner=parent.jobrunner,
    )
    with cleared_array_task_env():
        batch_job.run()
    return batch_job


def _run_one_nestable_child(parent: Job, child_index: int) -> None:
    """Build and run one nestable child by 1-based *child_index*."""
    total = parent.num_array_children
    if total == 0:
        raise ValueError(
            f"Nestable job {parent.label!r} has no child jobs for array task."
        )
    zero_based = child_index - 1
    if zero_based < 0 or zero_based >= total:
        raise ValueError(
            f"Child index {child_index} out of range for {total} "
            f"nested child job(s) of {parent.label!r}; expected 1..{total}."
        )
    child = parent.get_array_child_job(zero_based)
    child_runner = Job._propagate_runner(parent.jobrunner, child)
    if child_runner is not None:
        cores = child_runner.num_cores
        mem_gb = child_runner.mem_gb
    else:
        cores = None
        mem_gb = None
    logger.info(
        "Nestable job %r: execution=%s, task=%s/%s, cores=%s, "
        "mem_gb=%s, child=%s",
        parent.label,
        BatchExecutionMode.ARRAY_TASK.value,
        child_index,
        total,
        cores,
        mem_gb,
        child.label,
    )
    child.run()
    if not child.is_complete():
        raise BatchExecutionError(
            f"Nestable array child {child.label!r} of {parent.label!r} "
            f"(task {child_index}/{total}) is incomplete after execution."
        )


def get_nestable_array_children(job: Any) -> Optional[list[Job]]:
    """Return nestable children for array submit, or ``None`` if not nestable."""
    try:
        get_children = job.get_array_child_jobs
    except AttributeError:
        return None
    children = list(get_children())
    if not children:
        return None
    return children


def prepare_nestable_batch_jobs(
    jobs: Sequence[Any],
    *,
    job_token: str,
) -> RewriteCliFn:
    """Attach 1-based ``child_index`` entries for nestable array submit.

    Each array task rebuilds the nestable parent and selects one child via
    ``--child-index``. *job_token* is the engine job-group token of the
    nestable command (e.g. ``qrc``/``dias``), used to place the rewritten
    options. Returns the rewriter for ``BatchJob.rewrite_cli``.
    """
    if not jobs:
        raise ValueError("Cannot prepare nestable batch jobs: empty job list.")
    entries = [
        {"child_index": task_id} for task_id, _ in enumerate(jobs, start=1)
    ]
    attach_batch_entries(jobs, entries)
    return make_batch_cli_rewriter(job_token)


# ---------------------------------------------------------------------------
# Submit-time batch_entry / per-task CLI helpers
# ---------------------------------------------------------------------------

_FILENAME_OPTIONS = frozenset({"-f", "--filename"})
_INDEX_OPTIONS = frozenset({"-i", "--index", "--si", "--structure-index"})

_APPEND_LABEL_OPTIONS = frozenset({"-a", "--append-label"})
# Known ``batch_entry`` keys mapped to CLI flags. Nestable-command options
# insert after the job token (``dias``/``qrc``/…).
_BATCH_ENTRY_NESTABLE_OPTION_FIELDS = (("child_index", "--child-index", None),)


def get_job_batch_entry(job: Any) -> Optional[dict[str, Any]]:
    """Return ``job.batch_entry`` when it is a mapping, else ``None``."""
    try:
        entry = job.batch_entry
    except AttributeError:
        return None
    if not isinstance(entry, Mapping):
        return None
    return dict(entry)


def set_job_batch_entry(job: Any, entry: Mapping[str, Any]) -> None:
    """Attach an explicit batch-entry mapping on *job*."""
    job.batch_entry = dict(entry)


def attach_batch_entries(
    jobs: Sequence[Any],
    entries: Sequence[Mapping[str, Any]],
) -> None:
    """Attach one ``batch_entry`` mapping per child job."""
    if len(jobs) != len(entries):
        raise ValueError(
            f"Cannot attach batch entries: {len(jobs)} job(s) vs "
            f"{len(entries)} entr(y/ies)."
        )
    for job, entry in zip(jobs, entries):
        set_job_batch_entry(job, entry)


def prepare_batch_jobs(
    jobs: Sequence[Any],
    molecule_indices: Optional[Sequence[int]],
    *,
    job_token: str,
    filepath: Optional[str] = None,
    options_follow_token: bool = False,
) -> Optional[RewriteCliFn]:
    """Attach per-task entries that narrow shared multi-molecule CLI args.

    Used by homogeneous fan-out (opt/sp/ts/…). Each entry keeps the shared
    ``filepath`` and a single ``molecule_index`` for ``-i`` narrowing. The
    task keeps the user's ``-l``/``-a``, so ``JobLabel.from_cli`` builds
    the same label from them and ``-i <N>``: ``<name>_idx<N>_…``.

    Args:
        jobs: Child jobs of the batch, one per molecule index.
        molecule_indices: 1-based molecule indices of the children.
        job_token: Engine job-group token of the invoked command (e.g.
            ``opt``/``sp``), used to place the rewritten options.
        filepath: Shared input file replayed as ``-f``/``--filename``.
        options_follow_token: Whether ``-f``/``-i``/``-l``/``-a`` belong to
            *job_token* itself and follow it, as for a top-level command such
            as ``nciplot``, rather than to the engine group before it.

    Returns:
        The bound per-task CLI rewriter when entries were attached, else
        ``None``. Callers pass the return value as ``BatchJob.rewrite_cli``.
    """
    if molecule_indices is None or len(jobs) <= 1:
        return None
    if len(jobs) != len(molecule_indices):
        raise ValueError(
            f"Cannot prepare batch jobs: {len(jobs)} job(s) vs "
            f"{len(molecule_indices)} molecule index(es)."
        )
    paired_jobs: list[Any] = []
    entries: list[dict[str, Any]] = []
    for job, index in zip(jobs, molecule_indices):
        entry: dict[str, Any] = {"molecule_index": int(index)}
        if filepath is not None:
            entry["filepath"] = str(filepath)
        paired_jobs.append(job)
        entries.append(entry)
    attach_batch_entries(paired_jobs, entries)
    return make_batch_cli_rewriter(
        job_token, options_follow_token=options_follow_token
    )


# Boolean long flags in reconstructed CLI appear alone (no following value).
# Needed so ``--forces opt`` still treats ``opt`` as the job-group token, while
# ``--label opt`` / ``-l opt`` / ``-a opt`` / ``-r opt`` treat ``opt`` as a value.
_BOOLEAN_LONG_OPTIONS = frozenset(
    {
        "--run-in-parallel",
        "--fake",
        "--debug",
        "--stream",
        "--test",
        "--forces",
        "--remove-solvent",
        "--skip-completed",
        "--scratch",
        "--delete-scratch",
    }
)


def _find_job_token_index(tokens: Sequence[str], job_token: str) -> int:
    """Return the job-group command index, skipping option-value collisions.

    The first bare ``job_token`` wins. A match is skipped when it is the value
    of the preceding option (``-l/-a/-r/--label opt … opt``).
    """
    for idx, token in enumerate(tokens):
        if token != job_token:
            continue
        prev = tokens[idx - 1] if idx else ""
        if prev.startswith("-") and not prev.startswith("--no-"):
            if prev.startswith("--"):
                if prev not in _BOOLEAN_LONG_OPTIONS:
                    continue
            elif prev not in {"-R", "-S"}:
                continue
        return idx
    raise ValueError(
        f"Cannot locate job token {job_token!r} in CLI args {list(tokens)!r}."
    )


def patch_cli_option(
    tokens: list[str],
    *,
    long_opt: Optional[str] = None,
    short_opt: Optional[str] = None,
    value: Optional[str] = None,
    drop: Optional[Collection[str]] = None,
    insert_before: Optional[str] = None,
    insert_after: Optional[str] = None,
    prefer_short: bool = False,
) -> None:
    """Remove, update, or insert one CLI option pair in *tokens*."""
    if drop:
        idx = 0
        drop_names = set(drop)
        while idx < len(tokens):
            if tokens[idx] in drop_names:
                del tokens[idx]
                if idx < len(tokens):
                    del tokens[idx]
                continue
            idx += 1

    if value is None:
        return
    if long_opt is None:
        raise ValueError("long_opt is required when value is set")

    if long_opt in tokens:
        pos = tokens.index(long_opt)
        if pos + 1 < len(tokens):
            tokens[pos + 1] = value
        return
    if short_opt is not None and short_opt in tokens:
        pos = tokens.index(short_opt)
        if pos + 1 < len(tokens):
            tokens[pos + 1] = value
        return

    insert_idx = len(tokens)
    if insert_after is not None:
        insert_idx = _find_job_token_index(tokens, insert_after) + 1
    elif insert_before is not None:
        insert_idx = _find_job_token_index(tokens, insert_before)

    opt = short_opt if prefer_short and short_opt is not None else long_opt
    tokens[insert_idx:insert_idx] = [opt, value]


def _resolve_index_value(batch_entry: Mapping[str, Any]) -> Optional[str]:
    for key in ("index", "molecule_index", "fragment_index"):
        if key in batch_entry and batch_entry[key] is not None:
            return str(batch_entry[key])
    return None


def _apply_batch_entry_to_cli(
    args: list[str],
    batch_entry: Mapping[str, Any],
    *,
    job_token: Optional[str],
) -> None:
    """Map known ``batch_entry`` fields onto shared submit CLI tokens.

    Options go before *job_token*, or at the end of *args* when it is
    ``None`` (*args* then holds only the command's own options).
    """
    filepath = batch_entry.get("filepath")
    if filepath is not None:
        patch_cli_option(
            args,
            long_opt="--filename",
            short_opt="-f",
            value=str(filepath),
            insert_before=job_token,
            prefer_short=any(token in _FILENAME_OPTIONS for token in args),
        )

    index_value = _resolve_index_value(batch_entry)
    if index_value is not None:
        prefer_short = any(token in {"-i", "--si"} for token in args)
        patch_cli_option(
            args,
            long_opt="--index",
            short_opt="-i",
            value=index_value,
            drop=_INDEX_OPTIONS,
            insert_before=job_token,
            prefer_short=prefer_short,
        )

    label = batch_entry.get("label")
    if label is not None:
        # Only the engine-group options: subcommands have their own -a/-l
        # (e.g. ``orca ts -a``).
        job_index = (
            len(args)
            if job_token is None
            else _find_job_token_index(args, job_token)
        )
        group_options = args[:job_index]
        # An entry's own label (e.g. a pKa table row) replaces -l/-a.
        patch_cli_option(
            group_options,
            long_opt="--label",
            short_opt="-l",
            value=str(label),
            drop=_APPEND_LABEL_OPTIONS,
        )
        args[:job_index] = group_options

    # Nestable options insert after the job-group token (``dias``/``qrc``/…).
    for entry_key, long_opt, short_opt in _BATCH_ENTRY_NESTABLE_OPTION_FIELDS:
        if entry_key not in batch_entry or batch_entry[entry_key] is None:
            continue
        patch_cli_option(
            args,
            long_opt=long_opt,
            short_opt=short_opt,
            value=str(batch_entry[entry_key]),
            insert_after=job_token,
        )


def rewrite_batch_cli_args(
    cli_args: Sequence[str],
    batch_entry: Optional[Mapping[str, Any]],
    *,
    job_token: str,
    options_follow_token: bool = False,
) -> list[str]:
    """Rewrite shared submit CLI args from a child ``batch_entry``.

    Applies shared ``batch_entry`` fields (filepath, index, label,
    child_index). Engine-group options are placed before *job_token*, the
    engine job-group token of the invoked command (e.g. ``opt``/``qrc``), and
    nestable options right after it. Domain-specific overlays (e.g. pKa
    charge/multiplicity and ``batch`` → ``submit``) belong in their own
    rewriter that calls this first. With *options_follow_token*, the
    options belong to *job_token* itself (a top-level command such as
    ``nciplot``) and are rewritten after it.

    Raises:
        ValueError: If *job_token* is absent from *cli_args*, which would
            place the rewritten options under the wrong command.
    """
    if not batch_entry:
        return list(cli_args)

    args = list(cli_args)
    if job_token not in args:
        raise ValueError(
            f"Cannot rewrite batch CLI args: job token {job_token!r} is "
            f"not present in {args!r}."
        )
    if options_follow_token:
        start = _find_job_token_index(args, job_token) + 1
        options = args[start:]
        _apply_batch_entry_to_cli(options, batch_entry, job_token=None)
        args[start:] = options
    else:
        _apply_batch_entry_to_cli(args, batch_entry, job_token=job_token)
    return args


def make_batch_cli_rewriter(
    job_token: str, *, options_follow_token: bool = False
) -> RewriteCliFn:
    """Return ``rewrite_batch_cli_args`` bound to *job_token*."""
    return partial(
        rewrite_batch_cli_args,
        job_token=job_token,
        options_follow_token=options_follow_token,
    )


def resolve_array_cli_args(
    jobs: Sequence[Any],
    shared_cli_args: Sequence[str],
    rewrite_cli: Optional[RewriteCliFn] = None,
) -> list[str] | list[list[str]]:
    """Return per-task CLI args when children carry ``batch_entry``.

    Batches without ``batch_entry`` keep a single shared CLI list.
    Batches with ``batch_entry`` require *rewrite_cli* and return one CLI
    list per child for array runscripts.
    """
    entries = [get_job_batch_entry(job) for job in jobs]
    if not any(entry is not None for entry in entries):
        return list(shared_cli_args)
    if rewrite_cli is None:
        raise ValueError(
            "BatchJob children have batch_entry but no "
            "rewrite_cli callback was provided for per-task CLI args."
        )
    return [rewrite_cli(shared_cli_args, entry) for entry in entries]


def _streaming_label(manifest, index):
    from chemsmart.utils.labels import JobLabel

    if "job_label" not in manifest:
        return f"{manifest['base_label']}_idx{index}"
    return str(JobLabel(**manifest["job_label"]).indexed(index))


def _replace_task_structure(
    arguments, filename, label, *, source=None, index=None
):
    """Point one replayed CLI invocation at a prepared XYZ structure."""
    arguments = list(arguments)
    for option in ("-f", "--filename"):
        if option in arguments:
            arguments[arguments.index(option) + 1] = str(filename)
            break
        equals_prefix = f"{option}="
        for position, argument in enumerate(arguments):
            if option.startswith("--") and argument.startswith(equals_prefix):
                arguments[position] = f"{option}={filename}"
                break
    for option in ("-i", "--index", "--si", "--structure-index"):
        if option in arguments:
            position = arguments.index(option)
            del arguments[position : position + 2]
            break
        equals_prefix = f"{option}="
        for position, argument in enumerate(arguments):
            if option.startswith("--") and argument.startswith(equals_prefix):
                del arguments[position]
                break
    if source is not None:
        return [
            "--batch-source",
            source,
            "--batch-index",
            str(index),
            *arguments,
        ]
    return ["--batch-label", label, *arguments]


def iter_batch_structures(manifest):
    """Read sources on the compute node; directory indices apply per file."""
    from chemsmart.io.npz import NPZFile
    from chemsmart.io.xyz.xyzfile import XYZFile

    source_path = Path(manifest["filename"])
    if manifest.get("format") == "directory":
        paths = sorted(
            path
            for path in source_path.iterdir()
            if path.is_file() and path.suffix.lower() in {".xyz", ".npz"}
        )
        if not paths:
            raise ValueError(f"No XYZ or NPZ files in {source_path}")
    else:
        paths = [source_path]
    sequence = 0
    for path in paths:
        try:
            source = (
                XYZFile(str(path))
                if path.suffix.lower() == ".xyz"
                else NPZFile(str(path))
            )
            for index, molecule, error in source.iter_molecule_results(
                manifest["index"]
            ):
                sequence += 1
                yield (
                    (
                        sequence
                        if manifest.get("format") == "directory"
                        else index
                    ),
                    molecule,
                    error,
                )
        except (OSError, ValueError, TypeError, IndexError) as error:
            if manifest.get("format") != "directory":
                raise
            sequence += 1
            yield sequence, None, ValueError(f"{path}: {error}")


def run_streaming_npz_batch(manifest_path):
    """Prepare NPZ or multi-frame XYZ lazily in one SLURM allocation."""
    manifest_path = Path(manifest_path)
    manifest = json.loads(manifest_path.read_text())
    _batch_capacity(manifest)
    queue_capacity = int(manifest.get("queue_capacity", 100))
    if queue_capacity <= 0:
        raise ValueError("queue capacity must be a positive integer.")
    active_nodes = min(manifest["num_nodes"], queue_capacity)
    chunk_size = max(1, queue_capacity // active_nodes)
    prefix = manifest_path.with_suffix("")
    input_dir = prefix.parent / f"{prefix.name}_inputs"
    input_dir.mkdir(exist_ok=True)
    status_file = Path(f"{prefix}.status.jsonl")
    report_file = Path(f"{prefix}.report.json")
    # Bind each success to the replay arguments and the actual input geometry.
    request = hashlib.sha256()
    for key in (
        "filename",
        "format",
        "base_label",
        "job_label",
        "task_arguments",
    ):
        request.update(json.dumps(manifest.get(key), sort_keys=True).encode())
    force = any(
        option in ("-R", "--no-skip-completed")
        for option in manifest.get("task_arguments", ())
    )
    previous = {}
    if status_file.exists():
        for line in status_file.read_text().splitlines():
            try:
                item = json.loads(line)
            except json.JSONDecodeError:
                continue
            if isinstance(item, dict) and "index" in item:
                previous[item["index"]] = (
                    item.get("fingerprint")
                    if item.get("status") == "successful"
                    else None
                )
    fingerprints = {}
    status_lock = threading.Lock()

    def record(index, label, status, **details):
        if status == "successful":
            details["fingerprint"] = fingerprints.pop(index)
        elif status == "failed":
            fingerprints.pop(index, None)
        _append_status(
            status_file,
            {"index": index, "label": label, "status": status, **details},
            status_lock,
        )

    def run_chunk(number, entries):
        result_path = Path(f"{prefix}.chunk_{number:05d}.json")
        result_path.unlink(missing_ok=True)
        step_error = Path(f"{prefix}.chunk_{number:05d}.err")
        command = [
            "srun",
            "--exclusive",
            "--nodes=1",
            "--ntasks=1",
            f"--cpus-per-task={manifest['cores_per_node']}",
            f"--mem={manifest['memory_per_node_gb']}G",
        ]
        if manifest.get("gpus_per_node", 0):
            command.append(f"--gres=gpu:{manifest['gpus_per_node']}")
        command.extend(
            [
                sys.executable,
                "-c",
                "import sys; from chemsmart.jobs.batch import run_streaming_chunk; "
                "raise SystemExit(run_streaming_chunk(*sys.argv[1:]))",
                str(manifest_path),
                json.dumps(entries),
                str(result_path),
            ]
        )
        try:
            with step_error.open("w") as stderr:
                result = subprocess.run(command, stderr=stderr, check=False)
            if result.returncode != 0 or not result_path.exists():
                raise RuntimeError(f"Slurm step failed; see {step_error}")
            return json.loads(result_path.read_text())
        except Exception as error:
            logger.error("Streaming batch stopped: %s", error)
            return None

    failed = 0
    successful = 0
    total = 0
    pending = {}
    stopped = False
    chunk = []
    chunk_number = 0
    with ThreadPoolExecutor(max_workers=active_nodes) as executor:
        for index, molecule, error in iter_batch_structures(manifest):
            total += 1
            label = _streaming_label(manifest, index)
            if error is not None:
                record(index, label, "failed", error=str(error))
                failed += 1
                continue
            digest = request.copy()
            digest.update(str(molecule.symbols).encode())
            digest.update(molecule.positions.tobytes())
            fingerprint = digest.hexdigest()
            if not force and previous.get(index) == fingerprint:
                successful += 1
                continue
            fingerprints[index] = fingerprint
            while len(pending) >= active_nodes:
                done, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in done:
                    pending.pop(future)
                    results = future.result()
                    if results is None:
                        stopped = True
                        break
                    for item in results:
                        record(
                            item.pop("index"),
                            item.pop("label"),
                            item.pop("status"),
                            **item,
                        )
                        failed += item.get("returncode", 0) != 0
                        successful += item.get("returncode", 0) == 0
                if stopped:
                    break
            if stopped:
                break
            xyz_path = input_dir / f"structure_{index:06d}.xyz"
            molecule.write_xyz(str(xyz_path), mode="w")
            record(index, label, "pending")
            chunk.append([index, str(xyz_path), index in previous])
            if len(chunk) < chunk_size:
                continue
            chunk_number += 1
            pending[executor.submit(run_chunk, chunk_number, chunk)] = chunk
            chunk = []
        if chunk and not stopped:
            chunk_number += 1
            pending[executor.submit(run_chunk, chunk_number, chunk)] = chunk
        for future in as_completed(pending):
            results = future.result()
            if results is None:
                stopped = True
                continue
            for item in results:
                record(
                    item.pop("index"),
                    item.pop("label"),
                    item.pop("status"),
                    **item,
                )
                failed += item.get("returncode", 0) != 0
                successful += item.get("returncode", 0) == 0

    try:
        input_dir.rmdir()
    except OSError:
        pass
    unfinished = total - successful - failed
    report = {
        "successful": successful,
        "failed": failed,
        "unfinished": unfinished,
        "total": total,
        "status_file": str(status_file),
    }
    if stopped:
        report["stopped"] = "Slurm step failed; see chunk error log"
    temporary_report = Path(f"{report_file}.tmp")
    temporary_report.write_text(json.dumps(report, indent=2) + "\n")
    os.replace(temporary_report, report_file)
    print(
        "Streaming NPZ batch complete: "
        f"successful={successful}, failed={failed}, stopped={stopped}"
    )
    return int(failed > 0 or stopped)


def run_streaming_chunk(manifest_path, entries_json, result_path):
    """Compute prepared structures locally within a single Slurm step."""
    manifest = json.loads(Path(manifest_path).read_text())
    entries = json.loads(entries_json)
    workers = _batch_capacity(manifest) // manifest["num_nodes"]
    prefix = Path(manifest_path).with_suffix("")

    def run_one(entry):
        index, filename = entry[:2]
        retry = len(entry) > 2 and entry[2]
        label = _streaming_label(manifest, index)
        stdout_path = Path(f"{prefix}_{index:06d}.out")
        stderr_path = Path(f"{prefix}_{index:06d}.err")
        args = _replace_task_structure(
            manifest["task_arguments"],
            filename,
            label,
            source=manifest["filename"] if "job_label" in manifest else None,
            index=index,
        )
        environment = os.environ.copy()
        environment["OMP_NUM_THREADS"] = str(manifest["task_cores"])
        label_path = Path(filename).with_suffix(".label")
        label_path.unlink(missing_ok=True)
        environment["CHEMSMART_BATCH_LABEL_FILE"] = str(label_path.resolve())
        environment.pop("CHEMSMART_BATCH_RETRY", None)
        if retry:
            environment["CHEMSMART_BATCH_RETRY"] = "1"
        try:
            with (
                stdout_path.open("w") as stdout,
                stderr_path.open("w") as stderr,
            ):
                result = subprocess.run(
                    [
                        sys.executable,
                        "-c",
                        "import sys; from chemsmart.cli.run import run; run(sys.argv[1:])",
                        *args,
                    ],
                    stdout=stdout,
                    stderr=stderr,
                    env=environment,
                    check=False,
                )
            returncode = result.returncode
            details = {}
        except Exception as error:
            returncode = 1
            details = {"error": str(error)}
        finally:
            Path(filename).unlink(missing_ok=True)
            if label_path.exists():
                label = label_path.read_text()
                label_path.unlink()
        return {
            "index": index,
            "label": label,
            "status": "successful" if returncode == 0 else "failed",
            "returncode": returncode,
            "stdout": str(stdout_path),
            "stderr": str(stderr_path),
            **details,
        }

    with ThreadPoolExecutor(max_workers=workers) as executor:
        records = list(executor.map(run_one, entries))
    output = Path(result_path)
    temporary = output.with_suffix(output.suffix + ".tmp")
    temporary.write_text(json.dumps(records))
    os.replace(temporary, output)
    return 0


def _append_status(status_file, record, lock):
    with lock, open(status_file, "a") as stream:
        stream.write(json.dumps(record) + "\n")
        stream.flush()


def _safe_label(label):
    from chemsmart.utils.repattern import unsafe_filename_chars_pattern

    label = re.sub(unsafe_filename_chars_pattern, "_", str(label or "task"))
    return label[:100] or "task"


def _batch_capacity(manifest):
    nodes = manifest["num_nodes"]
    cores_per_node = manifest["cores_per_node"]
    memory_per_node = manifest["memory_per_node_gb"]
    gpus_per_node = manifest.get("gpus_per_node", 0)
    task_cores = manifest["task_cores"]
    task_memory = manifest["task_memory_gb"]
    task_gpus = manifest.get("task_gpus", 0)

    values = {
        "node count": nodes,
        "cores per node": cores_per_node,
        "memory per node": memory_per_node,
        "task core count": task_cores,
        "task memory": task_memory,
    }
    if task_gpus:
        values["task GPU count"] = task_gpus
    for name, value in values.items():
        if not isinstance(value, int) or value <= 0:
            raise ValueError(f"{name} must be a positive integer.")
    if task_cores > cores_per_node:
        raise ValueError("A subtask cannot request more cores than one node.")
    if task_memory > memory_per_node:
        raise ValueError("A subtask cannot request more memory than one node.")
    if task_gpus > gpus_per_node:
        raise ValueError("A subtask cannot request more GPUs than one node.")

    per_node = min(
        cores_per_node // task_cores,
        memory_per_node // task_memory,
    )
    if task_gpus:
        per_node = min(per_node, gpus_per_node // task_gpus)
    return nodes * per_node


def run_slurm_batch(manifest_path):
    """Run many manifest tasks inside a bounded number of Slurm steps."""
    manifest_path = Path(manifest_path)
    with manifest_path.open() as stream:
        manifest = json.load(stream)

    tasks = manifest["tasks"]
    if not tasks:
        print("Batch complete: successful=0, failed=0, unfinished=0")
        return 0

    _batch_capacity(manifest)
    prefix = manifest_path.with_suffix("")
    status_file = Path(f"{prefix}.status.jsonl")
    report_file = Path(f"{prefix}.report.json")
    status_lock = threading.Lock()

    # Keep successful work when the same batch is submitted again.  The status
    # journal is more current than the final report after an interrupted run.
    latest = {}
    if status_file.exists():
        with status_file.open() as stream:
            for line in stream:
                try:
                    record = json.loads(line)
                except json.JSONDecodeError:
                    continue
                latest[record["index"]] = record

    def update_status(index, task, status, **details):
        record = {
            "index": index,
            "label": task["label"],
            "status": status,
            **details,
        }
        _append_status(status_file, record, status_lock)

    todo = []
    for index, task in enumerate(tasks, start=1):
        label = _safe_label(task["label"])
        task["stdout"] = str(
            prefix.parent / f"{prefix.name}_{index:05d}_{label}.out"
        )
        task["stderr"] = str(
            prefix.parent / f"{prefix.name}_{index:05d}_{label}.err"
        )
        if latest.get(index, {}).get("status") == "successful":
            continue
        update_status(index, task, "pending")
        todo.append(index)

    # Each step owns one whole node and executes up to 128 molecules before
    # exiting, reducing the number of steps far below the molecule count.
    chunks = [todo[i : i + 128] for i in range(0, len(todo), 128)]

    def run_chunk(number, indices):
        result_path = Path(f"{prefix}.chunk_{number:05d}.json")
        result_path.unlink(missing_ok=True)
        step_error = Path(f"{prefix}.chunk_{number:05d}.err")
        command = [
            "srun",
            "--exclusive",
            "--nodes=1",
            "--ntasks=1",
            f"--cpus-per-task={manifest['cores_per_node']}",
            f"--mem={manifest['memory_per_node_gb']}G",
        ]
        if manifest.get("gpus_per_node", 0):
            command.append(f"--gres=gpu:{manifest['gpus_per_node']}")
        command.extend(
            [
                sys.executable,
                "-c",
                "import sys; from chemsmart.jobs.batch import run_batch_chunk; "
                "raise SystemExit(run_batch_chunk(*sys.argv[1:]))",
                str(manifest_path),
                json.dumps(indices),
                str(result_path),
            ]
        )
        try:
            with step_error.open("w") as stderr:
                result = subprocess.run(command, check=False, stderr=stderr)
            if result.returncode != 0 or not result_path.exists():
                raise RuntimeError(
                    f"Slurm step failed for chunk {number}; see {step_error}"
                )
            return json.loads(result_path.read_text())
        except Exception as error:
            logger.error("Batch execution stopped: %s", error)
            return None

    stopped = False
    with ThreadPoolExecutor(max_workers=manifest["num_nodes"]) as executor:
        pending = {}
        chunk_iterator = iter(enumerate(chunks, start=1))
        for _ in range(min(manifest["num_nodes"], len(chunks))):
            number, indices = next(chunk_iterator)
            pending[executor.submit(run_chunk, number, indices)] = indices
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                indices = pending.pop(future)
                records = future.result()
                if records is None:
                    stopped = True
                    continue
                for record in records:
                    _append_status(status_file, record, status_lock)
                if not stopped:
                    next_chunk = next(chunk_iterator, None)
                    if next_chunk is not None:
                        number, next_indices = next_chunk
                        pending[
                            executor.submit(run_chunk, number, next_indices)
                        ] = next_indices

    latest = {}
    with status_file.open() as stream:
        for line in stream:
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            latest[record["index"]] = record

    records = [latest[index] for index in range(1, len(tasks) + 1)]
    successful = sum(r["status"] == "successful" for r in records)
    failed = sum(r["status"] == "failed" for r in records)
    unfinished = len(tasks) - successful - failed
    report = {
        "successful": successful,
        "failed": failed,
        "unfinished": unfinished,
        "tasks": records,
    }
    temporary_report = Path(f"{report_file}.tmp")
    temporary_report.write_text(json.dumps(report, indent=2) + "\n")
    os.replace(temporary_report, report_file)
    print(
        "Batch complete: "
        f"successful={successful}, failed={failed}, unfinished={unfinished}"
    )
    logger.info(
        "Batch complete: successful=%s, failed=%s, unfinished=%s",
        successful,
        failed,
        unfinished,
    )
    return int(failed > 0 or unfinished > 0)


def run_batch_chunk(manifest_path, indices_json, result_path):
    """Run a group of molecules locally within one allocated Slurm node."""
    manifest = json.loads(Path(manifest_path).read_text())
    indices = json.loads(indices_json)
    tasks = manifest["tasks"]
    workers = _batch_capacity(manifest) // manifest["num_nodes"]
    prefix = Path(manifest_path).with_suffix("")

    def run_one(index):
        task = tasks[index - 1]
        label = _safe_label(task["label"])
        stdout_path = prefix.parent / f"{prefix.name}_{index:05d}_{label}.out"
        stderr_path = prefix.parent / f"{prefix.name}_{index:05d}_{label}.err"
        details = {}
        try:
            with (
                stdout_path.open("w") as stdout,
                stderr_path.open("w") as stderr,
            ):
                result = subprocess.run(
                    [sys.executable, task["runscript"]],
                    check=False,
                    stdout=stdout,
                    stderr=stderr,
                )
            status = "successful" if result.returncode == 0 else "failed"
            if result.returncode:
                details["error"] = (
                    f"Task exited with status {result.returncode}"
                )
        except Exception as error:
            status = "failed"
            details["error"] = str(error)
        return {
            "index": index,
            "label": task["label"],
            "status": status,
            "stdout": str(stdout_path),
            "stderr": str(stderr_path),
            **details,
        }

    with ThreadPoolExecutor(max_workers=workers) as executor:
        records = list(executor.map(run_one, indices))
    output = Path(result_path)
    temporary = output.with_suffix(output.suffix + ".tmp")
    temporary.write_text(json.dumps(records))
    os.replace(temporary, output)
    return 0
