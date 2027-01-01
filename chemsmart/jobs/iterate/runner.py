from __future__ import annotations

import logging
import multiprocessing
import os
import sys
import time
import uuid
from collections import deque
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass, field
from datetime import datetime
from itertools import product
from multiprocessing.connection import Connection, wait
from typing import TYPE_CHECKING, Optional

from chemsmart.jobs.iterate.output import IterateOutputWriter
from chemsmart.jobs.iterate.report import (
    ERROR_CODE_INTERNAL,
    ERROR_CODE_INTERRUPTED,
    STAGE_ALGORITHM,
    STAGE_PREPROCESSING,
    STAGE_WRITE,
    STATUS_FAILED,
    STATUS_SUCCESS,
    STATUS_TIMED_OUT,
    STATUS_WRITE_FAILED,
    CombinationResult,
    IterateReport,
    summarize_results,
    write_report_atomically,
)
from chemsmart.jobs.iterate.settings import (
    IterateAlgorithmConfig,
    compute_implicit_group_map,
    get_algorithm_spec,
    resolve_algorithm_config,
)
from chemsmart.jobs.runner import JobRunner
from chemsmart.utils.iterate import normalize_atom_index, normalize_index_list

if TYPE_CHECKING:
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.analyzer import (
        IterateAnalyzer,
        SubstituentAssignment,
    )
    from chemsmart.jobs.iterate.job import IterateJob

logger = logging.getLogger(__name__)

# Default timeout for each combination worker (in seconds)
DEFAULT_WORKER_TIMEOUT = 120  # 2 minutes

# Periodic recycling limits the lifetime of native RDKit/SciPy state without
# paying process-startup cost for every combination.
DEFAULT_TASKS_PER_WORKER = 100


def _silence_rdkit_warnings() -> None:
    """Suppress RDKit's benign C++ warnings in the calling (worker) process.

    ETKDG embedding and force-field typing emit noisy ``rdApp.warning``
    messages (e.g. "explicit Hs", "UFFTYPER ...") that do not affect the run
    outcome. Only warnings are disabled -- errors and Python exceptions are
    untouched and no computation parameters change.
    """
    try:
        from rdkit import RDLogger

        RDLogger.DisableLog("rdApp.warning")
    except Exception:
        pass


@contextmanager
def _silence_iterate_worker_logging():
    """Keep Iterate worker logs out of the parent process terminal.

    Worker outcomes are returned as :class:`CombinationResult` objects and
    rendered in the run report, so worker processes do not need to write
    directly to the CLI terminal.  Installing a temporary ``NullHandler`` on
    the package logger also catches messages emitted by preprocessors and
    analyzers in ``chemsmart.jobs.iterate.iterate``.  The original logger
    state is restored for direct in-process calls made by tests or API users.
    """
    namespace_logger = logging.getLogger("chemsmart.jobs.iterate")
    original_handlers = list(namespace_logger.handlers)
    original_propagate = namespace_logger.propagate

    namespace_logger.handlers = [logging.NullHandler()]
    namespace_logger.propagate = False
    try:
        yield
    finally:
        namespace_logger.handlers = original_handlers
        namespace_logger.propagate = original_propagate


@dataclass
class IterateRunSummary:
    """Outcome of an iterate run.

    Attributes
    ----------
    total : int
        Number of combinations processed.
    succeeded : int
        Number of combinations that generated a structure (whether or not it
        was subsequently written).
    failed : int
        Number of combinations that failed (excluding timeouts).
    timed_out : int
        Number of combinations killed by the worker timeout.
    write_failed : int
        Number of generated structures that could not be written.
    structures_written : int
        Number of structures actually written to disk.
    input_error_count : int
        Number of declared input files that failed to load.
    error_codes : list[str]
        Gaussian-style error codes that apply to the run (empty on a normal
        termination). Several may be present at once.
    output_paths : list[str]
        Paths of the files actually written.
    summary_path : str or None
        Path of the run report, or ``None`` if it could not be written.
    summary_write_error : str or None
        Error message if the report failed to write.
    exit_code : int
        0 for a completely clean run, 1 for any error, 130 for a user
        interrupt.
    """

    total: int = 0
    succeeded: int = 0
    failed: int = 0
    timed_out: int = 0
    write_failed: int = 0
    structures_written: int = 0
    input_error_count: int = 0
    error_codes: list = field(default_factory=list)
    output_paths: list = field(default_factory=list)
    summary_path: Optional[str] = None
    summary_write_error: Optional[str] = None
    exit_code: int = 0


@dataclass
class IterateMoleculePool:
    """Shared pool of unique Molecule objects for iterate combinations.

    Avoids duplicating Molecule objects across combinations. Each combination
    references molecules by index; actual copies are made only at worker
    dispatch time.

    Attributes
    ----------
    skeletons : list[Molecule]
        Pool of unique skeleton molecules.
    substituents : list[Molecule]
        Pool of unique substituent molecules.
    substituent_cleanup : dict[int, dict]
        Cleanup options keyed by substituent pool index, shared with workers.
    """

    skeletons: list[Molecule] = field(default_factory=list)
    substituents: list[Molecule] = field(default_factory=list)
    substituent_cleanup: dict[int, dict] = field(default_factory=dict)


@dataclass
class IterateAssignment:
    """One substituent assignment at one skeleton position.

    Substituents are referenced by index into IterateMoleculePool.substituents.
    Actual Molecule copies are created only at worker dispatch time.

    Attributes
    ----------
    substituent_idx : int
        Index into IterateMoleculePool.substituents.
    substituent_label : str
        Human-readable label for the substituent (e.g. "methyl").
    substituent_link_index : int
        1-based atom index on the substituent that bonds to the skeleton.
    skeleton_link_index : int
        1-based atom index on the **original** skeleton where this
        substituent will be attached.
    """

    substituent_idx: int
    substituent_label: str
    substituent_link_index: int  # 1-based
    skeleton_link_index: int  # 1-based, on original skeleton


@dataclass
class IterateCombination:
    """A combination of one skeleton with one or more substituent assignments.

    Molecules are stored in a shared IterateMoleculePool and referenced
    by index. Actual Molecule copies are created only at worker dispatch
    time.

    Each combination has one or more assignments — attaching a substituent
    at a link position. Multi-assignment combinations can come from one
    slot/group with several positions, or from global-mode expansion across
    multiple explicit slots.

    Attributes
    ----------
    skeleton_idx : int
        Index into IterateMoleculePool.skeletons.
    skeleton_label : str
        Human-readable label for the skeleton.
    skeleton_indices : list[int] or None
        1-based atom indices defining the skeleton core. None means all
        atoms are skeleton atoms.
    assignments : list[IterateAssignment]
        One or more assignments for the skeleton sites occupied by this
        combination.
    algorithm_config : IterateAlgorithmConfig
        Resolved algorithm configuration (name + options) used to build the
        per-combination analyzer (Joint Lagrange or ETKDG).
    """

    skeleton_idx: int
    skeleton_label: str
    skeleton_indices: Optional[list[int]]  # 1-based, or None
    assignments: list[IterateAssignment] = field(default_factory=list)
    algorithm_config: IterateAlgorithmConfig = field(
        default_factory=resolve_algorithm_config
    )

    @property
    def label(self) -> str:
        """Generate a unique label for this combination.

        Format: {skeleton}_{link1}{sub1}_{link2}{sub2}_...
        Examples:
            Single:  benzene_5methyl
            Multi:   benzene_5methyl_8ethyl
        """
        parts = [self.skeleton_label]
        for a in sorted(self.assignments, key=lambda x: x.skeleton_link_index):
            parts.append(f"{a.skeleton_link_index}{a.substituent_label}")
        return "_".join(parts)


def build_analyzer(
    algorithm_config: IterateAlgorithmConfig,
    skeleton: Molecule,
    substituents: list["SubstituentAssignment"],
) -> "IterateAnalyzer":
    """Build the analyzer for a combination's algorithm via the registry.

    Dispatch is driven by the algorithm registry (:mod:`settings`): the
    resolved :class:`AlgorithmSpec` supplies the builder, so this function
    stays algorithm-agnostic. Every registered algorithm accepts one or more
    substituent assignments and joins the skeleton and all substituents into
    one molecule, producing the combined structure in a single ``run()``.

    Parameters
    ----------
    algorithm_config : IterateAlgorithmConfig
        Resolved algorithm configuration (canonical name + validated options).
    skeleton : Molecule
        Batch-preprocessed skeleton shared by every attachment.
    substituents : list of SubstituentAssignment
        One ``(substituent, skeleton_link_index, substituent_link_index)``
        tuple per attachment (1-based link indices).

    Returns
    -------
    IterateAnalyzer
        An analyzer exposing a ``run() -> Molecule | None`` method.
    """
    spec = get_algorithm_spec(algorithm_config.name)
    return spec.analyzer_builder(
        algorithm_config.options,
        skeleton,
        substituents,
    )


def _run_combination_task(
    combination: IterateCombination,
    pool: IterateMoleculePool,
    number: int,
) -> CombinationResult:
    """Execute one combination and return a :class:`CombinationResult`.

    The skeleton and all assigned substituents are joined into one molecule
    and optimized together (e.g. ETKDG embeds the whole assembly once), so
    explicit connection bonds are preserved and no intermediate ``Molecule``
    round-trip fragments the topology. The failure stage
    (``PREPROCESSING`` / ``ALGORITHM``) and a concise error reason are
    recorded; full tracebacks go to the debug log only.

    Parameters
    ----------
    combination : IterateCombination
        The combination to process (lightweight, references pool by index).
    pool : IterateMoleculePool
        Shared molecule pool; molecules are copied here at execution time.
    number : int
        Stable 1-based combination number for the report.

    Returns
    -------
    CombinationResult
        Structured result carrying status, timing and failure details.
    """
    label = combination.label
    start = time.perf_counter()
    stage = STAGE_PREPROCESSING

    try:
        from chemsmart.jobs.iterate.iterate import (
            SkeletonPreprocessor,
            SubstituentPreprocessor,
        )

        # Copy skeleton from pool.
        skeleton = pool.skeletons[combination.skeleton_idx].copy()

        # Batch preprocess: remove old groups at every link position in one
        # pass so the atom indices remap only once.
        all_link_indices = [
            a.skeleton_link_index for a in combination.assignments
        ]
        skeleton_preprocessor = SkeletonPreprocessor(
            molecule=skeleton,
            link_indices=all_link_indices,
            skeleton_indices=combination.skeleton_indices,
        )
        processed_skeleton, index_map = skeleton_preprocessor.run()

        # Preprocess every substituent, mapping each link index onto the
        # preprocessed skeleton. Descending link_index keeps the attachment
        # order deterministic.
        substituents = []
        for assignment in sorted(
            combination.assignments,
            key=lambda a: a.skeleton_link_index,
            reverse=True,
        ):
            substituent = pool.substituents[assignment.substituent_idx].copy()
            sub_prep = SubstituentPreprocessor(
                molecule=substituent,
                link_index=assignment.substituent_link_index,
                label=assignment.substituent_label,
                **pool.substituent_cleanup.get(assignment.substituent_idx, {}),
            )
            processed_sub, sub_index_map = sub_prep.run()
            substituents.append(
                (
                    processed_sub,
                    index_map[assignment.skeleton_link_index],
                    sub_index_map[assignment.substituent_link_index],
                )
            )

        # Build the combined structure in a single run.
        stage = STAGE_ALGORITHM
        analyzer = build_analyzer(
            combination.algorithm_config, processed_skeleton, substituents
        )
        result = analyzer.run()
        duration = time.perf_counter() - start

        if result is None:
            logger.debug(f"Failed to generate molecule for {label}")
            return CombinationResult(
                combination_number=number,
                label=label,
                execution_status=STATUS_FAILED,
                duration_seconds=duration,
                failure_stage=STAGE_ALGORITHM,
                error_type="NoSolution",
                error_message="Algorithm produced no structure.",
            )

        logger.debug(f"Generated molecule for {label}")
        return CombinationResult(
            combination_number=number,
            label=label,
            execution_status=STATUS_SUCCESS,
            molecule=result,
            duration_seconds=duration,
            **analyzer.quality_details,
        )

    except Exception as e:
        duration = time.perf_counter() - start
        logger.debug(f"Error in task for {label} during {stage}: {e}")
        logger.debug("Traceback for %s", label, exc_info=True)
        return CombinationResult(
            combination_number=number,
            label=label,
            execution_status=STATUS_FAILED,
            duration_seconds=duration,
            failure_stage=stage,
            error_type=type(e).__name__,
            error_message=str(e),
        )


def _run_combination_worker_loop(
    pool: IterateMoleculePool,
    connection: Connection,
    generation: int,
    show_worker_logs: bool = False,
    max_tasks: int = DEFAULT_TASKS_PER_WORKER,
) -> None:
    """Receive and execute several combinations on one worker connection.

    Parameters
    ----------
    pool : IterateMoleculePool
        Molecule pool copied into this worker once at process startup.
    connection : multiprocessing.connection.Connection
        This worker's private duplex connection to the parent.
    generation : int
        Monotonically increasing worker-slot generation.
    show_worker_logs : bool
        Keep worker and RDKit diagnostic output visible in debug mode.
    max_tasks : int
        Number of completed tasks after which the worker exits normally.
    """
    if show_worker_logs:
        logging_context = nullcontext()
    else:
        _silence_rdkit_warnings()
        logging_context = _silence_iterate_worker_logging()

    with logging_context:
        try:
            completed = 0
            while completed < max_tasks:
                message = connection.recv()
                command = message[0]
                if command == "stop":
                    break
                if command != "task":
                    raise ValueError(f"Unknown worker command: {command!r}")

                _, message_generation, task_id, number, combination = message
                if message_generation != generation:
                    continue

                result = _run_combination_task(combination, pool, number)
                connection.send(("result", generation, task_id, result))
                completed += 1
        except (EOFError, BrokenPipeError, ConnectionResetError):
            pass
        except Exception:
            logger.debug("Iterate worker loop crashed", exc_info=True)
        finally:
            connection.close()


@dataclass
class _WorkerSlot:
    """Parent-side state for one persistent worker slot."""

    slot_id: int
    generation: int
    process: multiprocessing.Process
    connection: Connection
    completed_tasks: int = 0
    current_task_id: Optional[int] = None
    current_combination: Optional[IterateCombination] = None
    started_at: Optional[float] = None


def _start_worker_slot(
    slot_id: int,
    generation: int,
    pool: IterateMoleculePool,
    show_worker_logs: bool,
    max_tasks: int,
) -> _WorkerSlot:
    """Start one persistent worker with an independent duplex pipe."""
    parent_connection, worker_connection = multiprocessing.Pipe(duplex=True)
    process = multiprocessing.Process(
        target=_run_combination_worker_loop,
        args=(
            pool,
            worker_connection,
            generation,
            show_worker_logs,
            max_tasks,
        ),
        daemon=True,
    )
    try:
        process.start()
    except Exception:
        parent_connection.close()
        worker_connection.close()
        raise
    worker_connection.close()
    return _WorkerSlot(
        slot_id=slot_id,
        generation=generation,
        process=process,
        connection=parent_connection,
    )


def _close_worker_slot(slot: _WorkerSlot, graceful: bool = False) -> None:
    """Close a worker, escalating from graceful stop to terminate/kill."""
    process = slot.process
    if graceful and process.is_alive():
        try:
            slot.connection.send(("stop", slot.generation))
        except (BrokenPipeError, EOFError, OSError):
            pass
        process.join(timeout=0.5)

    if process.is_alive():
        process.terminate()
        process.join(timeout=0.5)
    if process.is_alive():
        process.kill()
        process.join(timeout=1.0)
    else:
        process.join(timeout=0)
    slot.connection.close()


class IterateJobRunner(JobRunner):
    """Job runner for Iterate jobs.

    Iterate jobs run purely in Python to generate molecular structures
    by attaching substituents to skeletons. Supports single and
    multi-position substitution via a unified slot-based pipeline.

    All combinations share a single IterateMoleculePool; molecules are
    copied only at worker dispatch time.
    """

    JOBTYPES = ["iterate"]
    PROGRAM = "Iterate"
    FAKE = False
    SCRATCH = False

    def __init__(
        self,
        server=None,
        scratch=None,
        fake=False,
        scratch_dir=None,
        show_worker_logs: Optional[bool] = None,
        max_tasks_per_worker: int = DEFAULT_TASKS_PER_WORKER,
        **kwargs,
    ):
        self._show_worker_logs: Optional[bool] = None
        self.show_worker_logs = show_worker_logs
        self.max_tasks_per_worker = max(1, int(max_tasks_per_worker))
        if scratch is None:
            scratch = self.SCRATCH
        super().__init__(
            server=server,
            scratch=scratch,
            scratch_dir=scratch_dir,
            fake=fake,
            **kwargs,
        )
        logger.debug("IterateJobRunner initialized")
        logger.debug(f"Jobrunner server: {self.server}")
        logger.debug(f"Jobrunner scratch: {self.scratch}")
        logger.debug(f"Jobrunner fake mode: {self.fake}")

    @property
    def show_worker_logs(self) -> bool:
        """Return whether worker and RDKit diagnostic logs stay visible."""
        if self._show_worker_logs is not None:
            return self._show_worker_logs
        return logger.isEnabledFor(logging.DEBUG)

    @show_worker_logs.setter
    def show_worker_logs(self, value: Optional[bool]) -> None:
        if value is not None and not isinstance(value, bool):
            raise TypeError(
                "show_worker_logs must be True, False, or None; "
                f"got {type(value).__name__}."
            )
        self._show_worker_logs = value

    @property
    def executable(self):
        """Iterate jobs don't use an external executable."""
        return None

    def _get_command(self, job):
        """Iterate jobs don't need a command - they run in Python."""
        return None

    def run_combinations(
        self,
        pool: IterateMoleculePool,
        combinations: list[IterateCombination],
        nprocs: int = 1,
        timeout: float = DEFAULT_WORKER_TIMEOUT,
        progress_callback=None,
        result_callback=None,
    ) -> list[CombinationResult]:
        """Run combinations on fixed worker slots with per-task watchdogs.

        Each worker owns an independent pipe, processes several combinations,
        and is recycled periodically. A timeout or crash terminates only the
        affected slot; other workers and their communication channels remain
        intact.

        Parameters
        ----------
        pool : IterateMoleculePool
            Shared molecule pool; workers copy molecules at execution time.
        combinations : list[IterateCombination]
            List of combinations to process.
        nprocs : int
            Number of processes for parallel execution. Default 1.
        timeout : float
            Timeout in seconds for each worker. Default 120 (2 minutes).
        progress_callback : callable, optional
            ``callback(completed, total)`` invoked once when execution starts
            (``completed == 0``) and once each time a combination is finalized
            (SUCCESS / FAILED / TIMED OUT / crash).
        result_callback : callable, optional
            ``callback(result)`` invoked once when each combination is
            finalized and before its progress update. The job runner uses it
            to serialize successful molecules without retaining them all in
            memory; direct callers may omit it. An unexpected callback error
            converts a successful result to ``WRITE FAILED`` without stopping
            unrelated combinations.

        Returns
        -------
        list[CombinationResult]
            Structured result for every combination, in original order.
        """
        if not combinations:
            logger.debug("No combinations to process.")
            return []

        total = len(combinations)
        logger.debug(
            f"Running {total} combination(s) with {nprocs} "
            f"process(es), timeout={timeout}s"
        )

        results: list[Optional[CombinationResult]] = [None] * total
        finalized: set[int] = set()
        active_progress_callback = progress_callback

        def _notify_progress(completed: int) -> None:
            nonlocal active_progress_callback
            if active_progress_callback is None:
                return
            try:
                active_progress_callback(completed, total)
            except Exception:
                # Progress is presentation-only. A broken terminal callback
                # must not terminate molecular generation.
                logger.debug(
                    "Disabling Iterate progress callback after an error.",
                    exc_info=True,
                )
                active_progress_callback = None

        def _finalize(task_id: int, result: CombinationResult) -> None:
            if task_id in finalized:
                return
            if result_callback is not None:
                try:
                    result_callback(result)
                except Exception as error:
                    logger.debug(
                        "Iterate result callback failed for combination %s.",
                        result.label,
                        exc_info=True,
                    )
                    if result.execution_status == STATUS_SUCCESS:
                        result.execution_status = STATUS_WRITE_FAILED
                        result.failure_stage = STAGE_WRITE
                        result.error_type = type(error).__name__
                        result.error_message = str(error)
                    result.molecule = None
            results[task_id] = result
            finalized.add(task_id)
            _notify_progress(len(finalized))

        _notify_progress(0)

        max_workers = min(max(1, int(nprocs)), total)
        pending = deque(enumerate(combinations))
        slots: dict[int, _WorkerSlot] = {}
        worker_logs_enabled = bool(self.show_worker_logs)

        def _spawn(slot_id: int, generation: int) -> None:
            slots[slot_id] = _start_worker_slot(
                slot_id,
                generation,
                pool,
                worker_logs_enabled,
                self.max_tasks_per_worker,
            )

        def _replace(slot_id: int, graceful: bool = False) -> None:
            old_slot = slots.pop(slot_id)
            next_generation = old_slot.generation + 1
            _close_worker_slot(old_slot, graceful=graceful)
            if pending:
                _spawn(slot_id, next_generation)

        def _drain_ready_results(
            retire_ids: set[int], disconnected_ids: set[int]
        ) -> bool:
            """Consume one ready result per slot.

            Returns whether a result-shaped message was consumed, including a
            stale one, so the caller keeps scanning until every pipe is
            drained. A slot whose pipe reports EOF or a connection-level
            ``OSError`` is recorded in ``disconnected_ids`` so the crash check
            can retire it without waiting for the process to be reported dead.
            """
            consumed_result_message = False
            for slot_id in list(slots):
                if slot_id in retire_ids:
                    continue
                slot = slots[slot_id]
                if not slot.connection.poll():
                    continue
                try:
                    message = slot.connection.recv()
                except (EOFError, OSError):
                    # The worker closed its end of the pipe. Record the slot
                    # so the crash check retires it even if the process is
                    # briefly still reported alive, avoiding repeated
                    # EOF-ready defer in the timeout check below.
                    disconnected_ids.add(slot_id)
                    continue
                if not message or message[0] != "result":
                    continue
                consumed_result_message = True
                _, generation, task_id, result = message
                if (
                    generation != slot.generation
                    or task_id != slot.current_task_id
                ):
                    logger.debug(
                        "Ignoring stale worker result from slot %s "
                        "generation %s for task %s.",
                        slot_id,
                        generation,
                        task_id,
                    )
                    continue

                slot.current_task_id = None
                slot.current_combination = None
                slot.started_at = None
                slot.completed_tasks += 1
                _finalize(task_id, result)
                if slot.completed_tasks >= self.max_tasks_per_worker:
                    retire_ids.add(slot_id)
            return consumed_result_message

        try:
            for slot_id in range(max_workers):
                _spawn(slot_id, 0)

            while pending or any(
                slot.current_task_id is not None for slot in slots.values()
            ):
                # Assign at most one combination to each idle worker.
                for slot_id in list(slots):
                    if not pending:
                        break
                    slot = slots[slot_id]
                    if slot.current_task_id is not None:
                        continue
                    task_id, combination = pending.popleft()
                    try:
                        slot.connection.send(
                            (
                                "task",
                                slot.generation,
                                task_id,
                                task_id + 1,
                                combination,
                            )
                        )
                    except (BrokenPipeError, EOFError, OSError) as error:
                        _finalize(
                            task_id,
                            CombinationResult(
                                combination_number=task_id + 1,
                                label=combination.label,
                                execution_status=STATUS_FAILED,
                                failure_stage=STAGE_ALGORITHM,
                                error_type="WorkerCrash",
                                error_message=(
                                    "Could not dispatch combination to "
                                    f"worker: {error}"
                                ),
                            ),
                        )
                        _replace(slot_id)
                        continue
                    slot.current_task_id = task_id
                    slot.current_combination = combination
                    slot.started_at = time.monotonic()

                active_slots = [
                    slot
                    for slot in slots.values()
                    if slot.current_task_id is not None
                ]
                if not active_slots:
                    continue

                now = time.monotonic()
                nearest_deadline = min(
                    slot.started_at + timeout for slot in active_slots
                )
                wait_timeout = max(0.0, nearest_deadline - now)
                waitables = [slot.connection for slot in slots.values()]
                waitables.extend(
                    slot.process.sentinel for slot in slots.values()
                )
                wait(waitables, timeout=wait_timeout)

                # Drain until no connection is ready. A callback may take long
                # enough for another worker to finish after its slot was first
                # polled; repeating the scan prevents that completed result
                # from being misclassified as a crash or timeout.
                retire_ids: set[int] = set()
                disconnected_ids: set[int] = set()
                while _drain_ready_results(retire_ids, disconnected_ids):
                    pass

                # A worker that has died or closed its pipe can no longer
                # deliver a result. An active task on such a slot is a
                # combination failure; an idle one is simply replaced when
                # work remains. Treating a disconnected pipe as terminal here
                # avoids waiting on the process-exit report and prevents the
                # timeout check below from repeatedly deferring on EOF-ready.
                for slot_id in list(slots):
                    if slot_id in retire_ids:
                        continue
                    slot = slots[slot_id]
                    disconnected = slot_id in disconnected_ids
                    if slot.process.is_alive() and not disconnected:
                        continue
                    if slot.current_task_id is not None:
                        task_id = slot.current_task_id
                        combination = slot.current_combination
                        duration = (
                            time.monotonic() - slot.started_at
                            if slot.started_at is not None
                            else None
                        )
                        if disconnected:
                            error_message = (
                                "Worker connection closed "
                                "without returning a result."
                            )
                        else:
                            error_message = (
                                "Worker process exited "
                                "without returning a result."
                            )
                        _finalize(
                            task_id,
                            CombinationResult(
                                combination_number=task_id + 1,
                                label=combination.label,
                                execution_status=STATUS_FAILED,
                                duration_seconds=duration,
                                failure_stage=STAGE_ALGORITHM,
                                error_type="WorkerCrash",
                                error_message=error_message,
                            ),
                        )
                    _replace(slot_id)

                # Enforce timeout independently for each active slot.
                now = time.monotonic()
                for slot_id in list(slots):
                    if slot_id in retire_ids:
                        continue
                    slot = slots[slot_id]
                    if (
                        slot.current_task_id is None
                        or slot.started_at is None
                        or now - slot.started_at <= timeout
                    ):
                        continue
                    # The result may have arrived in the narrow interval after
                    # the last drain pass. Defer termination so the next loop
                    # can receive it normally.
                    if slot.connection.poll():
                        continue
                    task_id = slot.current_task_id
                    combination = slot.current_combination
                    duration = now - slot.started_at
                    logger.debug(
                        "Timeout (%ss) for %s in worker slot %s "
                        "generation %s (pid %s).",
                        timeout,
                        combination.label,
                        slot_id,
                        slot.generation,
                        slot.process.pid,
                    )
                    _finalize(
                        task_id,
                        CombinationResult(
                            combination_number=task_id + 1,
                            label=combination.label,
                            execution_status=STATUS_TIMED_OUT,
                            duration_seconds=duration,
                            error_type="Timeout",
                            error_message=(
                                f"Exceeded worker timeout of {timeout} "
                                "seconds."
                            ),
                        ),
                    )
                    _replace(slot_id)

                for slot_id in sorted(retire_ids):
                    if slot_id in slots:
                        _replace(slot_id, graceful=True)
        finally:
            for slot in list(slots.values()):
                _close_worker_slot(slot, graceful=True)
            slots.clear()

        # Defensive fallback: every task should already have been finalized.
        for task_id, combination in enumerate(combinations):
            if task_id not in finalized:
                _finalize(
                    task_id,
                    CombinationResult(
                        combination_number=task_id + 1,
                        label=combination.label,
                        execution_status=STATUS_FAILED,
                        failure_stage=STAGE_ALGORITHM,
                        error_type="WorkerCrash",
                        error_message="Worker process produced no result.",
                    ),
                )

        ordered_results = [result for result in results if result is not None]

        stats = summarize_results(ordered_results)
        logger.debug(
            f"Completed: {stats['generated']}/{stats['total']} "
            f"combinations generated a structure "
            f"({stats['failed']} failed, {stats['timed_out']} timed out)."
        )
        return ordered_results

    @staticmethod
    def _normalize_entry_indices(
        mol_config: dict, mol_type: str, num_atoms: int
    ) -> dict:
        """Validate and normalize 1-based index fields on a shallow copy."""
        normalized = dict(mol_config)

        try:
            link_indices = normalize_index_list(
                mol_config.get("link_index"), max_index=num_atoms
            )
        except (TypeError, ValueError) as exc:
            raise ValueError(f"link_index: {exc}") from exc

        if (
            mol_type == "substituent"
            and link_indices is not None
            and len(link_indices) != 1
        ):
            raise ValueError(
                "link_index: substituent must specify exactly one link atom, "
                f"got {link_indices}."
            )
        normalized["link_index"] = link_indices

        if mol_type == "skeleton":
            try:
                normalized["skeleton_indices"] = normalize_index_list(
                    mol_config.get("skeleton_indices"), max_index=num_atoms
                )
            except (TypeError, ValueError) as exc:
                raise ValueError(f"skeleton_indices: {exc}") from exc

            raw_slots = mol_config.get("slots")
            if raw_slots is not None:
                if not isinstance(raw_slots, (list, tuple)):
                    raise TypeError(
                        "slots: expected a non-empty list or tuple of dicts, "
                        f"got {type(raw_slots).__name__}."
                    )
                if len(raw_slots) == 0:
                    raise ValueError("slots: cannot be empty.")
                normalized_slots = []
                for slot_idx, slot in enumerate(raw_slots, start=1):
                    if not isinstance(slot, dict):
                        raise TypeError(
                            f"slots[{slot_idx}]: expected a dict, "
                            f"got {type(slot).__name__}."
                        )
                    if "group" not in slot or slot["group"] is None:
                        raise ValueError(
                            f"slots[{slot_idx}]: missing required 'group'."
                        )
                    try:
                        group = normalize_atom_index(slot["group"])
                    except (TypeError, ValueError) as exc:
                        raise ValueError(
                            f"slots[{slot_idx}].group: {exc}"
                        ) from exc

                    if (
                        "link_indices" not in slot
                        or slot["link_indices"] is None
                    ):
                        raise ValueError(
                            f"slots[{slot_idx}]: missing required "
                            "'link_indices'."
                        )
                    try:
                        slot_links = normalize_index_list(
                            slot["link_indices"], max_index=num_atoms
                        )
                    except (TypeError, ValueError) as exc:
                        raise ValueError(
                            f"slots[{slot_idx}].link_indices: {exc}"
                        ) from exc
                    if not slot_links:
                        raise ValueError(
                            f"slots[{slot_idx}].link_indices: "
                            "cannot be empty."
                        )
                    normalized_slots.append(
                        {"group": group, "link_indices": slot_links}
                    )
                normalized["slots"] = normalized_slots
            else:
                normalized["slots"] = None
        elif mol_type == "substituent":
            raw_groups = mol_config.get("groups")
            if raw_groups is not None:
                try:
                    normalized["groups"] = normalize_index_list(raw_groups)
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"groups: {exc}") from exc
            else:
                normalized["groups"] = None

            raw_branch_start = mol_config.get("remove_branch_start")
            if raw_branch_start is not None:
                try:
                    normalized["remove_branch_start"] = normalize_atom_index(
                        raw_branch_start, max_index=num_atoms
                    )
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"remove_branch_start: {exc}") from exc
            else:
                normalized["remove_branch_start"] = None

            raw_skip = mol_config.get("skip_cleanup", False)
            if not isinstance(raw_skip, bool):
                raise TypeError(
                    "skip_cleanup: expected a boolean, "
                    f"got {type(raw_skip).__name__}."
                )
            normalized["skip_cleanup"] = raw_skip

        return normalized

    def _load_molecule(
        self, mol_config: dict, mol_type: str, idx: int, errors: list = None
    ) -> tuple[Optional[Molecule], str]:
        """Load a Molecule from configuration dict.

        Parameters
        ----------
        mol_config : dict
            Configuration containing file_path.
        mol_type : str
            "skeleton" or "substituent" for logging.
        idx : int
            Index for logging.
        errors : list, optional
            When provided, structured input-error records are appended here
            for the run report (never raises; failures still return None).

        Returns
        -------
        tuple[Molecule | None, str]
            (Loaded molecule or None if loading fails, label).
        """
        if not isinstance(mol_config, dict):
            label = f"{mol_type}{idx + 1}"
            message = (
                f"{mol_type} entry must be a dict, "
                f"got {type(mol_config).__name__}."
            )
            logger.error(f"{mol_type.capitalize()} '{label}': {message}")
            if errors is not None:
                errors.append(
                    {
                        "type": mol_type,
                        "label": label,
                        "raw_path": None,
                        "resolved_path": None,
                        "error_type": "IndexError",
                        "error_message": message,
                    }
                )
            return None, label

        label = mol_config.get("label") or f"{mol_type}{idx + 1}"
        file_path = mol_config.get("file_path")
        raw_path = mol_config.get("file_path_raw", file_path)

        def _record(error_type: str, message: str) -> None:
            if errors is not None:
                errors.append(
                    {
                        "type": mol_type,
                        "label": label,
                        "raw_path": raw_path,
                        "resolved_path": file_path,
                        "error_type": error_type,
                        "error_message": message,
                    }
                )

        try:
            if file_path:
                from chemsmart.io.molecules.structure import Molecule

                molecule = Molecule.from_filepath(file_path)
                logger.debug(
                    f"Loaded {mol_type} '{label}' from file: {file_path}"
                )
            else:
                logger.warning(
                    f"{mol_type.capitalize()} '{label}' has no valid source "
                    f"(file_path), skipping."
                )
                _record("MissingFilePath", "No file_path provided.")
                return None, label

            try:
                self._normalize_entry_indices(
                    mol_config, mol_type, molecule.num_atoms
                )
            except (TypeError, ValueError) as exc:
                logger.error(f"{mol_type.capitalize()} '{label}': {exc}")
                _record("IndexError", str(exc))
                return None, label

            return molecule, label
        except Exception as e:
            logger.error(
                f"Failed to load {mol_type} '{label}' from '{raw_path}' "
                f"(resolved to '{file_path}'): {e}"
            )
            logger.debug("Load traceback for %s", label, exc_info=True)
            _record(type(e).__name__, str(e))
            return None, label

    def _generate_combinations(
        self, job: "IterateJob"
    ) -> tuple[IterateMoleculePool, list[IterateCombination], list, int]:
        """Generate all combinations from job settings.

        Unified path for all skeletons. Skeletons without explicit slots
        are converted to one virtual slot containing all link_index sites,
        with one implicit group number assigned from the global contiguous
        sequence.

        combination_mode controls how multi-group slots are processed:
        - 'independent': each group generates combinations independently,
          results are merged (union).
        - 'global': all groups merge position options first, then a single
          Cartesian product is taken across all positions.

        Parameters
        ----------
        job : IterateJob
            The job containing settings.

        Returns
        -------
        tuple[IterateMoleculePool, list[IterateCombination], list, int]
            Shared molecule pool, list of all valid combinations, structured
            input-error records, and the total attachment-site count.
        """
        pool = IterateMoleculePool()
        combinations: list[IterateCombination] = []
        input_errors: list = []
        attachment_site_count = 0

        skeleton_list = self._safe_entry_list(job.settings.skeleton_list)
        substituent_list = self._safe_entry_list(job.settings.substituent_list)
        algorithm_config = job.settings.algorithm_config
        combination_mode = job.settings.combination_mode
        min_substituted_sites = job.settings.min_substituted_sites
        max_substituted_sites = job.settings.max_substituted_sites

        # --- Load substituents into pool ---
        valid_substituents: list[tuple[int, str, dict]] = []
        # group_number -> [(pool_idx, label, link_idx)]
        sub_by_group: dict[int, list[tuple[int, str, int]]] = {}

        for sub_idx, sub_config in enumerate(substituent_list):
            mol, label = self._load_molecule(
                sub_config, "substituent", sub_idx, input_errors
            )
            if mol is None:
                continue

            normalized_sub = self._normalize_entry_indices(
                sub_config, "substituent", mol.num_atoms
            )
            sub_link_index = normalized_sub["link_index"]
            if not sub_link_index:
                logger.warning(
                    f"Substituent '{label}' has no link_index, skipping."
                )
                continue

            pool_idx = len(pool.substituents)
            pool.substituents.append(mol)
            pool.substituent_cleanup[pool_idx] = {
                "remove_branch_start": normalized_sub["remove_branch_start"],
                "skip_cleanup": normalized_sub["skip_cleanup"],
            }
            valid_substituents.append((pool_idx, label, normalized_sub))

            sub_link_idx = sub_link_index[0]

            # Index by group
            groups = normalized_sub["groups"]
            if groups:
                for g in groups:
                    if g not in sub_by_group:
                        sub_by_group[g] = []
                    sub_by_group[g].append((pool_idx, label, sub_link_idx))

        # --- Compute global group map for all skeletons ---
        # Every skeleton participates: no-slots → 1 implicit group,
        # slots → N groups.
        implicit_group_map, total_groups = compute_implicit_group_map(
            skeleton_list
        )

        # For substituents without 'groups' (e.g. from TOML), assign to
        # all groups so they are available everywhere.
        for sp_idx, sp_label, sp_config in valid_substituents:
            if not sp_config.get("groups"):
                sub_link_idx = sp_config["link_index"][0]
                for g in range(1, total_groups + 1):
                    if g not in sub_by_group:
                        sub_by_group[g] = []
                    sub_by_group[g].append((sp_idx, sp_label, sub_link_idx))

        # --- Load skeletons and generate combinations ---
        for skel_idx, skel_config in enumerate(skeleton_list):
            skel_mol, skel_label = self._load_molecule(
                skel_config, "skeleton", skel_idx, input_errors
            )
            if skel_mol is None:
                continue

            normalized_skel = self._normalize_entry_indices(
                skel_config, "skeleton", skel_mol.num_atoms
            )
            skel_pool_idx = len(pool.skeletons)
            pool.skeletons.append(skel_mol)
            skeleton_indices = normalized_skel["skeleton_indices"]

            # Count attachment sites for this loaded skeleton.
            slots = normalized_skel["slots"]
            if slots:
                attachment_site_count += len(
                    {
                        link_idx
                        for slot in slots
                        for link_idx in slot["link_indices"]
                    }
                )
            else:
                attachment_site_count += len(
                    normalized_skel["link_index"] or []
                )

            if slots:
                # --- Slots mode ---
                if combination_mode == "global":
                    # Merge all slots into one position_options, single product
                    position_options = self._build_position_options(
                        skel_label, slots, sub_by_group
                    )
                    self._expand_position_options(
                        skel_pool_idx,
                        skel_label,
                        skeleton_indices,
                        position_options,
                        algorithm_config,
                        combinations,
                        min_substituted_sites=min_substituted_sites,
                        max_substituted_sites=max_substituted_sites,
                    )
                else:
                    # independent: each slot group independently, union results
                    for slot in slots:
                        position_options = self._build_position_options(
                            skel_label, [slot], sub_by_group
                        )
                        self._expand_position_options(
                            skel_pool_idx,
                            skel_label,
                            skeleton_indices,
                            position_options,
                            algorithm_config,
                            combinations,
                            min_substituted_sites=min_substituted_sites,
                            max_substituted_sites=max_substituted_sites,
                            slot_group=slot["group"],
                        )
            else:
                # --- No explicit slots: virtual slot with implicit group ---
                skel_link_indices = normalized_skel["link_index"]
                if not skel_link_indices:
                    logger.warning(
                        f"Skeleton '{skel_label}' has no link_index "
                        f"or slots, skipping."
                    )
                    continue

                assigned_group = implicit_group_map[skel_idx]
                subs_for_group = sub_by_group.get(assigned_group, [])
                if not subs_for_group:
                    logger.warning(
                        f"Skeleton '{skel_label}' "
                        f"(implicit group {assigned_group}): "
                        f"no substituents assigned to this group, "
                        f"skipping."
                    )
                    continue
                virtual_sub_by_group: dict[int, list[tuple[int, str, int]]] = {
                    assigned_group: subs_for_group
                }
                virtual_slot = {
                    "group": assigned_group,
                    "link_indices": skel_link_indices,
                }
                position_options = self._build_position_options(
                    skel_label,
                    [virtual_slot],
                    virtual_sub_by_group,
                )
                self._expand_position_options(
                    skel_pool_idx,
                    skel_label,
                    skeleton_indices,
                    position_options,
                    algorithm_config,
                    combinations,
                    min_substituted_sites=min_substituted_sites,
                    max_substituted_sites=max_substituted_sites,
                )

        combinations = self._dedupe_combinations(combinations)

        # Guard: different combinations must not share a display label, so
        # results are not silently overwritten and ZIP archive entries never
        # collide.
        seen_labels: dict[str, tuple] = {}
        for combo in combinations:
            signature = self._combination_signature(combo)
            if (
                combo.label in seen_labels
                and seen_labels[combo.label] != signature
            ):
                raise ValueError(
                    f"Duplicate combination label '{combo.label}'. This "
                    f"usually means duplicate skeleton/substituent labels."
                )
            seen_labels[combo.label] = signature

        return pool, combinations, input_errors, attachment_site_count

    @staticmethod
    def _safe_entry_list(entries) -> list:
        if entries is None:
            return []
        if isinstance(entries, (list, tuple)):
            return list(entries)
        return [entries]

    @staticmethod
    def _combination_signature(combo: IterateCombination) -> tuple:
        return (
            combo.skeleton_idx,
            combo.skeleton_label,
            tuple(combo.skeleton_indices or ()),
            tuple(
                sorted(
                    (
                        assignment.skeleton_link_index,
                        assignment.substituent_idx,
                        assignment.substituent_label,
                        assignment.substituent_link_index,
                    )
                    for assignment in combo.assignments
                )
            ),
        )

    @classmethod
    def _dedupe_combinations(
        cls, combinations: list[IterateCombination]
    ) -> list[IterateCombination]:
        deduped: list[IterateCombination] = []
        seen: set[tuple] = set()
        for combo in combinations:
            signature = cls._combination_signature(combo)
            if signature in seen:
                continue
            seen.add(signature)
            deduped.append(combo)
        return deduped

    def _build_position_options(
        self,
        skel_label: str,
        slots: list[dict],
        sub_by_group: dict[int, list[tuple[int, str, int]]],
    ) -> dict[int, list[IterateAssignment]]:
        """Build per-position candidate lists from slots and groups.

        Parameters
        ----------
        skel_label : str
            Skeleton label (for logging).
        slots : list[dict]
            Slot definitions with 'group' and 'link_indices'.
        sub_by_group : dict
            Group number -> list of (pool_idx, label, link_idx).

        Returns
        -------
        dict[int, list[IterateAssignment]]
            Mapping from skeleton link_index to list of candidate
            IterateAssignment objects.
        """
        position_options: dict[int, list[IterateAssignment]] = {}

        for slot in slots:
            group = slot["group"]
            link_indices = slot["link_indices"]

            subs_for_group = sub_by_group.get(group, [])
            if not subs_for_group:
                logger.warning(
                    f"Skeleton '{skel_label}': no substituents "
                    f"for group {group}, skipping slot."
                )
                continue

            for sub_pool_idx, sub_label, sub_link_idx in subs_for_group:
                for link_idx in link_indices:
                    if link_idx not in position_options:
                        position_options[link_idx] = []
                    # Deduplicate: same substituent at same position
                    is_dup = any(
                        e.substituent_idx == sub_pool_idx
                        and e.substituent_link_index == sub_link_idx
                        for e in position_options[link_idx]
                    )
                    if not is_dup:
                        position_options[link_idx].append(
                            IterateAssignment(
                                substituent_idx=sub_pool_idx,
                                substituent_label=sub_label,
                                substituent_link_index=sub_link_idx,
                                skeleton_link_index=link_idx,
                            )
                        )

        return position_options

    def _expand_position_options(
        self,
        skel_pool_idx: int,
        skel_label: str,
        skeleton_indices: Optional[list[int]],
        position_options: dict[int, list[IterateAssignment]],
        algorithm_config: IterateAlgorithmConfig,
        combinations: list[IterateCombination],
        min_substituted_sites: int = 1,
        max_substituted_sites: Optional[int] = None,
        slot_group: Optional[int] = None,
    ) -> None:
        """Take the Cartesian product of position options for combinations.

        Parameters
        ----------
        skel_pool_idx : int
            Index of this skeleton in the pool.
        skel_label : str
            Skeleton label.
        skeleton_indices : list[int] or None
            Skeleton core indices.
        position_options : dict[int, list[IterateAssignment]]
            Per-position candidate lists.
        algorithm_config : IterateAlgorithmConfig
            Resolved algorithm configuration for the generated combinations.
        combinations : list[IterateCombination]
            Output list to append to.
        min_substituted_sites : int, optional
            Minimum non-empty assignments per combination (default ``1``).
        max_substituted_sites : int or None, optional
            Maximum non-empty assignments per combination. ``None`` means
            unlimited and preserves the historical Cartesian-product path
            when ``min_substituted_sites == 1``.
        slot_group : int or None, optional
            Explicit slot group number for warning context in independent mode.
        """
        if not position_options:
            logger.warning(
                f"Skeleton '{skel_label}': no valid position options."
            )
            return

        if len(position_options) < min_substituted_sites:
            scope = f" (group {slot_group})" if slot_group is not None else ""
            logger.warning(
                f"Skeleton '{skel_label}'{scope}: only "
                f"{len(position_options)} available attachment site(s), "
                f"fewer than min_substituted_sites={min_substituted_sites}; "
                f"skipping."
            )
            return

        # For each position: [None (don't fill), candidate1, candidate2, ...]
        sorted_positions = sorted(position_options.keys())
        per_position_choices = []
        for pos in sorted_positions:
            per_position_choices.append([None] + position_options[pos])

        if min_substituted_sites > 1 or (
            max_substituted_sites is not None
            and max_substituted_sites < len(sorted_positions)
        ):
            assignment_lists = self._bounded_assignment_products(
                per_position_choices,
                min_substituted_sites=min_substituted_sites,
                max_substituted_sites=max_substituted_sites,
            )
        else:
            assignment_lists = (
                [a for a in combo if a is not None]
                for combo in product(*per_position_choices)
            )

        # Cartesian product across all positions
        for assignments in assignment_lists:
            if not assignments:
                continue  # skip the all-empty case

            combination = IterateCombination(
                skeleton_idx=skel_pool_idx,
                skeleton_label=skel_label,
                skeleton_indices=skeleton_indices,
                assignments=list(assignments),
                algorithm_config=algorithm_config,
            )
            combinations.append(combination)
            logger.debug(f"Created combination: {combination.label}")

    @staticmethod
    def _bounded_assignment_products(
        per_position_choices: list[list[Optional[IterateAssignment]]],
        min_substituted_sites: int = 1,
        max_substituted_sites: Optional[int] = None,
    ):
        """Yield assignment lists within [min, max], pruning dead branches."""
        n_positions = len(per_position_choices)
        has_candidate = [
            any(choice is not None for choice in choices)
            for choices in per_position_choices
        ]
        fillable_from = [0] * (n_positions + 1)
        for idx in range(n_positions - 1, -1, -1):
            fillable_from[idx] = fillable_from[idx + 1] + int(
                has_candidate[idx]
            )

        if min_substituted_sites > fillable_from[0]:
            return
        if (
            max_substituted_sites is not None
            and min_substituted_sites > max_substituted_sites
        ):
            return

        assignments: list[IterateAssignment] = []

        def visit(position_index: int, occupied_count: int):
            if position_index == n_positions:
                if assignments and occupied_count >= min_substituted_sites:
                    yield list(assignments)
                return

            remaining_after = fillable_from[position_index + 1]
            can_skip = (
                occupied_count + remaining_after >= min_substituted_sites
            )
            can_fill = (
                max_substituted_sites is None
                or occupied_count < max_substituted_sites
            )

            for choice in per_position_choices[position_index]:
                if choice is None:
                    if can_skip:
                        yield from visit(position_index + 1, occupied_count)
                elif can_fill:
                    assignments.append(choice)
                    yield from visit(
                        position_index + 1,
                        occupied_count + 1,
                    )
                    assignments.pop()

        yield from visit(0, 0)

    def run(
        self,
        job: "IterateJob",
        progress_callback=None,
        **kwargs,
    ) -> "IterateRunSummary":
        """Run an IterateJob and emit a plain-text run report.

        Generates combinations, executes them, writes the output XYZ(s), and
        finally renders a Gaussian-log-style ``<config_stem>_iterate.out``
        report next to the output. The report is always attempted once the
        run phase is entered, even on full failure or timeout.

        Parameters
        ----------
        job : IterateJob
            The iterate job to run.
        **kwargs
            Additional keyword arguments.

        Returns
        -------
        IterateRunSummary
            Execution/delivery counts, the paths written, and the report path.
        """
        logger.debug(f"IterateJobRunner.run() called for job: {job}")

        if self.fake:
            logger.debug("Fake mode enabled, not actually running job.")
            return IterateRunSummary()

        run_id = uuid.uuid4().hex[:12]
        started_at = datetime.now()
        start_perf = time.perf_counter()
        backup_folder = job.create_backup_folder_name()
        output_writer: Optional[IterateOutputWriter] = None

        try:
            pool, combinations, input_errors, attachment_site_count = (
                self._generate_combinations(job)
            )
            logger.debug(f"Generated {len(combinations)} combination(s)")
            output_writer = IterateOutputWriter(
                job, backup_folder=backup_folder
            )

            if combinations:
                results = self.run_combinations(
                    pool,
                    combinations,
                    nprocs=job.nprocs,
                    timeout=job.timeout,
                    progress_callback=progress_callback,
                    result_callback=output_writer.consume,
                )
                output_paths = output_writer.finalize(results)
            else:
                logger.warning("No valid combinations to process.")
                if not input_errors:
                    output_writer.remove_stale_output()
                results = []
                output_paths = []

            finished_at = datetime.now()
            duration = time.perf_counter() - start_perf
            stats = summarize_results(results, len(input_errors))

            report = self._build_report(
                job=job,
                run_id=run_id,
                started_at=started_at,
                finished_at=finished_at,
                duration=duration,
                pool=pool,
                combinations=combinations,
                input_errors=input_errors,
                attachment_site_count=attachment_site_count,
                results=results,
            )
            summary_path, summary_error = self._write_report(
                job, report, backup_folder=backup_folder
            )

            # A summary-write failure is itself an error termination.
            exit_code = stats["exit_code"] if summary_error is None else 1

            logger.debug(
                f"IterateJobRunner completed job: {stats['generated']}/"
                f"{stats['total']} generated, "
                f"{stats['write_succeeded']} written, "
                f"{stats['failed']} failed, {stats['timed_out']} timed out "
                f"(error codes {stats['error_codes'] or 'none'}, "
                f"exit {exit_code})."
            )
            return IterateRunSummary(
                total=stats["total"],
                succeeded=stats["generated"],
                failed=stats["failed"],
                timed_out=stats["timed_out"],
                write_failed=stats["write_failed"],
                structures_written=stats["write_succeeded"],
                input_error_count=len(input_errors),
                error_codes=stats["error_codes"],
                output_paths=output_paths,
                summary_path=summary_path,
                summary_write_error=summary_error,
                exit_code=exit_code,
            )
        except KeyboardInterrupt:
            # Best-effort interrupt (SIGINT) summary; keep any structures
            # already written and re-raise so the CLI exits with 130.
            if output_writer is not None:
                output_writer.abort()
            logger.debug("Iterate interrupted by user (SIGINT).")
            finished_at = datetime.now()
            duration = time.perf_counter() - start_perf
            try:
                report = self._build_error_report(
                    job,
                    run_id,
                    started_at,
                    finished_at,
                    duration,
                    "Interrupted by user (SIGINT).",
                    error_codes=[ERROR_CODE_INTERRUPTED],
                    exit_code=130,
                )
                self._write_report(job, report, backup_folder=backup_folder)
            except Exception as report_error:
                logger.error(
                    f"Failed to write interrupt report: {report_error}"
                )
            raise
        except Exception as error:
            # Unexpected runtime failure: best-effort INTERNAL ERROR report.
            if output_writer is not None:
                output_writer.abort()
            logger.debug(f"Unexpected error during iterate run: {error}")
            logger.debug("Iterate run traceback", exc_info=True)
            finished_at = datetime.now()
            duration = time.perf_counter() - start_perf
            summary_path, summary_error = None, None
            try:
                report = self._build_error_report(
                    job, run_id, started_at, finished_at, duration, str(error)
                )
                summary_path, summary_error = self._write_report(
                    job, report, backup_folder=backup_folder
                )
            except Exception as report_error:
                summary_error = str(report_error)
                logger.error(
                    f"Failed to write internal-error report: {report_error}"
                )
            return IterateRunSummary(
                error_codes=[ERROR_CODE_INTERNAL],
                summary_path=summary_path,
                summary_write_error=summary_error,
                exit_code=1,
            )

    def _build_report(
        self,
        job: "IterateJob",
        run_id: str,
        started_at: datetime,
        finished_at: datetime,
        duration: float,
        pool: IterateMoleculePool,
        combinations: list,
        input_errors: list,
        attachment_site_count: int,
        results: list,
    ) -> IterateReport:
        """Assemble the :class:`IterateReport` from the run state."""
        settings = job.settings
        config_file = settings.config_file

        # Per-skeleton combination counts, preserving first-appearance order.
        per_counts: dict = {}
        for combo in combinations:
            per_counts[combo.skeleton_label] = (
                per_counts.get(combo.skeleton_label, 0) + 1
            )

        output_mode = job.output_mode
        output_location = os.path.abspath(job.outputfile)
        command_line = job.command_line or " ".join(sys.argv)

        import rdkit

        from chemsmart import __version__ as chemsmart_version

        return IterateReport(
            run_id=run_id,
            chemsmart_version=chemsmart_version,
            rdkit_version=rdkit.__version__,
            started_at=started_at,
            finished_at=finished_at,
            duration_seconds=duration,
            working_directory=os.getcwd(),
            command_line=command_line,
            config_file=config_file,
            configuration_fingerprint=settings.configuration_fingerprint,
            skeleton_entries=self._safe_entry_list(settings.skeleton_list),
            substituent_entries=self._safe_entry_list(
                settings.substituent_list
            ),
            input_errors=input_errors,
            algorithm_name=settings.algorithm_config.name,
            algorithm_options=dict(settings.algorithm_config.options),
            combination_mode=settings.combination_mode,
            min_substituted_sites=settings.min_substituted_sites,
            max_substituted_sites=settings.max_substituted_sites,
            nprocs=job.nprocs,
            timeout_seconds=job.timeout,
            output_mode=output_mode,
            loaded_skeletons=len(pool.skeletons),
            loaded_substituents=len(pool.substituents),
            attachment_site_count=attachment_site_count,
            total_combinations=len(combinations),
            per_skeleton_counts=list(per_counts.items()),
            results=results,
            output_location=output_location,
        )

    def _build_error_report(
        self,
        job: "IterateJob",
        run_id: str,
        started_at: datetime,
        finished_at: datetime,
        duration: float,
        error_message: str,
        error_codes: Optional[list] = None,
        exit_code: int = 1,
    ) -> IterateReport:
        """Assemble a minimal report for an abnormal termination."""
        import rdkit

        from chemsmart import __version__ as chemsmart_version

        settings = job.settings
        config_file = settings.config_file
        command_line = job.command_line or " ".join(sys.argv)
        output_location = os.path.abspath(job.outputfile)
        return IterateReport(
            run_id=run_id,
            chemsmart_version=chemsmart_version,
            rdkit_version=rdkit.__version__,
            started_at=started_at,
            finished_at=finished_at,
            duration_seconds=duration,
            working_directory=os.getcwd(),
            command_line=command_line,
            config_file=config_file,
            configuration_fingerprint=settings.configuration_fingerprint,
            skeleton_entries=self._safe_entry_list(settings.skeleton_list),
            substituent_entries=self._safe_entry_list(
                settings.substituent_list
            ),
            algorithm_name=settings.algorithm_config.name,
            algorithm_options=dict(settings.algorithm_config.options),
            combination_mode=settings.combination_mode,
            min_substituted_sites=settings.min_substituted_sites,
            max_substituted_sites=settings.max_substituted_sites,
            nprocs=job.nprocs,
            timeout_seconds=job.timeout,
            output_mode=job.output_mode,
            output_location=output_location,
            extra_error_codes=(
                error_codes
                if error_codes is not None
                else [ERROR_CODE_INTERNAL]
            ),
            exit_code_override=exit_code,
            error_message=error_message,
        )

    def _write_report(
        self,
        job: "IterateJob",
        report: IterateReport,
        *,
        backup_folder: Optional[str] = None,
    ) -> tuple[Optional[str], Optional[str]]:
        """Render and atomically write the run report."""
        summary_path = job.reportfile

        try:
            write_report_atomically(
                summary_path,
                report.render(),
                job=job,
                backup_folder=backup_folder,
            )
            logger.debug(f"Wrote run report to {summary_path}")
            return summary_path, None
        except Exception as e:
            message = f"could not write report to {summary_path}: {e}"
            logger.debug(f"Failed to write run report: {message}")
            return None, message
