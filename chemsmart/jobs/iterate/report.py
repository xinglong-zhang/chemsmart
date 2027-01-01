"""Plain-text run report and FileMixin reader for CHEMSMART Iterate jobs."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from datetime import datetime
from typing import TYPE_CHECKING, Optional

from chemsmart.jobs.iterate.settings import (
    DEFAULT_OUTPUT_MODE,
    normalize_output_mode,
)
from chemsmart.utils.mixins import FileMixin

if TYPE_CHECKING:
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.job import IterateJob

# --- Shared report headers, field labels, and termination markers --------
REPORT_TITLE = "CHEMSMART ITERATE JOB REPORT"
NORMAL_TERMINATION_PREFIX = "Normal termination of CHEMSMART Iterate"
ERROR_TERMINATION_PREFIX = "Error termination of CHEMSMART Iterate"

FIELD_CONFIG_FILE = "Configuration file"
FIELD_CONFIGURATION_FINGERPRINT = "Configuration fingerprint"
FIELD_MIN_SUBSTITUTED_SITES = "Minimum substituted sites"
FIELD_MAX_SUBSTITUTED_SITES = "Maximum substituted sites"
FIELD_OUTPUT_MODE = "Output mode"
FIELD_OUTPUT_PATH = "Output path"
FIELD_STRUCTURES_WRITTEN = "Structures written"

# --- Execution status values ---------------------------------------------
STATUS_SUCCESS = "SUCCESS"
STATUS_FAILED = "FAILED"
STATUS_TIMED_OUT = "TIMED OUT"
STATUS_WRITE_FAILED = "WRITE FAILED"

# --- Failure stages ------------------------------------------------------
STAGE_PREPROCESSING = "PREPROCESSING"
STAGE_ALGORITHM = "ALGORITHM"
STAGE_WRITE = "WRITE"

# --- Run-level error codes (Gaussian-style; several may apply at once) ---
ERROR_CODE_INPUT = "ITR-INPUT-001"
ERROR_CODE_EXEC = "ITR-EXEC-001"
ERROR_CODE_TIMEOUT = "ITR-TIMEOUT-001"
ERROR_CODE_WRITE = "ITR-WRITE-001"
ERROR_CODE_INTERNAL = "ITR-INTERNAL-001"
ERROR_CODE_INTERRUPTED = "ITR-INTERRUPTED-001"

ERROR_CODE_DESCRIPTIONS = {
    ERROR_CODE_INPUT: "Input file load or preprocessing error",
    ERROR_CODE_EXEC: "Combination execution failure",
    ERROR_CODE_TIMEOUT: "Combination execution timeout",
    ERROR_CODE_WRITE: "Structure output write failure",
    ERROR_CODE_INTERNAL: "Unexpected internal error",
    ERROR_CODE_INTERRUPTED: "Run interrupted by user",
}

_WIDTH = 80


@dataclass
class CombinationResult:
    """Structured outcome for a single combination."""

    combination_number: int
    label: str
    execution_status: str
    molecule: Optional["Molecule"] = None
    duration_seconds: Optional[float] = None
    failure_stage: Optional[str] = None
    error_type: Optional[str] = None
    error_message: Optional[str] = None
    output_path: Optional[str] = None
    structure_index: Optional[int] = None
    quality_mode: Optional[str] = None
    quality_ok: Optional[bool] = None
    quality_metrics: dict[str, float] = field(default_factory=dict)


def summarize_results(results: list, input_error_count: int = 0) -> dict:
    """Compute the combination/output statistics and the run status."""
    generated = sum(
        1
        for r in results
        if r.execution_status in (STATUS_SUCCESS, STATUS_WRITE_FAILED)
    )
    write_succeeded = sum(
        1 for r in results if r.execution_status == STATUS_SUCCESS
    )
    write_failed = sum(
        1 for r in results if r.execution_status == STATUS_WRITE_FAILED
    )
    failed = sum(1 for r in results if r.execution_status == STATUS_FAILED)
    timed_out = sum(
        1 for r in results if r.execution_status == STATUS_TIMED_OUT
    )
    total = len(results)

    error_codes: list[str] = []
    if input_error_count > 0:
        error_codes.append(ERROR_CODE_INPUT)
    if failed > 0:
        error_codes.append(ERROR_CODE_EXEC)
    if timed_out > 0:
        error_codes.append(ERROR_CODE_TIMEOUT)
    if write_failed > 0:
        error_codes.append(ERROR_CODE_WRITE)
    exit_code = 1 if error_codes else 0
    return {
        "total": total,
        "generated": generated,
        "write_succeeded": write_succeeded,
        "write_failed": write_failed,
        "failed": failed,
        "timed_out": timed_out,
        "input_errors": input_error_count,
        "error_codes": error_codes,
        "exit_code": exit_code,
    }


@dataclass
class IterateReport:
    """All data needed to render an iterate run report."""

    run_id: str
    chemsmart_version: str
    rdkit_version: str
    started_at: datetime
    finished_at: datetime
    duration_seconds: float
    working_directory: str
    command_line: str
    config_file: Optional[str]
    configuration_fingerprint: Optional[str] = None

    skeleton_entries: list = field(default_factory=list)
    substituent_entries: list = field(default_factory=list)
    input_errors: list = field(default_factory=list)

    algorithm_name: str = ""
    algorithm_options: dict = field(default_factory=dict)
    combination_mode: str = ""
    min_substituted_sites: int = 1
    max_substituted_sites: Optional[int] = None
    nprocs: int = 1
    timeout_seconds: float = 0.0
    output_mode: str = DEFAULT_OUTPUT_MODE

    loaded_skeletons: int = 0
    loaded_substituents: int = 0
    attachment_site_count: int = 0
    total_combinations: int = 0
    per_skeleton_counts: list = field(default_factory=list)

    results: list = field(default_factory=list)
    output_location: Optional[str] = None
    extra_error_codes: list = field(default_factory=list)
    exit_code_override: Optional[int] = None
    error_message: Optional[str] = None

    def render(self) -> str:
        """Render the full plain-text report."""
        stats = summarize_results(self.results, len(self.input_errors))
        error_codes = list(stats["error_codes"])
        for code in self.extra_error_codes:
            if code not in error_codes:
                error_codes.append(code)
        exit_code = (
            self.exit_code_override
            if self.exit_code_override is not None
            else stats["exit_code"]
        )
        lines: list[str] = []
        lines += self._render_header()
        lines += self._render_general()
        lines += self._render_inputs()
        lines += self._render_input_errors()
        lines += self._render_algorithm()
        lines += self._render_generation()
        lines += self._render_execution()
        lines += self._render_failed()
        lines += self._render_timed_out()
        lines += self._render_write_failures()
        lines += self._render_output_structures(stats)
        lines += self._render_final_summary(stats, error_codes, exit_code)
        return "\n".join(lines) + "\n"

    # --- section renderers ----------------------------------------------

    @staticmethod
    def _bar(char: str) -> str:
        return " " + char * (_WIDTH - 1)

    def _section(self, title: str) -> list:
        return ["", self._bar("-"), " " + title, self._bar("-"), ""]

    def _render_header(self) -> list:
        return [
            self._bar("="),
            " " + REPORT_TITLE.center(_WIDTH - 1).rstrip(),
            self._bar("="),
        ]

    def _render_general(self) -> list:
        started = self.started_at.strftime("%Y-%m-%d %H:%M:%S")
        finished = self.finished_at.strftime("%Y-%m-%d %H:%M:%S")
        elapsed = _format_duration(self.duration_seconds)
        fingerprint = self.configuration_fingerprint or "N/A"
        lines = ["", " GENERAL INFORMATION", ""]
        lines += [
            f" Run ID:                  {self.run_id}",
            f" CHEMSMART version:       {self.chemsmart_version}",
            f" RDKit version:           {self.rdkit_version}",
            "",
            f" Start time:              {started}",
            f" Finish time:             {finished}",
            f" Total elapsed time:      {elapsed}",
            f" Working directory:       {self.working_directory}",
            f" Command:                 {self.command_line}",
            "",
            f" {FIELD_CONFIG_FILE + ':':<24} {self.config_file or 'N/A'}",
            f" {FIELD_CONFIGURATION_FINGERPRINT}: {fingerprint}",
        ]
        return lines

    def _render_inputs(self) -> list:
        lines = self._section("INPUT STRUCTURES")
        lines.append(f" Skeletons: {len(self.skeleton_entries)}")
        lines.append("")
        for i, entry in enumerate(self.skeleton_entries, start=1):
            if not isinstance(entry, dict):
                lines += [
                    f"   [{i}] Label:             skeleton{i}",
                    "       File as written:   None",
                    "       Resolved file:     None",
                    f"       Attachment sites:  {_format_sites(entry)}",
                    "       Skeleton indices:  N/A",
                    "",
                ]
                continue
            label = entry.get("label") or f"skeleton{i}"
            lines += [
                f"   [{i}] Label:             {label}",
                f"       File as written:   {entry.get('file_path_raw')}",
                f"       Resolved file:     {entry.get('file_path')}",
                f"       Attachment sites:  {_format_sites(entry)}",
                f"       Skeleton indices:  "
                f"{_format_list(entry.get('skeleton_indices'))}",
                "",
            ]
        lines.append(f" Substituents: {len(self.substituent_entries)}")
        lines.append("")
        for i, entry in enumerate(self.substituent_entries, start=1):
            if not isinstance(entry, dict):
                lines += [
                    f"   [{i}] Label:             substituent{i}",
                    "       File as written:   None",
                    "       Resolved file:     None",
                    f"       Link index:        {_format_list(entry)}",
                    "       Groups:            N/A",
                    "",
                ]
                continue
            label = entry.get("label") or f"substituent{i}"
            link_str = _format_list(entry.get("link_index"))
            lines += [
                f"   [{i}] Label:             {label}",
                f"       File as written:   {entry.get('file_path_raw')}",
                f"       Resolved file:     {entry.get('file_path')}",
                f"       Link index:        {link_str}",
                f"       Groups:            "
                f"{_format_list(entry.get('groups'))}",
                "",
            ]
        return lines

    def _render_input_errors(self) -> list:
        lines = self._section("INPUT ERRORS")
        if not self.input_errors:
            lines.append(" None.")
            return lines
        for i, err in enumerate(self.input_errors, start=1):
            lines += [
                f" [{i}] Type:            {err.get('type')}",
                f"     Label:           {err.get('label')}",
                f"     File as written: {err.get('raw_path')}",
                f"     Resolved file:   {err.get('resolved_path')}",
                f"     Error type:      {err.get('error_type')}",
                f"     Reason:          {err.get('error_message')}",
                "",
            ]
        return lines

    def _render_algorithm(self) -> list:
        lines = self._section("ALGORITHM")
        min_text = _format_min_substituted_sites(self.min_substituted_sites)
        max_text = _format_max_substituted_sites(self.max_substituted_sites)
        lines += [
            f" Algorithm:               {self.algorithm_name}",
            f" Combination mode:        {self.combination_mode}",
            f" {FIELD_MIN_SUBSTITUTED_SITES}: {min_text}",
            f" {FIELD_MAX_SUBSTITUTED_SITES}: {max_text}",
            "",
            " Algorithm options:",
            "",
        ]
        for key, value in self.algorithm_options.items():
            lines.append(f"   {key + ':':<28} {value}")
        lines += [
            "",
            f" Number of processes:     {self.nprocs}",
            f" Worker timeout:          {self.timeout_seconds} seconds",
            f" {FIELD_OUTPUT_MODE + ':':<24} {self.output_mode}",
        ]
        return lines

    def _render_generation(self) -> list:
        lines = self._section("COMBINATION GENERATION")
        lines += [
            f" Skeletons loaded:        {self.loaded_skeletons}",
            f" Substituents loaded:     {self.loaded_substituents}",
            f" Attachment sites:        {self.attachment_site_count}",
            f" Total combinations:      {self.total_combinations}",
            "",
            " Combination distribution:",
            "",
            "   Skeleton                          Combinations",
            "   --------------------------------  ------------",
        ]
        for label, count in self.per_skeleton_counts:
            lines.append(f"   {label:<32}  {count}")
        return lines

    def _render_execution(self) -> list:
        lines = self._section("EXECUTION RESULTS")
        lines += [
            "   No.  Status        Time/s    Combination",
            "   ---  ------------  --------  " + "-" * 48,
        ]
        for r in self.results:
            dur = (
                f"{r.duration_seconds:.2f}"
                if r.duration_seconds is not None
                else "-"
            )
            lines.append(
                f"   {r.combination_number:>3}  "
                f"{r.execution_status:<12}  {dur:>8}  {r.label}"
            )
            if r.quality_mode is not None:
                quality = "PASS" if r.quality_ok else "FAIL"
                lines.append(
                    f"        Quality: {quality}; mode={r.quality_mode}"
                )
                if r.quality_mode == "warn" and r.quality_ok is False:
                    lines.append(
                        "        WARNING: quality checks failed; exported "
                        "hard-feasible candidate."
                    )
                elif r.quality_mode == "off":
                    lines.append(
                        "        Quality rejection and repair disabled; "
                        "metrics are informational."
                    )
                for key in (
                    "min_nonbond",
                    "n_close_20",
                    "vdw075_overlap_sum",
                ):
                    if key in r.quality_metrics:
                        lines.append(
                            f"        {key}: {r.quality_metrics[key]:.9g}"
                        )
        return lines

    def _render_failed(self) -> list:
        lines = self._section("FAILED COMBINATIONS")
        failed = [
            r for r in self.results if r.execution_status == STATUS_FAILED
        ]
        if not failed:
            lines.append(" None.")
            return lines
        for r in failed:
            dur = (
                f"{r.duration_seconds:.2f}"
                if r.duration_seconds is not None
                else "-"
            )
            lines += [
                f" [Combination {r.combination_number}]",
                "",
                f"   Label:                 {r.label}",
                f"   Failure stage:         {r.failure_stage}",
                f"   Algorithm:             {self.algorithm_name}",
                f"   Elapsed time:          {dur} seconds",
                f"   Error type:            {r.error_type}",
                f"   Reason:                {r.error_message}",
                "",
            ]
        return lines

    def _render_timed_out(self) -> list:
        lines = self._section("TIMED-OUT COMBINATIONS")
        timed = [
            r for r in self.results if r.execution_status == STATUS_TIMED_OUT
        ]
        if not timed:
            lines.append(" None.")
            return lines
        for r in timed:
            dur = (
                f"{r.duration_seconds:.2f}"
                if r.duration_seconds is not None
                else "-"
            )
            lines += [
                f" [Combination {r.combination_number}]",
                "",
                f"   Label:                 {r.label}",
                f"   Elapsed time:          {dur} seconds",
                f"   Timeout threshold:     {self.timeout_seconds} seconds",
                "",
            ]
        return lines

    def _render_write_failures(self) -> list:
        lines = self._section("OUTPUT WRITE FAILURES")
        write_failed = [
            r
            for r in self.results
            if r.execution_status == STATUS_WRITE_FAILED
        ]
        if not write_failed:
            lines.append(" None.")
            return lines
        for r in write_failed:
            lines += [
                f" [Combination {r.combination_number}]",
                "",
                f"   Label:                 {r.label}",
                f"   Output mode:           {self.output_mode}",
                f"   Target path:           {r.output_path or 'N/A'}",
                f"   Error type:            {r.error_type}",
                f"   Reason:                {r.error_message}",
                "",
            ]
        return lines

    def _render_output_structures(self, stats: dict) -> list:
        lines = self._section("OUTPUT STRUCTURES")
        lines += [
            f" {FIELD_OUTPUT_MODE + ':':<24} {self.output_mode}",
            f" {FIELD_OUTPUT_PATH + ':':<24} {self.output_location or 'N/A'}",
            f" {FIELD_STRUCTURES_WRITTEN + ':':<24} "
            f"{stats['write_succeeded']}",
            "",
        ]
        written = [
            r
            for r in self.results
            if r.execution_status == STATUS_SUCCESS and r.output_path
        ]
        if self.output_mode == "zip":
            lines += [
                " ZIP archive mapping:",
                "",
                "   Entry  Combination                               "
                "Archive member",
                "   -----  ----------------------------------------  "
                + "-" * 24,
            ]
            if not written:
                lines.append(" None.")
            for r in written:
                lines.append(
                    f"   {str(r.structure_index):>5}  {r.label:<40}  "
                    f"{r.label}.xyz"
                )
        else:
            lines += [
                " Merged output mapping:",
                "",
                "   XYZ index  Combination",
                "   ---------  " + "-" * 48,
            ]
            if not written:
                lines.append(" None.")
            for r in written:
                lines.append(f"   {str(r.structure_index):>9}  {r.label}")
        return lines

    def _render_final_summary(
        self, stats: dict, error_codes: list, exit_code: int
    ) -> list:
        lines = self._section("FINAL SUMMARY")
        failed_numbers = _numbers(self.results, STATUS_FAILED)
        timed_numbers = _numbers(self.results, STATUS_TIMED_OUT)
        write_numbers = _numbers(self.results, STATUS_WRITE_FAILED)
        lines += [
            " Combination execution:",
            "",
            f"   Total combinations:          {stats['total']}",
            f"   Generated successfully:      {stats['generated']}",
            f"   Failed:                      {stats['failed']}",
            f"   Timed out:                   {stats['timed_out']}",
            "",
            " Output delivery:",
            "",
            f"   Structures intended:         {stats['generated']}",
            f"   {FIELD_STRUCTURES_WRITTEN + ':':<28} "
            f"{stats['write_succeeded']}",
            f"   Structures not delivered:    {stats['write_failed']}",
            "",
            " Problem combination numbers:",
            "",
            f"   Failed:                      {failed_numbers}",
            f"   Timed out:                   {timed_numbers}",
            f"   Write failed:                {write_numbers}",
            "",
            f"   Input load errors:           {stats['input_errors']}",
            "",
            " Error codes:",
            "",
        ]
        if error_codes:
            for code in error_codes:
                desc = ERROR_CODE_DESCRIPTIONS.get(code, "")
                lines.append(f"   {code:<20} {desc}".rstrip())
        else:
            lines.append("   None.")
        lines += [
            "",
            f" Exit code:                     {exit_code}",
            f" Total elapsed time:            "
            f"{_format_duration(self.duration_seconds)}",
        ]
        if self.error_message:
            lines.append(
                f" Error detail:                  {self.error_message}"
            )
        lines += ["", " " + self._termination_line(exit_code)]
        return lines

    def _termination_line(self, exit_code: int) -> str:
        """Return the fixed-format final termination line."""
        ts = self.finished_at.strftime("%Y-%m-%d %H:%M:%S")
        if exit_code == 0:
            return f"{NORMAL_TERMINATION_PREFIX} at {ts}."
        return f"{ERROR_TERMINATION_PREFIX} at {ts}."


class IterateReportFile(FileMixin):
    """Dynamic plain-text reader for an Iterate ``.out`` report file.

    All properties inspect the file on disk dynamically without caching so
    same-session reruns never observe stale report state.
    """

    def __init__(self, filename: str | os.PathLike):
        self.filename = os.fspath(filename)

    @property
    def exists(self) -> bool:
        """Return whether the report file currently exists on disk."""
        return os.path.isfile(self.filepath)

    @property
    def contents(self) -> list[str]:
        """Read stripped report lines dynamically from disk (uncached)."""
        if not self.exists:
            return []
        with open(
            self.filepath, "r", encoding="utf-8", errors="replace"
        ) as handle:
            return [line.strip() for line in handle.readlines()]

    @property
    def content_lines_string(self) -> str:
        """Read full report text dynamically from disk (uncached)."""
        if not self.exists:
            return ""
        with open(
            self.filepath, "r", encoding="utf-8", errors="replace"
        ) as handle:
            return handle.read()

    @property
    def normal_termination(self) -> bool:
        """Return whether the final non-empty line marks normal completion."""
        nonempty = [line for line in self.contents if line]
        if not nonempty:
            return False
        return nonempty[-1].startswith(NORMAL_TERMINATION_PREFIX)

    @property
    def configuration_fingerprint(self) -> Optional[str]:
        """Return the recorded configuration fingerprint, or ``None``."""
        return self._non_na_field(FIELD_CONFIGURATION_FINGERPRINT)

    @property
    def output_mode(self) -> Optional[str]:
        """Return the normalized recorded output mode, or ``None``."""
        value = self._non_na_field(FIELD_OUTPUT_MODE)
        if value is None:
            return None
        try:
            return normalize_output_mode(value)
        except ValueError:
            return None

    @property
    def output_location(self) -> Optional[str]:
        """Return the recorded output path, or ``None``."""
        return self._non_na_field(FIELD_OUTPUT_PATH)

    @property
    def min_substituted_sites(self) -> Optional[int]:
        """Return the recorded minimum substituted-site bound."""
        if not self.exists:
            return None
        value = self._field_value(FIELD_MIN_SUBSTITUTED_SITES)
        if value is None:
            return 1
        parsed = int(value)
        if parsed < 1:
            raise ValueError(
                f"Invalid {FIELD_MIN_SUBSTITUTED_SITES} value: {value!r}"
            )
        return parsed

    @property
    def max_substituted_sites(self) -> Optional[int]:
        """Return the recorded maximum substituted-site bound, or ``None``."""
        if not self.exists:
            return None
        value = self._field_value(FIELD_MAX_SUBSTITUTED_SITES)
        if value is None or value.lower() == "unlimited":
            return None
        parsed = int(value)
        if parsed < 1:
            raise ValueError(
                f"Invalid {FIELD_MAX_SUBSTITUTED_SITES} value: {value!r}"
            )
        return parsed

    @property
    def structures_written(self) -> Optional[int]:
        """Return the recorded number of delivered structures."""
        if not self.exists:
            return None
        value = self._field_value(FIELD_STRUCTURES_WRITTEN)
        if value is None:
            return None
        parsed = int(value)
        if parsed < 0:
            raise ValueError(
                f"Invalid {FIELD_STRUCTURES_WRITTEN} value: {value!r}"
            )
        return parsed

    def _field_value(self, key: str) -> Optional[str]:
        prefix = f"{key}:"
        for line in self.contents:
            if line.startswith(prefix):
                return line.split(":", 1)[1].strip()
        return None

    def _non_na_field(self, key: str) -> Optional[str]:
        value = self._field_value(key)
        return None if not value or value == "N/A" else value


def _numbers(results: list, status: str) -> str:
    nums = [
        r.combination_number for r in results if r.execution_status == status
    ]
    return ", ".join(str(n) for n in nums) if nums else "None"


def _format_list(value) -> str:
    if value is None:
        return "N/A"
    if isinstance(value, (list, tuple)):
        return ", ".join(str(v) for v in value) if value else "N/A"
    if isinstance(value, set):
        return ", ".join(sorted(str(v) for v in value)) if value else "N/A"
    if isinstance(value, str):
        return value if value else "N/A"
    return str(value)


def _format_sites(entry) -> str:
    if not isinstance(entry, dict):
        return _format_list(entry)
    slots = entry.get("slots")
    if slots is not None:
        if isinstance(slots, (list, tuple, set)):
            if not slots:
                return _format_list(entry.get("link_index"))
            ordered_slots = (
                sorted(slots, key=repr) if isinstance(slots, set) else slots
            )
            parts = [
                (
                    f"group {s.get('group', 'N/A')}: "
                    f"[{_format_list(s.get('link_indices'))}]"
                    if isinstance(s, dict)
                    else str(s)
                )
                for s in ordered_slots
            ]
            return "; ".join(parts)
        return str(slots)
    return _format_list(entry.get("link_index"))


def _format_min_substituted_sites(value: Optional[int]) -> str:
    if value is None:
        return "1"
    return str(value)


def _format_max_substituted_sites(value: Optional[int]) -> str:
    if value is None:
        return "unlimited"
    return str(value)


def _format_duration(seconds: Optional[float]) -> str:
    if seconds is None:
        return "N/A"
    if seconds < 60:
        return f"{seconds:.2f} s"
    minutes, secs = divmod(seconds, 60)
    if minutes < 60:
        return f"{int(minutes)}m {secs:.1f}s"
    hours, minutes = divmod(int(minutes), 60)
    return f"{hours}h {int(minutes)}m {secs:.1f}s"


def write_report_atomically(
    path: str,
    text: str,
    *,
    job: Optional["IterateJob"] = None,
    backup_folder: Optional[str] = None,
) -> None:
    """Write ``text`` to ``path`` atomically, backing up existing report."""
    from chemsmart.jobs.iterate.output import (
        commit_output_temporary,
        open_output_temporary,
    )

    descriptor, temporary_path = open_output_temporary(path)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            descriptor = None
            handle.write(text.encode("utf-8"))
            handle.flush()
            os.fsync(handle.fileno())
        commit_output_temporary(
            temporary_path,
            path,
            job=job,
            backup_folder=backup_folder,
        )
        temporary_path = None
    finally:
        if descriptor is not None:
            try:
                os.close(descriptor)
            except OSError:
                pass
        if temporary_path is not None:
            try:
                os.remove(temporary_path)
            except OSError:
                pass
