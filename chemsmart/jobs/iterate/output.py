"""Incremental structure output delivery for CHEMSMART Iterate jobs."""

from __future__ import annotations

import logging
import os
import stat
import tempfile
import uuid
import zipfile
from typing import TYPE_CHECKING, BinaryIO, Optional

from chemsmart.jobs.iterate.report import (
    STAGE_WRITE,
    STATUS_SUCCESS,
    STATUS_WRITE_FAILED,
    CombinationResult,
)

if TYPE_CHECKING:
    from chemsmart.io.molecules.structure import Molecule
    from chemsmart.jobs.iterate.job import IterateJob

logger = logging.getLogger(__name__)


def _xyz_bytes(label: str, molecule: "Molecule") -> bytes:
    """Render one labelled molecule using CHEMSMART's XYZ layout."""
    lines = [f"{molecule.num_atoms}\n", f"       {label}\n"]
    lines.extend(
        f"{symbol:2s}  {position[0]:15.10f}  "
        f"{position[1]:15.10f}  {position[2]:15.10f}\n"
        for symbol, position in zip(
            molecule.chemical_symbols, molecule.positions
        )
    )
    return "".join(lines).encode("utf-8")


def open_output_temporary(path: str) -> tuple[int, str]:
    """Create a same-directory output temporary with normal file modes."""
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    try:
        existing_mode = stat.S_IMODE(os.stat(path).st_mode)
    except FileNotFoundError:
        existing_mode = None

    open_flags = (
        os.O_WRONLY
        | os.O_CREAT
        | os.O_EXCL
        | (os.O_BINARY if os.name == "nt" else 0)
    )

    while True:
        temporary_path = os.path.join(
            directory,
            f".{os.path.basename(path)}.{uuid.uuid4().hex}.tmp",
        )
        try:
            descriptor = os.open(
                temporary_path,
                open_flags,
                0o666,
            )
        except FileExistsError:
            continue
        try:
            if os.name != "nt" and existing_mode is not None:
                os.fchmod(descriptor, existing_mode)
        except Exception:
            try:
                os.close(descriptor)
            except OSError:
                pass
            try:
                os.remove(temporary_path)
            except OSError:
                pass
            raise
        return descriptor, temporary_path


def commit_output_temporary(
    temporary_path: str,
    path: str,
    *,
    job: Optional["IterateJob"] = None,
    backup_folder: Optional[str] = None,
) -> None:
    """Back up an existing target file if needed and atomically replace it."""
    backed_up = False
    backup_path: Optional[str] = None

    if job is not None and os.path.exists(path):
        target_backup_folder = backup_folder or job.create_backup_folder_name()
        backup_path = os.path.join(
            target_backup_folder, os.path.basename(os.path.abspath(path))
        )
        if not os.path.exists(backup_path):
            job.backup_file(path, folder=target_backup_folder, remove=True)
            backed_up = True
            logger.warning(
                "Backed up existing file %s to %s before overwrite.",
                path,
                backup_path,
            )

    try:
        os.replace(temporary_path, path)
    except OSError:
        if (
            backed_up
            and backup_path is not None
            and os.path.exists(backup_path)
            and not os.path.exists(path)
        ):
            try:
                os.replace(backup_path, path)
            except OSError:
                logger.debug(
                    "Failed to roll back backed-up file %s -> %s",
                    backup_path,
                    path,
                    exc_info=True,
                )
        raise


class IterateOutputWriter:
    """Spool and atomically deliver Iterate structures as merged XYZ or ZIP.

    Both ``merged`` and ``zip`` modes serialize successful molecules into an
    incremental binary spool so ``Molecule`` instances are released
    immediately, then assemble the final output strictly in original
    ``combination_number`` order inside :meth:`finalize` and commit it
    atomically.
    """

    def __init__(
        self, job: "IterateJob", backup_folder: Optional[str] = None
    ) -> None:
        self.job = job
        self.backup_folder = backup_folder
        self._spool: Optional[BinaryIO] = None
        self._spool_path: Optional[str] = None
        self._blocks: dict[int, tuple[int, int]] = {}
        self._claimed_entries: set[str] = set()

    def consume(self, result: CombinationResult) -> None:
        """Serialize one successful result into the spool and free molecule."""
        if (
            result.execution_status != STATUS_SUCCESS
            or result.molecule is None
        ):
            return

        output_path = self.job.outputfile
        molecule = result.molecule
        try:
            entry_name: Optional[str] = None
            if self.job.output_mode == "zip":
                entry_name = f"{result.label}.xyz"
                if entry_name in self._claimed_entries:
                    raise ValueError(
                        f"Duplicate ZIP archive entry '{entry_name}' within "
                        "this run."
                    )
            content = _xyz_bytes(result.label, molecule)
            self._write_spool(result, content)
            if entry_name is not None:
                self._claimed_entries.add(entry_name)
        except Exception as error:
            self._mark_write_failed(result, error, output_path)
        finally:
            result.molecule = None

    def finalize(self, results: list[CombinationResult]) -> list[str]:
        """Assemble spooled structures in combination order and commit."""
        ordered_candidates = sorted(
            (
                result
                for result in results
                if result.execution_status == STATUS_SUCCESS
                and result.combination_number in self._blocks
            ),
            key=lambda item: item.combination_number,
        )
        if not self._blocks or not ordered_candidates:
            self.abort()
            return []

        output_path = self.job.outputfile
        temporary_path: Optional[str] = None
        descriptor: Optional[int] = None
        written_results: list[CombinationResult] = []

        try:
            assert self._spool is not None
            self._spool.flush()
            os.fsync(self._spool.fileno())
            descriptor, temporary_path = open_output_temporary(output_path)
            with os.fdopen(descriptor, "wb") as raw_output:
                descriptor = None
                if self.job.output_mode == "zip":
                    with zipfile.ZipFile(
                        raw_output,
                        mode="w",
                        compression=zipfile.ZIP_DEFLATED,
                        compresslevel=1,
                    ) as archive:
                        for result in ordered_candidates:
                            content = self._read_spool_block(
                                result.combination_number
                            )
                            archive.writestr(f"{result.label}.xyz", content)
                            written_results.append(result)
                else:
                    for result in ordered_candidates:
                        content = self._read_spool_block(
                            result.combination_number
                        )
                        raw_output.write(content)
                        written_results.append(result)
                raw_output.flush()
                os.fsync(raw_output.fileno())

            if not written_results:
                return []

            commit_output_temporary(
                temporary_path,
                output_path,
                job=self.job,
                backup_folder=self.backup_folder,
            )
            temporary_path = None
        except Exception as error:
            for result in results:
                if result.execution_status == STATUS_SUCCESS:
                    self._mark_write_failed(result, error, output_path)
            return []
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
            self.abort()

        for index, result in enumerate(written_results, start=1):
            result.output_path = output_path
            result.structure_index = index
        return [output_path]

    def remove_stale_output(self) -> bool:
        """Back up and remove a stale target .xyz/.zip output if present."""
        output_path = self.job.outputfile
        if not os.path.exists(output_path):
            return False
        target_folder = (
            self.backup_folder or self.job.create_backup_folder_name()
        )
        backup_path = os.path.join(
            target_folder, os.path.basename(os.path.abspath(output_path))
        )
        self.job.backup_file(output_path, folder=target_folder, remove=True)
        logger.warning(
            "Backed up stale output file %s to %s after 0-combination run.",
            output_path,
            backup_path,
        )
        return True

    def abort(self) -> None:
        """Discard uncommitted temporary spool data."""
        if self._spool is not None:
            try:
                self._spool.close()
            except OSError:
                pass
            self._spool = None
        if self._spool_path is not None:
            try:
                os.remove(self._spool_path)
            except OSError:
                pass
            self._spool_path = None
        self._blocks.clear()
        self._claimed_entries.clear()

    def _read_spool_block(self, combination_number: int) -> bytes:
        assert self._spool is not None
        offset, length = self._blocks[combination_number]
        self._spool.seek(offset)
        content = self._spool.read(length)
        if len(content) != length:
            raise OSError(
                "Incomplete temporary XYZ block for combination "
                f"{combination_number}."
            )
        return content

    def _write_spool(self, result: CombinationResult, content: bytes) -> None:
        if result.combination_number in self._blocks:
            raise ValueError(
                "Duplicate combination number "
                f"{result.combination_number} in output spool."
            )
        spool = self._ensure_spool()
        offset = spool.tell()
        try:
            spool.write(content)
        except Exception:
            try:
                spool.seek(offset)
                spool.truncate()
            except OSError:
                pass
            raise
        self._blocks[result.combination_number] = (offset, len(content))

    def _ensure_spool(self) -> BinaryIO:
        if self._spool is not None:
            return self._spool
        output_path = self.job.outputfile
        directory = os.path.dirname(os.path.abspath(output_path))
        os.makedirs(directory, exist_ok=True)
        descriptor, spool_path = tempfile.mkstemp(
            prefix=f".{os.path.basename(output_path)}.",
            suffix=".spool",
            dir=directory,
        )
        try:
            self._spool = os.fdopen(descriptor, "w+b")
        except Exception:
            try:
                os.close(descriptor)
            except OSError:
                pass
            try:
                os.remove(spool_path)
            except OSError:
                pass
            raise
        self._spool_path = spool_path
        return self._spool

    @staticmethod
    def _mark_write_failed(
        result: CombinationResult,
        error: Exception,
        output_path: Optional[str] = None,
    ) -> None:
        result.execution_status = STATUS_WRITE_FAILED
        result.failure_stage = STAGE_WRITE
        result.error_type = type(error).__name__
        result.error_message = str(error)
        if output_path is not None:
            result.output_path = output_path
