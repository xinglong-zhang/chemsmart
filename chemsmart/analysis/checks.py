"""Routine checks on finished calculations before they are built upon."""

import numpy as np

from chemsmart.database.database import Database
from chemsmart.database.utils import resolve_record
from chemsmart.utils.io import (
    get_program_type_from_file,
    load_program_output,
)


class FrequencyCheck:
    """Check the number of imaginary frequencies of a stationary point.

    A minimum (``opt``) has none and a transition state (``ts``) has exactly
    one. Other job types, such as scans, have no expected number, so they are
    not checked. Only the number is checked, not whether the imaginary mode
    is the intended reaction coordinate.

    Args:
        source (str): Where the structure comes from, for messages.
        jobtype (str | None): Type of the job that produced the structure.
        molecule (Molecule): Structure to check.
        frequencies (list[float] | None): Vibrational frequencies of that
            structure in cm^-1, imaginary ones negative.
    """

    EXPECTED_IMAGINARY_FREQUENCIES = {"opt": 0, "ts": 1}
    OUTPUT_EXTENSIONS = (".log", ".out", ".h5")
    PROGRAMS = ("gaussian", "orca", "pyscf", "xtb")

    def __init__(self, source, jobtype, molecule, frequencies):
        self.source = source
        self.jobtype = jobtype
        self.molecule = molecule
        self.frequencies = self._last_table(frequencies or [])

    @classmethod
    def from_file(cls, filename, molecule, required=None):
        """Check ``molecule``, a structure read from ``filename``.

        A file that is not an output of a supported program has no job type,
        so the check does not apply to it. ``required`` is the kind of
        structure needed (``"opt"`` or ``"ts"``), whatever job produced it;
        by default it follows from the job type.
        """
        jobtype, frequencies = None, None
        if str(filename).lower().endswith(cls.OUTPUT_EXTENSIONS):
            program = get_program_type_from_file(filename)
            if program in cls.PROGRAMS:
                output = load_program_output(filename, program)
                if required is not None:
                    jobtype = required
                elif not getattr(output, "has_constrained_coordinates", False):
                    jobtype = output.jobtype
                # Frequencies describe the final structure only.
                if jobtype in cls.EXPECTED_IMAGINARY_FREQUENCIES and (
                    cls._same_geometry(molecule, output.molecule)
                ):
                    frequencies = output.vibrational_frequencies
        return cls(filename, jobtype, molecule, frequencies)

    @classmethod
    def from_database(
        cls,
        filename,
        molecule,
        record_index=None,
        record_id=None,
        structure_id=None,
        required=None,
    ):
        """Check ``molecule``, read from a CHEMSMART database.

        Frequencies belong to a record. A structure selected by its own ID
        is checked with the first record that has frequencies for it.
        """
        db = Database(filename)
        if structure_id is None:
            record = resolve_record(
                db,
                record_index=record_index,
                record_id=record_id,
                return_list=False,
            )
            return cls(
                filename,
                required or record["meta"]["jobtype"],
                molecule,
                molecule.vibrational_frequencies,
            )

        structure_id = db.get_structure_by_partial_id(structure_id)
        check = cls(filename, required, molecule, None)
        for summary in db.get_records_for_structure(structure_id):
            jobtype = required or summary["jobtype"]
            if jobtype not in cls.EXPECTED_IMAGINARY_FREQUENCIES:
                continue
            record = db.get_record(record_id=summary["record_id"])
            for structure in record["molecules"]:
                if structure["structure_id"] == structure_id:
                    check = cls(
                        filename,
                        jobtype,
                        molecule,
                        structure.get("vibrational_frequencies"),
                    )
                    if check.has_frequencies:
                        return check
        return check

    @staticmethod
    def _same_geometry(molecule, other):
        return list(molecule.symbols) == list(other.symbols) and np.allclose(
            molecule.positions, other.positions, atol=1e-5
        )

    def _last_table(self, frequencies):
        """Keep the last set when an output lists several.

        A restarted job, or one that starts from a calculated Hessian, can
        print more than one set of frequencies.
        """
        if not frequencies:
            return []
        most_modes = max(3 * self.molecule.num_atoms - 5, 1)
        if len(frequencies) <= most_modes:
            return list(frequencies)
        num_modes = most_modes - (0 if self.molecule.is_linear else 1)
        return list(frequencies[-num_modes:])

    @property
    def expected(self):
        """Expected number of imaginary frequencies, or None."""
        return self.EXPECTED_IMAGINARY_FREQUENCIES.get(self.jobtype)

    @property
    def imaginary_frequencies(self):
        return [frequency for frequency in self.frequencies if frequency < 0]

    @property
    def applies(self):
        """Whether this structure should have a known number of them."""
        return self.expected is not None and not self.molecule.is_monoatomic

    @property
    def has_frequencies(self):
        return bool(self.frequencies)

    @property
    def passed(self):
        """Whether the number is right; True if it cannot be checked."""
        if not self.applies or not self.has_frequencies:
            return True
        return len(self.imaginary_frequencies) == self.expected

    @property
    def message(self):
        """Describe a failed check, or frequencies that are missing."""
        kind = "a minimum" if self.expected == 0 else "a transition state"
        if not self.has_frequencies:
            return (
                f"No frequencies found for the structure from {self.source}, "
                f"so it is not confirmed to be {kind}."
            )
        required = (
            "no imaginary frequencies"
            if self.expected == 0
            else f"exactly {self.expected} imaginary frequency"
        )
        found = len(self.imaginary_frequencies)
        values = ", ".join(f"{f:.1f}" for f in self.imaginary_frequencies)
        return (
            f"{self.source} should be {kind} with {required}, but has {found}"
            + (f" ({values} cm^-1)." if values else ".")
        )
