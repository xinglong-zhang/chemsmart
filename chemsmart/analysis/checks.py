"""Routine checks on finished calculations before they are built upon."""

import re

import numpy as np

from chemsmart.database.database import Database
from chemsmart.database.utils import resolve_record
from chemsmart.utils.io import (
    get_program_type_from_file,
    load_program_output,
)
from chemsmart.utils.repattern import qmmm_route_pattern


class FrequencyCheck:
    """Check the number of frequencies of a structure.

    Two numbers are checked:

    - All frequencies: 3N-6 for N atoms, or 3N-5 for a linear molecule. Both
      are accepted, since programs differ on when a nearly linear molecule
      counts as linear. Frozen atoms leave three per free atom.
    - Imaginary frequencies: none for a minimum (``opt``) and exactly one for
      a transition state (``ts``). Other job types, such as scans, have no
      expected number. Whether the imaginary mode is the intended reaction
      coordinate is not checked.

    Args:
        source (str): Where the structure comes from, for messages.
        jobtype (str | None): Type of the job that produced the structure.
        molecule (Molecule): Structure to check.
        frequencies (list[float] | None): Vibrational frequencies of that
            structure in cm^-1, imaginary ones negative.
        num_frozen_atoms (int | None): Atoms held fixed in the frequency
            calculation. None if this is not known; fewer frequencies than
            expected are then accepted.
    """

    EXPECTED_IMAGINARY_FREQUENCIES = {"opt": 0, "ts": 1}
    OUTPUT_EXTENSIONS = (".log", ".out", ".h5")
    PROGRAMS = ("gaussian", "orca", "pyscf", "xtb")

    def __init__(
        self, source, jobtype, molecule, frequencies, num_frozen_atoms=0
    ):
        self.source = source
        self.jobtype = jobtype
        self.molecule = molecule
        self.frequencies = list(frequencies or [])
        self.num_frozen_atoms = num_frozen_atoms

    @classmethod
    def from_file(cls, filename, molecule, required=None):
        """Check ``molecule``, a structure read from ``filename``.

        A file that is not an output of a supported program has no job type,
        so the check does not apply to it. ``required`` is the kind of
        structure needed (``"opt"`` or ``"ts"``), whatever job produced it;
        by default it follows from the job type.
        """
        program = None
        if str(filename).lower().endswith(cls.OUTPUT_EXTENSIONS):
            program = get_program_type_from_file(filename)
        if program not in cls.PROGRAMS:
            return cls(filename, None, molecule, None)

        output = load_program_output(filename, program)
        jobtype = required
        if required is None and not getattr(
            output, "has_constrained_coordinates", False
        ):
            jobtype = output.jobtype
        # Frequencies describe the final structure only.
        if jobtype in cls.EXPECTED_IMAGINARY_FREQUENCIES and (
            cls._same_geometry(molecule, output.molecule)
        ):
            return cls.from_output(output, molecule, filename, jobtype)
        return cls(filename, jobtype, molecule, None)

    @classmethod
    def from_output(cls, output, molecule, source, jobtype=None):
        """Check ``molecule`` with the frequencies in a parsed ``output``."""
        return cls(
            source,
            jobtype or output.jobtype,
            molecule,
            output.vibrational_frequencies,
            cls.frozen_atoms_in(output),
        )

    @staticmethod
    def frozen_atoms_in(output):
        """Number of atoms an output held fixed, or None if unknown.

        A QM/MM calculation can leave out atoms without listing them as
        frozen.
        """
        if re.search(qmmm_route_pattern, output.route_string or ""):
            return None
        frozen = getattr(output, "frozen_coordinate_indices", None)
        frozen = frozen or getattr(output, "frozen_atoms", None)
        return len(frozen or [])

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
                num_frozen_atoms=None,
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
                        num_frozen_atoms=None,
                    )
                    if check.has_frequencies:
                        return check
        return check

    @staticmethod
    def _same_geometry(molecule, other):
        return list(molecule.symbols) == list(other.symbols) and np.allclose(
            molecule.positions, other.positions, atol=1e-5
        )

    @property
    def number_of_frequencies(self):
        return len(self.frequencies)

    @property
    def number_of_imaginary_frequencies(self):
        return len(self.imaginary_frequencies)

    @property
    def possible_numbers(self):
        """Numbers of frequencies that this structure can have."""
        num_atoms = self.molecule.num_atoms
        if num_atoms == 1:
            return {0}
        full = {max(3 * num_atoms - 6, 1), 3 * num_atoms - 5}
        if self.molecule.translation_vectors is not None:
            full.add(3 * num_atoms - 3)  # a crystal does not rotate
        if self.num_frozen_atoms:
            full.add(3 * (num_atoms - self.num_frozen_atoms))
        return full

    @property
    def has_too_many_frequencies(self):
        return self.number_of_frequencies > max(self.possible_numbers)

    @property
    def has_all_frequencies(self):
        """Whether the total number is right; True if there are none."""
        if not self.has_frequencies:
            return True
        if self.num_frozen_atoms is None:
            return not self.has_too_many_frequencies
        return self.number_of_frequencies in self.possible_numbers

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
        return self.number_of_frequencies > 0

    @property
    def passed(self):
        """Whether both numbers are right; True if they cannot be checked."""
        if not self.applies or not self.has_frequencies:
            return True
        return (
            self.has_all_frequencies
            and self.number_of_imaginary_frequencies == self.expected
        )

    @property
    def message(self):
        """Describe a failed check, or frequencies that are missing."""
        if not self.has_all_frequencies:
            numbers = " or ".join(map(str, sorted(self.possible_numbers)))
            return (
                f"{self.source} has {self.number_of_frequencies} frequencies for "
                f"{self.molecule.num_atoms} atoms, but {numbers} are expected."
            )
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
        values = ", ".join(f"{f:.1f}" for f in self.imaginary_frequencies)
        return (
            f"{self.source} should be {kind} with {required}, but has "
            f"{self.number_of_imaginary_frequencies}"
            + (f" ({values} cm^-1)." if values else ".")
        )
