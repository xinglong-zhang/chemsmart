"""Job labels: the names of a job's input and output files.

Every program (Gaussian, ORCA, xTB, PySCF, CREST, ...) assembles its labels
with :class:`JobLabel`, so they all follow one order::

    <base>_<subcommand>_<qualifiers...>_idx<N>

e.g. ``acid1_sp_smd_water_idx2``: input ``acid1.xyz``, a single point in
SMD water, for the second structure selected with ``-i``. The structure
index always comes last.

Labels are also how analysis commands find the outputs a calculation wrote
(e.g. ``pka analyze`` finds ``acid1_pka_A_opt`` from ``acid1_pka_HA_opt``),
so changing how labels are assembled changes which files those commands
look for.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, replace
from typing import Optional

_INDEX_SUFFIX = re.compile(r"_idx(\d+)$")
_QMMM = "qmmm"


@dataclass(frozen=True)
class JobLabel:
    """A job label, kept as parts until it is turned into text.

    Attributes:
        base: Name of the input, e.g. ``acid1`` or ``mols_SID-4``, or a
            label the user gave.
        subcommand: The job type, e.g. ``opt`` or ``sp``.
        qualifiers: Further parts in order, e.g. ``("smd_water",)``.
        index: 1-based structure index when ``-i`` selects several
            structures; always last.
    """

    base: str
    subcommand: Optional[str] = None
    qualifiers: tuple[str, ...] = ()
    index: Optional[int] = None

    # ------------------------------------------------------------------
    # Building a label from the command line
    # ------------------------------------------------------------------

    @staticmethod
    def source_name(
        filename=None,
        *,
        ccdc=None,
        structure_id=None,
        record_id=None,
        record_index=None,
        molecule_id=None,
        default="output",
    ):
        """Name the input a label is built from.

        The file stem, ``ccdc_<number>`` or *default*, followed by the
        first given CHEMSMART database identifier (``_SID-``, ``_RID-``,
        ``_RI-`` or ``_MID-``).
        """
        if filename:
            name = os.path.splitext(os.path.basename(str(filename)))[0]
        elif ccdc:
            name = f"ccdc_{ccdc}"
        else:
            name = default
        for tag, value in (
            ("SID", structure_id),
            ("RID", record_id),
            ("RI", record_index),
            ("MID", molecule_id),
        ):
            if value is not None:
                return f"{name}_{tag}-{value}"
        return name

    @classmethod
    def from_cli(cls, *, label, append_label, source, subcommand=None):
        """Build a job label from ``-l/--label`` and ``-a/--append-label``.

        - ``-l``: the user's label, with the subcommand added when the
          label does not contain it, before a trailing ``_qmmm``
          (``-l mols_qmmm`` with ``opt`` gives ``mols_opt_qmmm``).
        - ``-a``: *source* followed by the appended text, which replaces
          the subcommand.
        - neither: *source* followed by the subcommand.

        Raises:
            ValueError: If both ``-l`` and ``-a`` are given.
        """
        # chemsmart.utils.io loads the Molecule class; import it only here.
        from chemsmart.utils.io import clean_label

        if label is not None and append_label is not None:
            raise ValueError(
                "Give either -l/--label or -a/--append-label, but not both."
            )
        if label is not None:
            label = clean_label(label)
            if not subcommand or subcommand in label:
                return cls(base=label)
            base, qmmm, rest = label.rpartition(f"_{_QMMM}")
            if qmmm and not rest:
                return cls(
                    base=base, subcommand=subcommand, qualifiers=(_QMMM,)
                )
            return cls(base=label, subcommand=subcommand)
        if append_label is not None:
            return cls(base=clean_label(f"{source}_{append_label}"))
        return cls(base=clean_label(source), subcommand=subcommand)

    # ------------------------------------------------------------------
    # Reading a label back
    # ------------------------------------------------------------------

    @classmethod
    def parse(cls, name):
        """Read a label as text: everything but a trailing ``_idx<N>`` is
        the base. ``"acid1_pka_HA_opt_idx2"`` gives base
        ``acid1_pka_HA_opt`` and index 2."""
        name = str(name)
        match = _INDEX_SUFFIX.search(name)
        if match is None:
            return cls(base=name)
        return cls(base=name[: match.start()], index=int(match.group(1)))

    # ------------------------------------------------------------------
    # Deriving labels
    # ------------------------------------------------------------------

    @property
    def stem(self):
        """The label without its structure index."""
        return "_".join(
            part
            for part in (self.base, self.subcommand, *self.qualifiers)
            if part
        )

    def with_parts(self, *parts):
        """Add *parts* before the structure index."""
        return replace(
            self, qualifiers=(*self.qualifiers, *(p for p in parts if p))
        )

    def qualified(self, *parts):
        """Add each of *parts* the label does not already contain.

        Applying this twice gives the same label, which an array task
        relies on when it replays its final label and the command
        qualifies it again.
        """
        missing = [p for p in parts if p and not self.contains(p)]
        return self.with_parts(*missing)

    def contains(self, part):
        """Whether *part* (e.g. ``"gas_phase"``) appears as whole
        ``_``-separated parts of the label, ignoring the index."""
        return f"_{part}_" in f"_{self.stem}_"

    def replace_part(self, old, new):
        """Replace each whole ``_``-separated part equal to *old*.

        ``acid_ts`` gives ``acid_optts`` for ``("ts", "optts")``; parts
        that merely contain *old*, like ``tests``, are kept.
        """
        parts = [new if part == old else part for part in self.stem.split("_")]
        return JobLabel(base="_".join(parts), index=self.index)

    def indexed(self, index):
        """The label for structure *index* (1-based), or without an index
        for ``None``."""
        return replace(self, index=None if index is None else int(index))

    def __str__(self):
        if self.index is None:
            return self.stem
        return f"{self.stem}_idx{self.index}"
