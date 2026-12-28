"""Job labels: the names of a job's input and output files.

Every program (Gaussian, ORCA, xTB, PySCF, CREST, ...) assembles its labels
with :class:`JobLabel`, so they all follow one order::

    <base>_idx<N>_<subcommand>_<qualifiers...>

e.g. ``acid1_idx2_sp_smd_water``: input ``acid1.xyz``, structure 2 of
those selected with ``-i``, a single point in SMD water. The structure
index follows the base, so everything a job adds to its label (species,
solvent, direction) is appended after it.

A label is only ever built from its parts and never parsed back: the base
is kept as given, even when it ends in ``_idx<N>`` itself (``-l mol_idx2``
for structure 2 gives ``mol_idx2_idx2_opt``), so two different jobs never
share a name and no name has to be guessed.

Labels are also how analysis commands find the outputs a calculation wrote:
``pka analyze`` finds ``acid1_idx2_pka_A_opt`` by appending ``_pka_A_opt``
to the table basename ``acid1_idx2``. Changing how labels are assembled
changes which files those commands look for.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, replace
from typing import Optional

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
            structures; placed right after *base*.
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
    def from_cli(
        cls, *, label, append_label, source, subcommand=None, index=None
    ):
        """Build a job label from ``-l/--label``, ``-a/--append-label`` and
        the structure ``-i/--index`` selects:
        ``<name>_idx<N>_<subcommand>``.

        - ``-l``: the user's label, with the subcommand added when the
          label does not contain it, before a trailing ``_qmmm``
          (``-l mols_qmmm`` with ``opt`` gives ``mols_opt_qmmm``).
        - ``-a``: *source* followed by the appended text, in place of the
          subcommand; a structure index follows it (``acid_tag_idx2``).
        - neither: *source* followed by the subcommand.
        - *index*: the 1-based position of the structure ``-i`` selected,
          placed after the name (``acid_tag_idx2``, ``mine_idx2_opt``).
          ``None`` without ``-i``, and when ``-i`` selects several
          structures, whose jobs each take their own index.

        Raises:
            ValueError: If both ``-l`` and ``-a`` are given.
        """
        if label is not None and append_label is not None:
            raise ValueError(
                "Give either -l/--label or -a/--append-label, but not both."
            )
        return cls._from_label_options(
            label, append_label, source, subcommand
        ).indexed(index)

    @staticmethod
    def selected_index(molecule_indices):
        """The 1-based index of the one structure ``-i`` selected, else
        ``None`` (no ``-i``, or several structures)."""
        if molecule_indices is None or len(molecule_indices) != 1:
            return None
        index = molecule_indices[0]
        return None if index is None else int(index)

    @classmethod
    def _from_label_options(cls, label, append_label, source, subcommand):
        """The label ``-l``/``-a`` and *source* give, without an index."""
        # chemsmart.utils.io loads the Molecule class; import it only here.
        from chemsmart.utils.io import clean_label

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
        """Add *parts* at the end of the label."""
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
        that merely contain *old*, like ``tests``, are kept. The base,
        subcommand, qualifiers and index stay where they are.
        """

        def _replaced(text):
            if not text:
                return text
            return "_".join(new if p == old else p for p in text.split("_"))

        return replace(
            self,
            base=_replaced(self.base),
            subcommand=_replaced(self.subcommand),
            qualifiers=tuple(_replaced(q) for q in self.qualifiers),
        )

    def extended(self, text):
        """Append *text* to the last part, e.g. ``"f"`` to ``mol_irc``
        for ``mol_ircf``; with an index, ``mol_idx2_ircf``."""
        if not text:
            return self
        if self.qualifiers:
            return replace(
                self,
                qualifiers=(*self.qualifiers[:-1], self.qualifiers[-1] + text),
            )
        if self.subcommand:
            return replace(self, subcommand=self.subcommand + text)
        return replace(self, base=self.base + text)

    def indexed(self, index):
        """The label for structure *index* (1-based), or without an index
        for ``None``."""
        return replace(self, index=None if index is None else int(index))

    def __str__(self):
        index = None if self.index is None else f"idx{self.index}"
        return "_".join(
            part
            for part in (self.base, index, self.subcommand, *self.qualifiers)
            if part
        )
