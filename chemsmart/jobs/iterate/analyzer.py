"""Lightweight base analyzer contract for Iterate structure generation."""

from __future__ import annotations

import logging
import numbers
from abc import ABC, abstractmethod
from typing import TYPE_CHECKING, Optional, Sequence, Tuple

from chemsmart.utils.iterate import normalize_atom_index
from chemsmart.utils.periodictable import PeriodicTable

if TYPE_CHECKING:
    from chemsmart.io.molecules.structure import Molecule

logger = logging.getLogger(__name__)

# One substituent attachment passed to an analyzer builder:
# (substituent, skeleton_link_index, substituent_link_index), with 1-based
# link indices.
SubstituentAssignment = Tuple["Molecule", int, int]


class IterateAnalyzer(ABC):
    """Abstract base class for Iterate substituent-placement analyzers.

    Normalizes 1-based ``(substituent, skeleton_link, substituent_link)``
    assignments to 0-based indices once in :meth:`__init__`, initializes
    per-run ``quality_details``, and centralizes frozen-atom merging and
    product electronic-state derivation.
    """

    def __init__(
        self,
        skeleton: Optional["Molecule"],
        substituents: Sequence[SubstituentAssignment],
        options: Optional[dict[str, object]] = None,
    ):
        self.skeleton = skeleton
        raw_substituents = list(substituents or ())
        normalized_substituents: list[tuple["Molecule", int, int]] = []
        if raw_substituents:
            if skeleton is None:
                raise ValueError(
                    "skeleton cannot be None when substituents are provided."
                )
            skeleton_atom_count = len(skeleton)
            for (
                substituent,
                skeleton_link_index,
                substituent_link_index,
            ) in raw_substituents:
                if substituent is None:
                    raise ValueError("substituent cannot be None.")
                normalized_substituents.append(
                    (
                        substituent,
                        normalize_atom_index(
                            skeleton_link_index, max_index=skeleton_atom_count
                        )
                        - 1,
                        normalize_atom_index(
                            substituent_link_index, max_index=len(substituent)
                        )
                        - 1,
                    )
                )
        self.substituents = normalized_substituents
        self.options: dict[str, object] = dict(options or {})
        self.quality_details: dict[str, object] = {}

    @abstractmethod
    def run(self) -> Optional["Molecule"]:
        """Assemble and optimize the combined skeleton + substituents."""

    def _merge_frozen(self) -> Optional[list]:
        """Merge skeleton and substituent frozen-atom flags."""
        skeleton_frozen = self.skeleton.frozen_atoms
        substituent_frozens = [
            substituent.frozen_atoms for substituent, _, _ in self.substituents
        ]
        if skeleton_frozen is None and all(
            frozen is None for frozen in substituent_frozens
        ):
            return None
        merged = list(
            skeleton_frozen
            if skeleton_frozen is not None
            else [0] * len(self.skeleton)
        )
        for (substituent, _, _), frozen in zip(
            self.substituents, substituent_frozens
        ):
            merged.extend(
                frozen if frozen is not None else [0] * len(substituent)
            )
        return merged

    def _resolve_electronic_state(
        self, symbols: Sequence[str]
    ) -> tuple[Optional[int], Optional[int]]:
        """Derive ``(charge, multiplicity)`` from fragment states."""
        fragments = [
            self.skeleton,
            *(substituent for substituent, _, _ in self.substituents),
        ]

        charges = [fragment.charge for fragment in fragments]
        for fragment_charge in charges:
            if fragment_charge is None:
                continue
            if isinstance(fragment_charge, bool) or not isinstance(
                fragment_charge, numbers.Integral
            ):
                raise ValueError(
                    f"Fragment charge must be None or an integer; "
                    f"got {fragment_charge!r}."
                )

        if all(fragment_charge is None for fragment_charge in charges):
            charge: Optional[int] = None
        elif all(fragment_charge is not None for fragment_charge in charges):
            charge = int(self.skeleton.charge) + sum(
                int(substituent.charge)
                for substituent, _, _ in self.substituents
            )
        else:
            logger.warning(
                "Cannot derive product charge from mixed known and unknown "
                "fragment charges %s; setting product charge to None.",
                charges,
            )
            charge = None

        multiplicities = [fragment.multiplicity for fragment in fragments]
        for mult in multiplicities:
            if mult is None:
                continue
            if (
                isinstance(mult, bool)
                or not isinstance(mult, numbers.Integral)
                or int(mult) < 1
            ):
                raise ValueError(
                    f"Fragment multiplicity must be None or an integer >= 1; "
                    f"got {mult!r}."
                )

        if any(int(mult) > 1 for mult in multiplicities if mult is not None):
            logger.warning(
                "Cannot infer combined spin state when any fragment has "
                "multiplicity > 1 (%s); setting product multiplicity to None.",
                multiplicities,
            )
            multiplicity: Optional[int] = None
        elif all(
            mult is not None and int(mult) == 1 for mult in multiplicities
        ):
            multiplicity = 1
        else:
            multiplicity = None

        if charge is not None and multiplicity is not None:
            periodic_table = PeriodicTable()
            sum_z = sum(
                periodic_table.to_atomic_number(
                    symbol
                    if symbol in periodic_table.PERIODIC_TABLE
                    else periodic_table.to_element(symbol)
                )
                for symbol in symbols
            )
            electron_count = sum_z - charge
            if electron_count < 0 or (electron_count % 2) != (
                (multiplicity - 1) % 2
            ):
                logger.warning(
                    "Derived electronic state (charge=%d, multiplicity=%d) is "
                    "inconsistent with electron count %d (sum_Z=%d); setting "
                    "product multiplicity to None.",
                    charge,
                    multiplicity,
                    electron_count,
                    sum_z,
                )
                multiplicity = None

        return charge, multiplicity

    def _build_product_molecule(
        self,
        positions,
        symbols: Optional[Sequence[str]] = None,
    ) -> "Molecule":
        """Construct the combined :class:`Molecule` with derived metadata."""
        from chemsmart.io.molecules.structure import Molecule

        if symbols is None:
            resolved_symbols = list(self.skeleton.chemical_symbols)
            for substituent, _, _ in self.substituents:
                resolved_symbols.extend(substituent.chemical_symbols)
        else:
            resolved_symbols = list(symbols)

        charge, multiplicity = self._resolve_electronic_state(resolved_symbols)
        return Molecule(
            symbols=resolved_symbols,
            positions=positions,
            charge=charge,
            multiplicity=multiplicity,
            frozen_atoms=self._merge_frozen(),
        )
