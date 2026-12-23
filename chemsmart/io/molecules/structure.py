import ast
import copy
import hashlib
import inspect
import logging
import os
import re
import tempfile
from contextlib import contextmanager
from functools import lru_cache

import networkx as nx
import numpy as np
from ase import units
from ase.io import read as ase_read
from ase.io.formats import UnknownFileTypeError
from ase.symbols import Symbols
from rdkit import Chem
from rdkit.Chem import (
    Descriptors,
    Descriptors3D,
    rdchem,
    rdDetermineBonds,
    rdMolHash,
)
from rdkit.Geometry import Point3D
from scipy.spatial.distance import cdist

from chemsmart.io.molecules import get_bond_cutoff
from chemsmart.utils.geometry import canonicalize_positions, is_collinear
from chemsmart.utils.periodictable import PeriodicTable as pt
from chemsmart.utils.repattern import (
    gaussian_fragment_id_pattern,
    gaussian_mm_element_type_charge_neg_pattern,
    gaussian_mm_element_type_charge_pos_pattern,
)
from chemsmart.utils.utils import file_cache, string2index_1based

p = pt()

logger = logging.getLogger(__name__)

# Default buffers (Angstrom) added to covalent radii in Molecule.to_graph().
# Bond orders scale with the cutoff, so raising the order buffer would change
# existing orders. Long bonds to non-hydrogen atoms, such as C-F at 1.38-1.40,
# are therefore detected with a separate, larger buffer.
GRAPH_BOND_ORDER_BUFFER = 0.05
GRAPH_CONNECTIVITY_BUFFER = 0.2

# Extensions that must use ASE (Open Babel either cannot read them or
# silently drops cell / PBC information). Kept as a module-level set so
# callers and tests can inspect the skip-list.
ASE_ONLY_EXTENSIONS = frozenset(
    {
        "traj",
        "db",
        "cif",
        "cfg",
        "vasp",
        "poscar",
        "contcar",
        "gen",
        "cell",
        "castep",
        "xsf",
        "extxyz",
    }
)


class Molecule:
    """Class to represent a molcular structure.

    Parameters:

    symbols: a list of symbols.
    positions: a numpy array of atomic positions
        The shape of the array should be (n, 3) where n is the number
        of atoms in the molecule.
    charge: integer
        The charge of the molecule.
    multiplicity: integer
        The multiplicity of the molecule.
    frozen_atoms: list of integers, one for each
    atom, indicating which atoms are frozen.
        Follows Gaussian input file format where -1 denotes frozen atoms
        and 0 denotes relaxed atoms.
    pbc_conditions: list of integers
        The periodic boundary conditions for the molecule.
    translation_vectors: list of lists
        The translation vectors for the molecule.
    energy: float
        The energy of the molecule in Hartree.
    forces: numpy array
        The forces on the atoms in the molecule in Hartree/Bohr.
    velocities: numpy array
        The velocities of the atoms in the molecule.
    qm high/medium/low_level_atoms：list of integers to define QM/MM layers
        The atoms that are treated at the high/medium/low level of theory.
    bonded_atoms: list of tuples of integers
        Covalent atom pairs that cross QM/MM layer boundaries (1-based).
        If omitted, pairs are assigned from ``to_graph`` connectivity.
    scale factors: a dictionary of scale factors for QM/MM calculations,
        where the key is the bonded atom pair indices and the value is
        a list of scale factors for (low, medium, high).
    structure_index_in_file: int | None
        1-based index of this structure within the source file,
        if applicable.
    rotational_symmetry_number: int | None
        Rotational symmetry number of the molecule
        (from thermochemistry or parser), if available.
    mulliken_atomic_charges: dict[str, float] | None
        Per-atom Mulliken charges keyed like "O1", "C2" (1-indexed),
        if available.
    mulliken_spin_densities: dict[str, float] | None
        Per-atom Mulliken spin densities (same keys as mulliken_atomic_charges),
        if available.
    is_optimized_structure: bool | None
        Whether this structure corresponds to an optimized step/
        final optimized geometry.
    dipole_moment: numpy array | None
        Dipole moment [X, Y, Z] components in Debye, if available.
    dipole_moment_magnitude: float | None
        Total dipole moment magnitude in Debye, if available.
    rotational_constants: numpy array | None
        Rotational constants [A, B, C] in Hz, if available.
    point_group: str | None
        Molecular point group string (e.g. "CS", "C2V"), if available.
    info: dict
        A dictionary containing additional information about the molecule.
    dataset_source and dataset properties: optional
        Original dataset fields and values, in their source units.
    twod_descriptors: dict
        The full set of RDKit 2D descriptors for a molecule.
    threed_descriptors: dict
        RDKit descriptors derived from a molecule's 3D structure.
    sterimol_parameter: dict | None
        Latest result of calculate_sterimol_parameters() (L, B1, B5, pos),
        or None if not calculated yet.
    """

    def __init__(
        self,
        symbols=None,
        positions=None,
        charge=None,
        multiplicity=None,
        frozen_atoms=None,
        pbc_conditions=None,
        translation_vectors=None,
        energy=None,
        forces=None,
        velocities=None,
        vibrational_frequencies=None,
        vibrational_reduced_masses=None,
        vibrational_force_constants=None,
        vibrational_ir_intensities=None,
        vibrational_mode_symmetries=None,
        vibrational_modes=None,
        structure_index_in_file=None,
        rotational_symmetry_number=None,
        mulliken_atomic_charges=None,
        mulliken_spin_densities=None,
        is_optimized_structure=None,
        dipole_moment=None,
        dipole_moment_magnitude=None,
        rotational_constants=None,
        point_group=None,
        info=None,
        dataset_source=None,
        id=None,
        A=None,
        B=None,
        C=None,
        mu=None,
        alpha=None,
        homo=None,
        lumo=None,
        gap=None,
        r2=None,
        zpve=None,
        U0=None,
        U=None,
        H=None,
        G=None,
        Cv=None,
        atomization=None,
        dipole=None,
        inds=None,
    ):
        """
        Initialize molecular structure with atomic and quantum properties.
        """
        self.symbols = symbols
        self._positions = positions
        self.charge = charge
        self.multiplicity = multiplicity
        self.frozen_atoms = frozen_atoms
        self.pbc_conditions = pbc_conditions
        self.translation_vectors = translation_vectors
        self._energy = energy
        self.forces = forces
        self.velocities = velocities
        if info is None:
            # initialise info as empty dict if it is None
            info = dict()
        self.info = info
        # Dataset values retain their source units.
        self.dataset_source = dataset_source
        self.id = id
        self.A = A
        self.B = B
        self.C = C
        self.mu = mu
        self.alpha = alpha
        self.homo = homo
        self.lumo = lumo
        self.gap = gap
        self.r2 = r2
        self.zpve = zpve
        self.U0 = U0
        self.U = U
        self.H = H
        self.G = G
        self.Cv = Cv
        self.atomization = atomization
        self.dipole = dipole
        self.inds = inds
        self.structure_index_in_file = structure_index_in_file
        self._num_atoms = len(self.symbols)
        self.rotational_symmetry_number = rotational_symmetry_number
        self.is_optimized_structure = is_optimized_structure
        self.mulliken_atomic_charges = mulliken_atomic_charges
        self.mulliken_spin_densities = mulliken_spin_densities
        self.dipole_moment = dipole_moment  # np.array([x, y, z]) in Debye
        self.dipole_moment_magnitude = (
            dipole_moment_magnitude  # float in Debye
        )
        self.rotational_constants = rotational_constants
        self.point_group = point_group
        self._sterimol = None

        # Define bond order classification multipliers (avoiding redundancy)
        # use the relationship between bond orders and bond
        # lengths from J. Phys. Chem. 1959, 63, 8, 1346
        #                 1/Ls^3 : 1/Ld^3 : 1/Lt^3 = 2 : 3 : 4
        # From experimental data, the aromatic
        # bond length in benzene is ~1.39 Å,
        # which is between single (C–C, ~1.54
        # Å) and double (C=C, ~1.34 Å) bonds.
        # Interpolate the aromatic bond length as L_ar ≈ L_s × (4/5)**1/3
        self.bond_length_multipliers = {
            "single": 1.0,
            "aromatic": (4 / 5) ** (1.0 / 3),  # Aromatic bond approximation
            "double": (2 / 3) ** (1.0 / 3),
            "triple": (1 / 2) ** (1.0 / 3),
        }

        # Validate essential molecular data
        if self.symbols is None or self.positions is None:
            raise ValueError(
                "Molecule must have symbols and positions defined."
            )

        # Ensure non-empty structure
        if len(self.symbols) == 0:
            raise ValueError("The number of symbols should not be empty!")

        # Validate symbols-positions consistency
        if len(self.symbols) != len(self.positions):
            logger.debug(f"Number of symbols: {len(self.symbols)}")
            logger.debug(f"Number of positions: {len(self.positions)}")
            logger.debug(f"Symbols: {self.symbols}")
            logger.debug(f"Positions: {self.positions}")
            raise ValueError(
                "The number of symbols and positions should be the same!"
            )

        self.vibrational_frequencies = (
            []
            if vibrational_frequencies is None
            else list(vibrational_frequencies)
        )
        self.vibrational_reduced_masses = (
            []
            if vibrational_reduced_masses is None
            else list(vibrational_reduced_masses)
        )
        self.vibrational_force_constants = (
            []
            if vibrational_force_constants is None
            else list(vibrational_force_constants)
        )
        self.vibrational_ir_intensities = (
            []
            if vibrational_ir_intensities is None
            else list(vibrational_ir_intensities)
        )
        self.vibrational_mode_symmetries = (
            []
            if vibrational_mode_symmetries is None
            else list(vibrational_mode_symmetries)
        )
        # modes is a list of (num_atoms x 3) arrays; keep as-is if provided
        self.vibrational_modes = (
            [] if vibrational_modes is None else vibrational_modes
        )

    def __len__(self):
        """
        Return the number of atoms in the molecule.
        """
        return len(self.chemical_symbols)

    def __getitem__(self, idx):
        """
        Get subset of molecule using 1-based indexing.

        Interprets the input idx as 1-based
        indices by index adjustment (i - 1).
        The method assumes that idx contains 1-based indices (e.g., [1, 2, 3]),
        so it subtracts 1 to convert them to Python's zero-based indexing.
        """
        symbols = [self.symbols[i - 1] for i in idx]
        positions = [self.positions[i - 1] for i in idx]
        return type(self)(symbols=symbols, positions=positions)

    @property
    def energy(self):
        """
        Total molecular energy in Hartree.
        """
        return self._energy

    @energy.setter
    def energy(self, value):
        """
        Set the molecular energy.
        """
        self._energy = value

    @property
    def positions(self):
        return self._positions

    @positions.setter
    def positions(self, value):
        arr = np.asarray(value, dtype=float)
        if arr.ndim != 2 or arr.shape[1] != 3:
            raise ValueError(f"positions must be (N, 3); got {arr.shape}")
        # store a copy to avoid accidental aliasing
        self._positions = arr.copy()
        # geometry-dependent result is no longer valid
        self._sterimol = None

    @property
    def empirical_formula(self):
        """
        Empirical chemical formula using Hill notation.
        """
        return Symbols.fromsymbols(self.symbols).get_chemical_formula(
            mode="hill", empirical=True
        )

    @property
    def elements(self):
        return sorted(set(self.symbols))

    @property
    def element_counts(self):
        counts = {}
        for s in self.symbols:
            counts[s] = counts.get(s, 0) + 1
        return counts

    @property
    def mass(self):
        """
        Total molecular mass using standard atomic masses.
        """
        return sum(p.to_atomic_mass(symbol) for symbol in self.symbols)

    @property
    def natural_abundance_weighted_mass(self):
        """
        Molecular mass weighted by natural isotope abundances.
        """
        return sum(
            p.to_weighted_atomic_mass_by_abundance(symbol)
            for symbol in self.symbols
        )

    @property
    def most_abundant_mass(self):
        """
        Molecular mass using most abundant isotopes.
        """
        return sum(
            p.to_most_abundant_atomic_mass(symbol) for symbol in self.symbols
        )

    @property
    def masses(self):
        """
        Numpy array of atomic masses of the molecule.
        """
        return np.array([p.to_atomic_mass(symbol) for symbol in self.symbols])

    @property
    def natural_abundance_weighted_masses(self):
        """
        Array of natural abundance weighted atomic masses.
        """
        return np.array(
            [
                p.to_weighted_atomic_mass_by_abundance(symbol)
                for symbol in self.symbols
            ]
        )

    @property
    def most_abundant_masses(self):
        """
        Array of most abundant isotope masses for each atom.
        """
        return np.array(
            [p.to_most_abundant_atomic_mass(symbol) for symbol in self.symbols]
        )

    @property
    def center_of_mass(self):
        """
        Compute the center of mass of the molecule.
        """
        return np.average(self.positions, axis=0, weights=self.masses)

    @property
    def canonical_positions(self):
        """Canonical atomic positions.
        The positions are translated to the centre of mass and rotated
        into the principal-axes frame of the moment-of-inertia tensor,
        with a deterministic sign convention applied to each axis.
        The result is invariant under translation and rotation of the
        original coordinates.
        """
        return canonicalize_positions(self.masses, self.positions)

    @property
    def canonical_geometry(self):
        """Canonical string representation of the molecular geometry.
        Atoms are sorted lexicographically by (symbol, x, y, z) after
        canonicalization, yielding a representation that is invariant
        under translation, rotation and atom-index permutation.

        Note on precision: coordinates are rounded to 3 decimal places
        (~1e-3 Å) to absorb sub-threshold numerical noise in the canonical
        positions (e.g. floating-point differences across platforms or minor
        coordinate perturbations). This is an engineering compromise:
        in rare cases (e.g. perfectly symmetric spherical-top molecules),
        the canonical frame is not uniquely defined due to degeneracy of the
        inertia tensor. As a result, canonical_positions may differ across
        input orientations. While rounding often mitigates this in practice,
        canonical_geometry (and thus structure_id) is not strictly guaranteed
        to be invariant in such cases.
        """
        decimals = 3
        rounded = (
            np.round(self.canonical_positions, decimals=decimals) + 0.0
        )  # drop negative zero
        atoms = sorted(zip(self.chemical_symbols, rounded.tolist()))
        parts = [
            f"{sym}:{x:.{decimals}f},{y:.{decimals}f},{z:.{decimals}f}"
            for sym, (x, y, z) in atoms
        ]
        return ";".join(parts)

    @property
    def structure_id(self):
        """Unique structural identifier (SHA-256 hex digest).
        Computed from canonical_geometry, charge and multiplicity.
        Two molecules with identical canonicalized geometry
        (up to translation/rotation/atom-ordering) and electronic
        state will produce the same structure_id.
        """
        components = [
            self.canonical_geometry,
            str(self.charge),
            str(self.multiplicity),
        ]
        payload = "|".join(components)
        return hashlib.sha256(payload.encode()).hexdigest()

    @property
    def structure_label(self):
        """Human-readable short label for the structure.
        Combines the chemical formula with the first 12 characters of
        structure_id, e.g. "str-C6H6-a1b2c3d4e5f6".
        """
        return f"str-{self.chemical_formula}-{self.structure_id[:12]}"

    @property
    def chemical_formula(self):
        """
        Get the chemical formula in Hill notation.
        """
        return self.get_chemical_formula()

    @property
    def inchikey(self):
        """InChIKey string for the molecule (27-character).
        Computed via Open Babel for robust topological perception,
        avoiding artifacts from distance-based bond guessing.
        Two molecules with identical connectivity and stereochemistry
        will produce the same InChIKey.
        """
        try:
            from openbabel import openbabel as ob
            from openbabel import pybel
        except ImportError as exc:
            raise ImportError(
                "Calculating InChIKey requires Open Babel. "
                "Use 'conda install -c conda-forge openbabel' to install."
            ) from exc

        # Build an XYZ string in memory for topological perception
        lines = [str(self.num_atoms), "Created for InChIKey via Open Babel"]
        for s, pos in zip(self.symbols, self.positions):
            lines.append(
                f"{s:4s} {pos[0]:15.10f} {pos[1]:15.10f} {pos[2]:15.10f}"
            )
        xyz_string = "\n".join(lines)

        # Suppress Open Babel C-level warnings during InChIKey generation
        ob.obErrorLog.SetOutputLevel(ob.obError)
        try:
            ob_mol = pybel.readstring("xyz", xyz_string)
            result = ob_mol.write("inchikey").strip()
        finally:
            ob.obErrorLog.SetOutputLevel(ob.obWarning)

        return result

    @property
    def molecule_id(self):
        """Unique molecular identifier (InChIKey string).
        Two molecules with identical connectivity and stereochemistry
        will produce the same molecule_id.
        """
        return self.inchikey

    @property
    def molecule_label(self):
        """Unique, human-readable label for the molecule.
        Combines the chemical formula with the molecule_id, e.g.
        "mol-C6H6-UHOVQNZJYSORNB-UHFFFAOYSA-N".
        """
        return f"mol-{self.chemical_formula}-{self.inchikey}"

    @property
    def cxsmiles(self):
        """
        Return the CXSMILES string for the molecule using RDKit.

        CXSMILES extends standard SMILES with additional information
        such as 3D coordinates, atom labels, and stereo group data,
        appended in a ``|...|`` block after the SMILES string.
        """
        return Chem.MolToCXSmiles(self.to_rdkit())

    @property
    def inchi(self):
        """Full InChI string for the molecule.
        Computed via Open Babel (same XYZ-based pipeline as ``inchikey``).
        Encodes connectivity, hydrogen counts, charge, and stereochemistry
        in a layered string, e.g. ``InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H``.
        """
        try:
            from openbabel import openbabel as ob
            from openbabel import pybel
        except ImportError as exc:
            raise ImportError(
                "Calculating InChI requires Open Babel. "
                "Use 'conda install -c conda-forge openbabel' to install."
            ) from exc

        lines = [str(self.num_atoms), "Created for InChI via Open Babel"]
        for s, pos in zip(self.symbols, self.positions):
            lines.append(
                f"{s:4s} {pos[0]:15.10f} {pos[1]:15.10f} {pos[2]:15.10f}"
            )
        xyz_string = "\n".join(lines)

        ob.obErrorLog.SetOutputLevel(ob.obError)
        try:
            ob_mol = pybel.readstring("xyz", xyz_string)
            result = ob_mol.write("inchi").strip()
        finally:
            ob.obErrorLog.SetOutputLevel(ob.obWarning)

        return result

    @property
    def smiles(self):
        """SMILES string for the molecule (convenience property).
        Equivalent to calling ``to_smiles()``.
        """
        return self.to_smiles()

    @property
    def chemical_symbols(self):
        """
        Return a list of chemical symbols strings
        """
        if self.symbols is not None:
            return list(self.symbols)

    @property
    def atomic_numbers(self):
        """Return the atomic number of each atom, in atom order."""
        return [p.to_atomic_number(s) for s in self.chemical_symbols]

    @property
    def atomic_radii_list(self):
        """Return a list of atomic radii for each atom in the molecule."""
        return [p.covalent_radius(symbol) for symbol in self.symbols]

    @property
    def vdw_radii_list(self):
        """Return a list of van der Waals
        radii for each atom in the molecule."""
        return [p.vdw_radius(symbol) for symbol in self.symbols]

    @property
    def estimated_dispersion(self):
        """Bounding box padding for Voronoi-Dirichlet tessellation.

        Returns the maximum VDW radius of the molecule's atoms. This is the
        physically rigorous choice: the bounding box extends by one VDW radius
        beyond the outermost atomic centres, so edge atoms' Voronoi cells reach
        exactly to their VDW surface. Any positive padding guarantees bounded
        cells (mirrors bound every region), and using max(r_vdw) keeps cells
        tight enough that the overlap correction in
        ``calculate_voronoi_dirichlet_occupied_volume`` is meaningful.

        Returns:
        - dispersion (float): Maximum VDW radius across all atoms (Å).
        """
        return max(self.vdw_radii_list)

    @property
    def voronoi_dirichlet_occupied_volume(self):
        """Calculate the occupied volume of the
        molecule using Voronoi-Dirichlet tessellation.
        """
        from chemsmart.utils.geometry import (
            calculate_voronoi_dirichlet_occupied_volume,
        )

        return calculate_voronoi_dirichlet_occupied_volume(
            coords=self.positions,
            radii=self.vdw_radii_list,
            dispersion=self.estimated_dispersion,
        )

    @property
    def voronoi_dirichlet_polyhedra_occupied_volume(self):
        """Calculate the occupied volume of the molecule
        using Voronoi-Dirichlet Polyhedra (VDP)."""
        from chemsmart.utils.geometry import calculate_molecular_volume_vdp

        return calculate_molecular_volume_vdp(
            coordinates=self.positions,
            vdw_radii=self.vdw_radii_list,
        )

    @property
    def crude_volume_by_atomic_radii(self):
        """Calculate the crude occupied volume
        of the molecule using atomic radii."""
        from chemsmart.utils.geometry import calculate_crude_occupied_volume

        return calculate_crude_occupied_volume(
            coords=self.positions, radii=self.atomic_radii_list
        )

    @property
    def crude_volume_by_vdw_radii(self):
        """Calculate the crude occupied volume of
        the molecule using van der Waals radii."""
        from chemsmart.utils.geometry import calculate_crude_occupied_volume

        return calculate_crude_occupied_volume(
            coords=self.positions, radii=self.vdw_radii_list
        )

    @property
    def vdw_volume(self):
        """Calculate the occupied volume of
        the molecule using van der Waals radii.

        Uses pairwise overlap correction. For more accurate results on complex
        molecules, consider using ``grid_vdw_volume`` instead.

        See Also
        --------
        grid_vdw_volume : Grid-based volume
        (more accurate for complex molecules)
        vdw_volume_from_rdkit : RDKit's grid-based implementation
        """
        from chemsmart.utils.geometry import calculate_vdw_volume

        return calculate_vdw_volume(
            coords=self.positions, radii=self.vdw_radii_list
        )

    @property
    def grid_vdw_volume(self):
        """Calculate the VDW volume using grid-based numerical integration.

        This method places the molecule in a 3D grid and counts grid points
        that fall inside any atomic VDW sphere. This approach correctly handles
        all orders of atomic overlaps and
        provides more accurate volume estimates
        for complex molecules compared to the pairwise method.

        This implementation is similar to RDKit's DoubleCubicLatticeVolume
        algorithm.

        Returns
        -------
        float
            Volume in cubic Ångstroms (Å³).

        See Also
        --------
        vdw_volume : Faster pairwise overlap method
        vdw_volume_from_rdkit : RDKit's native implementation
        """
        from chemsmart.utils.geometry import calculate_grid_vdw_volume

        return calculate_grid_vdw_volume(
            coords=self.positions, radii=self.vdw_radii_list
        )

    @property
    def vdw_volume_from_rdkit(self):
        """Calculate the van der Waals volume of the molecule using RDKit."""
        from rdkit.Chem.rdMolDescriptors import DoubleCubicLatticeVolume

        dclv = DoubleCubicLatticeVolume(self.to_rdkit())
        volume = dclv.GetVDWVolume()
        return volume

    @property
    def num_atoms(self):
        """
        Return the number of atoms in the molecule.
        """
        return self._num_atoms

    @num_atoms.setter
    def num_atoms(self, value):
        """
        Set the number of atoms in the molecule.
        """
        self._num_atoms = value

    @property
    def pbc(self):
        """
        Return the periodic boundary conditions.
        """
        if self.pbc_conditions is not None:
            return all(i == 0 for i in self.pbc_conditions)

    @property
    def is_chiral(self):
        """
        Check if molecule is chiral or not.
        """
        return Chem.FindMolChiralCenters(self.to_rdkit(), force=True) != []

    @property
    def chiral_centers(self):
        """Dict mapping 1-based atom index to CIP stereodescriptor.

        Uses RDKit ``FindMolChiralCenters`` with ``includeUnassigned=True``
        so that atoms whose configuration could not be assigned from the
        3D geometry are still listed (with descriptor ``"?"``).

        Returns:
            dict[int, str]: e.g. ``{3: "R", 7: "S"}`` or ``{}`` for
            achiral molecules.  Keys are 1-based atom indices.
        """
        centers = Chem.FindMolChiralCenters(
            self.to_rdkit(), force=True, includeUnassigned=True
        )
        # RDKit returns 0-based indices; convert to 1-based for consistency
        return {idx + 1: descriptor for idx, descriptor in centers}

    @property
    def is_multicomponent(self):
        """True if the molecule consists of more than one disconnected fragment.

        Detects salt forms, solvent complexes, or ion pairs by counting
        the number of connected components in the molecular graph.
        """
        from rdkit.Chem import GetMolFrags

        frags = GetMolFrags(self.to_rdkit())
        return len(frags) > 1

    @property
    def num_components(self):
        """Number of disconnected molecular fragments (components).

        Returns 1 for a normal single-component molecule, >1 for salts,
        solvent complexes, or ion pairs.
        """
        from rdkit.Chem import GetMolFrags

        return len(GetMolFrags(self.to_rdkit()))

    @property
    def is_aromatic(self):
        """
        Check if molecule is aromatic or not.

        Uses ring membership to validate aromaticity so that bond-order
        heuristics (which may assign 1.5 to non-ring bonds such as O-H)
        do not produce false positives.  An atom is only considered
        aromatic when it both carries the aromatic flag *and* belongs to
        at least one ring.

        .. note::
            **Limitations:** Bond orders are inferred from 3D geometry, not
            from an electronic structure calculation, so this check is
            model-dependent.  Edge cases such as the cyclopropenyl cation
            versus the cyclopropenyl radical may not be distinguished
            correctly.  For borderline or unusual systems the result should
            be treated as a heuristic estimate.
        """
        mol = self.to_rdkit()
        Chem.FastFindRings(mol)
        ring_info = mol.GetRingInfo()
        ring_atoms = {idx for ring in ring_info.AtomRings() for idx in ring}
        return any(
            atom.GetIsAromatic() and atom.GetIdx() in ring_atoms
            for atom in mol.GetAtoms()
        )

    @property
    def is_ring(self):
        """
        Check if molecule is a ring or not.
        """
        return len(Chem.GetSymmSSSR(self.to_rdkit())) > 0

    @property
    def is_monoatomic(self):
        """
        Check if molecule is monoatomic or not.
        """
        return self.num_atoms == 1

    @property
    def is_diatomic(self):
        """
        Check if molecule is diatomic or not.
        """
        return self.num_atoms == 2

    @property
    def is_linear(self):
        """
        Check if molecule is linear or not.
        """
        if self.num_atoms <= 2:
            return True
        else:
            if self.num_atoms == 3:
                return is_collinear(self.positions)
            else:
                from sklearn.decomposition import PCA

                # Use PCA to check if all atoms lie on one principal axis
                pca = PCA(n_components=1)
                pca.fit(self.positions)
                reconstructed = pca.inverse_transform(
                    pca.transform(self.positions)
                )
                error = np.linalg.norm(self.positions - reconstructed, axis=1)
                return float(np.max(error, initial=0.0)) < 1e-2

    @property
    def moments_of_inertia_tensor(self):
        """
        Calculate the moment of inertia tensor of the molecule.
        """
        moi_tensor, _, _ = self._moments_of_inertia
        return np.array(moi_tensor)

    @property
    def moments_of_inertia(self):
        """
        Obtain moments of inertia from molecular structure
        along principal axes as a list.
        """
        if self.is_monoatomic:
            return [0.0, 0.0, 0.0]
        else:
            _, eigenvalues, _ = self._moments_of_inertia
            return eigenvalues

    @property
    def moments_of_inertia_weighted_mass(self):
        """
        Get moments of inertia using natural abundance weighted masses.
        """
        if self.is_monoatomic:
            return [0.0, 0.0, 0.0]
        else:
            _, eigenvalues, _ = self._moments_of_inertia_weighted_mass
            logger.debug(f"Moments of inertia (weighted mass): {eigenvalues}.")
            return eigenvalues

    @property
    def moments_of_inertia_most_abundant_mass(self):
        """
        Get moments of inertia using most abundant isotope masses.
        """
        if self.is_monoatomic:
            return [0.0, 0.0, 0.0]
        else:
            _, eigenvalues, _ = self._moments_of_inertia_most_abundant_mass
            logger.debug(
                f"Moments of inertia (most abundant mass): {eigenvalues}."
            )
            return eigenvalues

    @property
    def moments_of_inertia_principal_axes(self):
        """
        Obtain moments of inertia along
        principal axes from molecular structure.
        """
        _, _, eigenvectors = self._moments_of_inertia
        return eigenvectors

    @property
    def _moments_of_inertia(self):
        """
        Calculate the moments of inertia of the molecule.
        Units of amu Å^2.
        """
        from chemsmart.utils.geometry import calculate_moments_of_inertia

        return calculate_moments_of_inertia(self.masses, self.positions)

    @property
    def _moments_of_inertia_weighted_mass(self):
        """
        Calculate the moments of inertia of the molecule using
        the natural abundance weighted masses.
        Units of amu Å^2.
        """
        from chemsmart.utils.geometry import calculate_moments_of_inertia

        return calculate_moments_of_inertia(
            self.natural_abundance_weighted_masses, self.positions
        )

    @property
    def _moments_of_inertia_most_abundant_mass(self):
        """
        Calculate the moments of inertia of the molecule using
        the most abundant masses.
        Units of amu Å^2.
        """
        from chemsmart.utils.geometry import calculate_moments_of_inertia

        return calculate_moments_of_inertia(
            self.most_abundant_masses, self.positions
        )

    @property
    def rotational_temperatures(self):
        """
        Obtain the rotational temperatures of the molecule in K.
        Θ_r,i = h^2 / (8 * pi^2 * I_i * k_B) for i = x, y, z

        For linear molecules the moment of inertia along the molecular axis
        is (effectively) zero, so the axial rotational temperature is infinite.
        For linear molecules this property returns only the finite
        perpendicular-axis value.
        """
        moi_in_SI_units = [
            float(i) * units._amu * (1 / units.m) ** 2
            for i in self.moments_of_inertia
        ]
        result = []
        for moi in moi_in_SI_units:
            if moi == 0.0:
                result.append(np.inf)
            else:
                result.append(
                    units._hplanck**2 / (8 * np.pi**2 * moi * units._k)
                )
        if self.is_linear:
            # for linear molecule, has only one rotational temperature
            return [result[-1]]
        return result

    @property
    def sterimol_parameter(self):
        """
        Result of the latest calculate_sterimol_parameters() call.

        Sterimol parameters depend on the chosen atom1/atom2 axis, so they
        cannot be computed on demand. Returns None if they have not been
        calculated yet, or if the positions were reassigned since.
        """
        return self._sterimol

    def calculate_sterimol_parameters(
        self, atom1: int, atom2: int, excluded_atoms=None
    ):
        """
        Calculate the Sterimol parameters L, B1 and B5 of a substituent.

        The molecule is not modified. Van der Waals radii come from the RDKit
        periodic table, and L is reported without Verloop's +0.40 A
        correction.

        Args:
            atom1 (int): 1-based index of the atom the substituent is bonded
                to (often a dummy H). It is left out of the measurement and
                defines the origin of the axis.
            atom2 (int): 1-based index of the first substituent atom. The
                atom1->atom2 vector defines the +z axis.
            excluded_atoms (Iterable[int] | None): 1-based indices of further
                atoms to leave out. All atoms other than atom1 count as the
                substituent, so when atom1 has other neighbours, list the
                rest of the molecule here.

        Returns:
            dict: "L", "B1" and "B5" in Angstrom, and "pos", the (N, 3)
            aligned coordinates of all atoms. "pos" is a NumPy array, so atom
            n is at pos[n - 1].

        Raises:
            TypeError: If an atom index is not an integer.
            IndexError: If an atom index is outside 1..num_atoms.
            ValueError: If atom1 and atom2 overlap, or atom2 is excluded.
        """
        excluded = [] if excluded_atoms is None else list(excluded_atoms)
        self._validate_geometry_indices(atom1, atom2, *excluded)
        atom1_idx = atom1 - 1
        atom2_idx = atom2 - 1

        # Work on a copy so that the molecule's own coordinates are untouched
        positions = np.array(self.positions, dtype=float)
        positions -= positions[atom1_idx].copy()

        # Rodrigues rotation to place atom2 on the +z axis
        # v: rotation axis, z_axis: target direction, theta: rotation angle
        z_axis = np.array([0.0, 0.0, 1.0])
        if np.isclose(np.linalg.norm(positions[atom2_idx]), 0.0):
            raise ValueError(
                "atom2 vector norm too close to zero, atom1 and atom2 overlap?"
            )
        norm_atom2 = positions[atom2_idx] / np.linalg.norm(
            positions[atom2_idx]
        )
        v = np.cross(norm_atom2, z_axis)
        if not np.isclose(np.linalg.norm(v), 0):
            v /= np.linalg.norm(v)
            cos_theta = np.dot(z_axis, norm_atom2)
            theta = np.arccos(np.clip(cos_theta, -1, 1))

            k = np.array(
                [[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]
            )

            identity = np.eye(3)
            r = identity + np.sin(theta) * k + (1.0 - np.cos(theta)) * (k @ k)
            positions = positions @ r.T

        elif positions[atom2_idx][2] < 0:
            # Atom2 on -z: rotate 180 degrees about x. Negating all coordinates
            # would be an inversion, which turns the molecule into its mirror
            # image.
            positions = positions * np.array([1.0, -1.0, -1.0])

        # Select the atoms that make up the substituent
        included = np.ones(len(positions), dtype=bool)
        included[atom1_idx] = False
        included[[idx - 1 for idx in excluded]] = False
        if not included[atom2_idx] and atom1 != atom2:
            raise ValueError(f"atom2 ({atom2}) cannot be in excluded_atoms.")

        pt = rdchem.GetPeriodicTable()
        radii = np.array([pt.GetRvdw(str(symb)) for symb in self.symbols])
        radii = radii[included]
        xy = positions[included, :2]
        z = positions[included, 2]

        # L: furthest extent along the atom1->atom2 axis
        length = np.max(z + radii)

        # B5: largest distance from the axis
        b5 = np.max(np.hypot(xy[:, 0], xy[:, 1]) + radii)

        # B1: smallest, over all directions perpendicular to the axis, of the
        # substituent's furthest extent in that direction
        phi = np.linspace(0, 2 * np.pi, 3600, endpoint=False)
        directions = np.column_stack((np.cos(phi), np.sin(phi)))
        b1 = np.min(np.max(directions @ xy.T + radii, axis=1))

        self._sterimol = {
            "L": length,
            "B1": b1,
            "B5": b5,
            "pos": positions,
        }

        return self._sterimol

    def get_substituent_atoms(self, atom1, atom2):
        """
        Return the atoms on the atom2 side of the atom1-atom2 bond.

        Connectivity comes from to_graph(), which infers bonds from distances,
        so check the result for metal complexes and transition states. Atoms
        connected to neither side, such as a counterion, are left out with a
        warning.

        Args:
            atom1 (int): 1-based index of the atom on the parent side.
            atom2 (int): 1-based index of the first substituent atom.

        Returns:
            list[int]: Sorted 1-based indices of the substituent, including
            atom2.

        Raises:
            ValueError: If the atoms are not bonded, or the bond is in a ring,
                so that cutting it does not separate them.
        """
        self._validate_geometry_indices(atom1, atom2)
        atom1_idx = atom1 - 1
        atom2_idx = atom2 - 1

        graph = self.to_graph()
        if not graph.has_edge(atom1_idx, atom2_idx):
            raise ValueError(
                f"Atoms {atom1} and {atom2} are not bonded in the connectivity "
                "inferred from the geometry."
            )
        graph.remove_edge(atom1_idx, atom2_idx)
        if nx.has_path(graph, atom1_idx, atom2_idx):
            raise ValueError(
                f"The bond between atoms {atom1} and {atom2} is in a ring, so "
                "cutting it does not separate a substituent."
            )
        substituent = nx.node_connected_component(graph, atom2_idx)
        parent = nx.node_connected_component(graph, atom1_idx)
        unassigned = sorted(
            int(idx) + 1 for idx in set(graph) - substituent - parent
        )
        if unassigned:
            logger.warning(
                f"Atoms {unassigned} are connected to neither side of the "
                f"{atom1}-{atom2} bond and were left out of the substituent."
            )
        return sorted(int(idx) + 1 for idx in substituent)

    @property
    def twod_descriptors(self):
        """
        All RDKit 2D descriptors, recomputed on each access.

        Bonds are perceived from the geometry with
        ``to_rdkit(bond_method="rdkit")``, which uses the molecule's charge.

        Returns:
            dict: Descriptor name to value, from
            ``rdkit.Chem.Descriptors.CalcMolDescriptors``.
        """
        return Descriptors.CalcMolDescriptors(
            self.to_rdkit(bond_method="rdkit")
        )

    @property
    def threed_descriptors(self):
        """
        All RDKit 3D shape descriptors, recomputed on each access.

        Bonds are perceived as in ``twod_descriptors``, and the molecule's
        own coordinates are used as the conformer.

        Returns:
            dict: Descriptor name to value, from
            ``rdkit.Chem.Descriptors3D.CalcMolDescriptors3D``.
        """
        return Descriptors3D.CalcMolDescriptors3D(
            self.to_rdkit(bond_method="rdkit")
        )

    def get_chemical_formula(self, mode="hill", empirical=False):
        """
        Get chemical formula with flexible formatting options.
        """
        if self.symbols is not None:
            return Symbols.fromsymbols(self.symbols).get_chemical_formula(
                mode=mode, empirical=empirical
            )

    def get_distance(self, idx1, idx2):
        """
        Calculate the distance between two points.
        Use 1-based indexing for idx1 and idx2.
        """
        self._validate_geometry_indices(idx1, idx2)
        return np.linalg.norm(
            self.positions[idx1 - 1] - self.positions[idx2 - 1]
        )

    @property
    def distances_matrix(self):
        """Return current N-by-N Cartesian distances in angstroms."""
        self._validate_matrix_positions()

        # Include every atom pair. The diagonal contains self-distances.
        return cdist(self.positions, self.positions)
 
    @property
    def bonds_matrix(self):
        """Return bonded rows [i, j, distance] with 1-based atom labels.

        Distances are in angstroms. Each row corresponds to one bond
        detected by to_graph() in this geometry.
        """
        return self.geometry_table(self._connected_geometry_indices(2))

    def _validate_geometry_indices(self, *indices):
        """Validate public, 1-based atom indices used by geometry methods."""
        for idx in indices:
            if isinstance(idx, bool) or not isinstance(idx, (int, np.integer)):
                raise TypeError("Atom indices must be integers.")
            if idx < 1 or idx > self.num_atoms:
                raise IndexError(
                    f"Atom index {idx} is outside the valid 1-based range "
                    f"1..{self.num_atoms}."
                )

    def get_angle(self, idx1, idx2, idx3):
        """
        Calculate the angle between three points.
        Use 1-based indexing for idx1, idx2, and idx3.
        """
        self._validate_geometry_indices(idx1, idx2, idx3)
        return self.get_angle_from_positions(
            self.positions[idx1 - 1],
            self.positions[idx2 - 1],
            self.positions[idx3 - 1],
        )

    @property
    def angles_matrix(self):
        """Return connected angle rows [i, j, k, angle_degrees]."""
        # For each connected triple i-j-k, measure the angle at j.
        return self.geometry_table(self._connected_geometry_indices(3))

    def get_angle_from_positions(self, position1, position2, position3):
        """
        Calculate the angle between three points.
        """
        v1 = position1 - position2
        v2 = position3 - position2
        denominator = np.linalg.norm(v1) * np.linalg.norm(v2)
        if np.isclose(denominator, 0.0):
            raise ValueError(
                "Angle is undefined when either vector has zero length."
            )
        cos_theta = np.dot(v1, v2) / denominator
        cos_theta = np.clip(cos_theta, -1.0, 1.0)
        return np.degrees(np.arccos(cos_theta))

    def get_dihedral(self, idx1, idx2, idx3, idx4):
        """
        Calculate the dihedral angle between four
        points, about bond formed by idx2 and idx3.
        Use 1-based indexing for idx1, idx2, idx3, and idx4.
        """
        self._validate_geometry_indices(idx1, idx2, idx3, idx4)
        return self.get_dihedral_from_positions(
            self.positions[idx1 - 1],
            self.positions[idx2 - 1],
            self.positions[idx3 - 1],
            self.positions[idx4 - 1],
        )

    @property
    def dihedrals_matrix(self):
        """Return connected torsion rows [i, j, k, l, dihedral_degrees].
        """
        # For each connected path i-j-k-l, measure the torsion about j-k.
        return self.geometry_table(self._connected_geometry_indices(4))

    def get_dihedral_from_positions(
        self, position1, position2, position3, position4
    ):
        """
        Calculate the dihedral angle between four points.
        """
        position1, position2, position3, position4 = map(
            lambda position: np.asarray(position, dtype=float),
            (position1, position2, position3, position4),
        )
        bond1 = position1 - position2
        central_bond = position3 - position2
        bond3 = position4 - position3

        central_bond_norm = np.linalg.norm(central_bond)
        if central_bond_norm < 1e-12:
            raise ValueError("Points 2 and 3 must be distinct.")
        central_bond_unit = central_bond / central_bond_norm

        # Project both outer bonds onto the plane perpendicular to the
        # central bond.  Their signed angle is the molecular dihedral.
        projected1 = (
            bond1 - np.dot(bond1, central_bond_unit) * central_bond_unit
        )
        projected3 = (
            bond3 - np.dot(bond3, central_bond_unit) * central_bond_unit
        )
        if (
            np.linalg.norm(projected1) < 1e-12
            or np.linalg.norm(projected3) < 1e-12
        ):
            raise ValueError("Dihedral is undefined for collinear points.")

        x = np.dot(projected1, projected3)
        y = np.dot(np.cross(central_bond_unit, projected1), projected3)
        return np.degrees(np.arctan2(y, x))

    def _validate_matrix_positions(self):
        """Validate coordinates before computing geometry matrix properties."""
        positions = np.asarray(self.positions)

        # Each atom needs one finite x, y and z coordinate.
        if (
            positions.shape != (self.num_atoms, 3)
            or not np.isfinite(positions).all()
        ):
            raise ValueError("Geometry matrices need finite N-by-3 coordinates.")

    def _connected_geometry_indices(self, order):
        """Return connected pairs, triples or quartets as 1-based atom labels.

        As in GROMACS, the middle atom of a triple is the centre of the
        angle, and the middle two atoms of a quartet form the central bond
        of a proper dihedral. Each path can be written in either direction.
        For example, (5, 2, 3) and (3, 2, 5) describe the same angle at
        atom 2. ChemSmart compares the two sequences from left to right
        and keeps the one with the smaller number at the first position
        where they differ. In this example, it keeps (3, 2, 5). ChemSmart
        then sorts the rows by their atom labels. Other programs may list
        the same coordinates in a different row order. To compare values,
        match each coordinate by its atoms, taking care to identify the
        same angle centre or central bond in both programs.
        """
        from itertools import combinations

        self._validate_matrix_positions()
        if order not in (2, 3, 4):
            raise ValueError("Connected geometry order must be 2, 3 or 4.")

        graph = self.to_graph()
        indices = set()

        if order == 2:
            # Each graph edge gives one bond. Convert its zero-based atom
            # indices to one-based labels and put the smaller label first.
            for first, second in graph.edges:
                labelled = tuple(sorted((int(first) + 1, int(second) + 1)))
                indices.add(labelled)
        elif order == 3:
            # Two neighbours of the same atom form an angle at that atom.
            for center in sorted(graph):
                for first, last in combinations(sorted(graph[center]), 2):
                    indices.add((first + 1, center + 1, last + 1))
        else:
            # Extend each central bond by one atom at either end.
            for second, third in graph.edges:
                for first in graph[second]:
                    for last in graph[third]:
                        path = (first, second, third, last)
                        # A proper torsion requires four distinct atoms.
                        if len(set(path)) == 4:
                            labelled = tuple(int(i + 1) for i in path)
                            # A path and its reverse identify one torsion.
                            indices.add(min(labelled, labelled[::-1]))

        # Keep the expected number of columns even when there are no paths.
        return np.asarray(sorted(indices), dtype=int).reshape(-1, order)

    def geometry_table(self, atom_indices):
        """Evaluate distances, angles or torsions for explicit atom tuples."""
        self._validate_matrix_positions()
        indices = np.asarray(atom_indices)
        if indices.ndim != 2 or indices.shape[1] not in (2, 3, 4):
            raise ValueError(
                "Provide an M-by-2, M-by-3 or M-by-4 atom-index array."
            )
        if not np.issubdtype(indices.dtype, np.integer):
            raise TypeError("Geometry atom indices must be integers.")

        order = indices.shape[1]
        # Preserve the input row order and put the value after the labels.
        table = np.empty((len(indices), order + 1), dtype=float)
        table[:, :order] = indices
        positions = np.asarray(self.positions, dtype=float)

        # Two atoms define a distance, three an angle and four a torsion.
        method = {
            2: lambda first, second: np.linalg.norm(first - second),
            3: self.get_angle_from_positions,
            4: self.get_dihedral_from_positions,
        }[order]

        for row, atoms in enumerate(indices):
            self._validate_geometry_indices(*atoms)
            if len(set(atoms)) != order:
                raise ValueError("Each geometry row needs distinct atoms.")
            try:
                # Atom labels start at 1. Rows in positions start at 0.
                table[row, order] = method(*positions[atoms - 1])
            except ValueError:
                # Keep the row and mark an undefined angle or torsion as NaN.
                table[row, order] = np.nan

        return table
    def copy(self):
        """
        Create a deep copy of the molecule.
        """
        return copy.deepcopy(self)

    @property
    def has_vibrations(self) -> bool:
        """True if any vibrational frequencies are present."""
        return bool(self.vibrational_frequencies)

    @property
    def num_vib_frequencies(self) -> int:
        """Number of vibrational frequencies available."""
        return len(self.vibrational_frequencies)

    @property
    def num_vib_modes(self) -> int:
        """Number of normal modes available."""
        return len(self.vibrational_modes)

    @classmethod
    def from_coordinate_block_text(
        cls, coordinate_block, structure_index_in_file=None
    ):
        """
        Create molecule from coordinate block text.
        """
        cb = CoordinateBlock(coordinate_block=coordinate_block)
        return cls(
            symbols=cb.symbols,
            positions=cb.positions,
            frozen_atoms=cb.constrained_atoms,
            translation_vectors=cb.translation_vectors,
            structure_index_in_file=structure_index_in_file,
        )

    @classmethod
    def from_symbols_and_positions_and_pbc_conditions(
        cls, list_of_symbols, positions, pbc_conditions=None
    ):
        """
        Create molecule from symbols, positions
        and periodic boundary conditions.
        """
        return cls(
            symbols=Symbols.fromsymbols(list_of_symbols),
            positions=positions,
            pbc_conditions=pbc_conditions,
        )

    @classmethod
    def from_filepath(cls, filepath, index="-1", return_list=False, **kwargs):
        """
        Create molecule from various file formats.
        """
        filepath = os.path.abspath(filepath)
        if not os.path.exists(filepath):
            raise FileNotFoundError(f"{filepath} could not be found!")

        if os.path.getsize(filepath) == 0:
            # PySCF leaves an empty log when it stops while starting up. The
            # results file beside it records why.
            stem, suffix = os.path.splitext(filepath)
            if suffix != ".out" or not os.path.exists(stem + ".h5"):
                return None
            filepath = stem + ".h5"

        molecule = cls._read_filepath(
            filepath, index=index, return_list=return_list, **kwargs
        )
        if return_list and not isinstance(molecule, list):
            return [molecule]
        else:
            return molecule

    @classmethod
    def from_filepath_with_indices(cls, filepath, index=None):
        """Read selected structures and their original 1-based indices.

        Returns:
            tuple: The list of molecules, and the list of their indices in the
            file, or None when no index was requested.
        """
        from chemsmart.utils.utils import (
            return_objects_and_indices_from_string_index,
        )

        # An NPZ archive can hold every molecule of a dataset, so it builds
        # only the selected ones, each of which records its own position.
        selects_on_read = str(filepath).lower().endswith(".npz")
        molecules = cls.from_filepath(
            filepath=filepath,
            index=index if selects_on_read and index is not None else ":",
            return_list=True,
        )
        if molecules is None or index is None:
            return molecules, None
        if selects_on_read:
            indices = [m.structure_index_in_file for m in molecules]
        else:
            molecules, indices = return_objects_and_indices_from_string_index(
                list_of_objects=molecules, index=index
            )
        if not isinstance(molecules, list):
            return [molecules], [indices]
        if len(set(indices)) != len(indices):
            raise ValueError(
                "Duplicate structure indices would reuse job labels."
            )
        return molecules, indices

    @classmethod
    def from_directorypath(cls, folder, program="xtb", index="-1", **kwargs):
        """
        Create molecule from a directory containing calculation output files.

        Args:
            folder (str): Path to directory containing output files.
            program (str): Program type ('xtb', 'gaussian', 'orca'). Default is 'xtb'.
            index (str or int): Index for multi-structure files. Default is "-1" (last).

        Returns:
            Molecule: Molecule object from the calculation output.
        """
        folder = os.path.abspath(folder)
        if not os.path.exists(folder):
            raise FileNotFoundError(f"{folder} could not be found!")

        if not os.path.isdir(folder):
            raise NotADirectoryError(f"{folder} is not a directory!")

        if program.lower() == "xtb":
            from chemsmart.io.xtb.output import XTBOutput

            output = XTBOutput(folder)
            return output.get_molecule(index=index)
        else:
            raise ValueError(
                f"Unsupported program '{program}' for from_directorypath. "
                "Currently only 'xtb' is supported."
            )

    @classmethod
    def _read_filepath(cls, filepath, index, return_list, **kwargs):
        """
        Internal method to read molecular data from various file formats.
        """
        basename = os.path.basename(filepath)

        # Check .extxyz before .xyz: basename.endswith(".xyz") is False for
        # ".extxyz", but keep an explicit branch so ASE (lattice / properties)
        # is preferred. If ASE cannot parse the file, fall back to the lenient
        # XYZ parser. Folder scanners that match filetype "xyz" use a dotted
        # suffix and no longer pick up *.extxyz.
        if basename.endswith(".extxyz"):
            try:
                return cls._read_other(filepath, index, **kwargs)
            except Exception as exc:
                logger.debug(
                    f"ASE failed to read extxyz {filepath}; "
                    f"trying XYZ parser. ({exc})"
                )
                return cls._read_xyz_file(
                    filepath=filepath,
                    index=index,
                    return_list=return_list,
                )

        if basename.lower().endswith(".npz"):
            return cls._read_npz_file(
                filepath=filepath,
                index=index,
                return_list=return_list,
                dataset=kwargs.get("dataset"),
            )

        if basename.endswith(".xyz"):
            logger.debug(f"Reading xyz file: {filepath}")
            return cls._read_xyz_file(
                filepath=filepath,
                index=index,
                return_list=return_list,
            )

        if basename.endswith(".trj"):
            from chemsmart.utils.io import is_xyzfile

            if is_xyzfile(filepath):
                return cls._read_xyz_file(filepath, index, return_list)
            return cls._read_other(filepath, index, **kwargs)

        if basename.endswith(".sdf"):
            return cls._read_sdf_file(filepath)

        if basename.endswith(".pdb"):
            return cls._read_pdb_file(
                filepath=filepath,
                index=index,
                return_list=return_list,
            )

        if basename.endswith((".com", ".gjf")):
            return cls._read_gaussian_inputfile(filepath)

        if basename.endswith(".log"):
            from chemsmart.utils.io import is_xyzfile

            if is_xyzfile(filepath):
                return cls._read_xyz_file(filepath, index, return_list)
            return cls._read_gaussian_logfile(filepath, index, **kwargs)

        if basename.endswith(".inp"):
            return cls._read_orca_inputfile(filepath, **kwargs)

        if basename.endswith(".out"):
            from chemsmart.utils.io import get_program_type_from_file

            program = get_program_type_from_file(filepath)
            if program == "orca":
                return cls._read_orca_outfile(filepath, index, **kwargs)
            elif program == "xtb":
                return cls._read_xtb_outfile(filepath, index, **kwargs)
            elif program == "gaussian":
                return cls._read_gaussian_logfile(filepath, index, **kwargs)
            elif program == "pyscf":
                return cls._read_pyscf_output(
                    filepath, index, return_list=return_list, **kwargs
                )
            raise ValueError(
                f"Unsupported .out file program type: {program}. "
                "Only Gaussian, ORCA, xTB, and PySCF are currently "
                "supported."
            )

        # if basename.endswith(".gro"):
        #     return cls._read_gromacs_gro(filepath, index, **kwargs)

        # if basename.endswith(".trr"):
        #     return cls._read_gromacs_trr(filepath, index, **kwargs)

        # if basename.endswith(".traj"):
        #     return cls._read_traj_file(filepath, index, **kwargs)

        if basename.endswith((".cdx", ".cdxml")):
            return cls._read_chemdraw_file(
                filepath=filepath,
                index=index,
                return_list=return_list,
            )

        if basename.endswith(".db"):
            from chemsmart.database.utils import is_chemsmart_database

            if is_chemsmart_database(filepath):
                return cls._read_chemsmart_dbfile(
                    filepath=filepath,
                    structure_index=index,
                    return_list=return_list,
                    **kwargs,
                )
            # Non-chemsmart .db: try ASE database reader, raise a friendly
            # error if the file is also not a valid ASE database.
            try:
                result = cls._read_other(filepath, index, **kwargs)
            except Exception as exc:
                raise ValueError(
                    f"File {filepath} is neither a valid chemsmart database "
                    "nor an ASE database file."
                ) from exc
            if isinstance(result, list) and len(result) == 0:
                raise ValueError(
                    f"File {filepath} is neither a valid chemsmart database "
                    "nor an ASE database file."
                )
            return result

        if basename.lower().endswith(".h5"):
            return cls._read_pyscf_output(
                filepath, index, return_list=return_list, **kwargs
            )

        if basename.endswith(".cif"):
            return cls._read_cif_file(
                filepath=filepath,
                index=index,
                return_list=return_list,
            )

        return cls._read_other(filepath, index, **kwargs)

    @classmethod
    def _read_xyz_file(cls, filepath, index=":", return_list=False):
        """
        Read XYZ format molecular structure file.
        """
        from chemsmart.io.xyz.xyzfile import XYZFile

        xyz_file = XYZFile(filename=filepath)
        molecules = xyz_file.get_molecules(
            index=index, return_list=return_list
        )
        return molecules

    @classmethod
    def _read_npz_file(
        cls, filepath, index="-1", return_list=False, dataset=None
    ):
        """Read molecular structures from a NumPy archive."""
        from chemsmart.io.npz import NPZFile

        npz_file = NPZFile(filename=filepath, dataset=dataset)
        return npz_file.get_molecules(index=index, return_list=return_list)

    @staticmethod
    @file_cache()
    def _read_sdf_file(filepath):
        """
        Read SDF format molecular structure file.
        """
        from chemsmart.io.file import SDFFile

        sdf_file = SDFFile(filepath)
        return sdf_file.molecule

    @staticmethod
    @file_cache()
    def _read_gaussian_inputfile(filepath):
        """
        Read Gaussian input file (.com/.gjf) format.
        """
        from chemsmart.io.gaussian.input import (
            Gaussian16Input,
            Gaussian16QMMMInput,
        )

        try:
            g16_input = Gaussian16Input(filename=filepath)
            if "oniom" in g16_input.route_string:
                g16_input = Gaussian16QMMMInput(filename=filepath)
            return g16_input.molecule
        except ValueError as e:
            # log the error or raise a more specific exception
            raise ValueError(
                f"Failed to read Gaussian input file {filepath}: {str(e)}"
            ) from e

    @staticmethod
    @file_cache()
    def _read_gaussian_logfile(filepath, index, **kwargs):
        """
        Returns a list of molecules.
        """
        from chemsmart.io.gaussian.output import Gaussian16Output

        g16_output = Gaussian16Output(filename=filepath, **kwargs)
        return g16_output.get_molecule(index=index)

    @staticmethod
    @file_cache()
    def _read_orca_inputfile(filepath):
        """
        Read ORCA input file (.inp) format.

        Args:
            filepath (str): Path to ORCA input file

        Returns:
            Molecule: Molecule object from ORCA input file
        """
        from chemsmart.io.orca.input import ORCAInput

        orca_input = ORCAInput(filename=filepath)
        return orca_input.molecule

    @staticmethod
    @file_cache()
    def _read_orca_outfile(filepath, index):
        """
        Read ORCA output file (.out) format.

        Args:
            filepath (str): Path to ORCA output file
            index (str or int): Index for multi-structure files

        Returns:
            Molecule: Molecule object from ORCA output file

        Note:
            TODO: Improve ORCAOutput object so that all structures
            can be obtained and returned via index
        """
        # TODO: to improve ORCAOutput object so that all the structures
        #  can be obtained and returned via index
        from chemsmart.io.orca.output import ORCAOutput

        orca_output = ORCAOutput(filename=filepath)
        return orca_output.get_molecule(index=index)

    @staticmethod
    @file_cache()
    def _read_xtb_outfile(filepath, index, **kwargs):
        """
        Read XTB output from a calculation directory.

        Args:
            filepath (str): Path to an xTB main output (.out) file or to the
            xTB calculation directory. xTB output discovery is directory-based,
            so a file path is resolved to its parent directory before parsing.
            index (str or int): Index for multi-structure files

        Returns:
            Molecule: Molecule object from xTB output
        """
        from chemsmart.io.xtb.output import XTBOutput

        folder = (
            filepath if os.path.isdir(filepath) else os.path.dirname(filepath)
        )
        xtb_output = XTBOutput(folder=folder)
        return xtb_output.get_molecule(index=index)

    @staticmethod
    @file_cache()
    def _read_pyscf_output(filepath, index, return_list=False, **kwargs):
        """
        Read PySCF results.

        The ``.out`` file is PySCF's own log and is never parsed; it only
        identifies the program. The geometry, energy and vibrational data
        come from the ``.h5`` results file, which CHEMSMART's own generated
        driver wrote as exact float64.

        Args:
            filepath (str): Path to the ``.h5`` results file, or to the
                ``.out`` log file beside it.
            index (str or int): 1-based index into the stored structures. A
                PySCF job stores only its final structure, so only that
                structure can be selected.
            return_list (bool): Wrap the result in a list.

        Returns:
            Molecule or list[Molecule]: Molecule from the PySCF results.
        """
        from chemsmart.io.pyscf.output import PySCFOutput

        pyscf_output = PySCFOutput(filename=filepath)
        return pyscf_output.get_molecule(index=index, return_list=return_list)

    @classmethod
    def _read_chemdraw_file(cls, filepath, index="-1", return_list=False):
        """
        Read ChemDraw file (.cdx or .cdxml) format.

        Args:
            filepath (str): Path to ChemDraw file (.cdx or .cdxml)
            index (str or int): Index for multi-structure files.
                Use "-1" for last molecule, ":" for all, or 1-based integer.
            return_list (bool): If True, return a list of molecules.

        Returns:
            Molecule or list[Molecule]: Molecule object(s) from ChemDraw file.

        Note:
            - .cdxml files are XML-based ChemDraw format.
            - .cdx files are binary ChemDraw format.
            - RDKit's MolsFromCDXMLFile supports both formats.
            - 3D coordinates are generated using RDKit's EmbedMolecule.
        """
        from chemsmart.io.file import CDXFile

        chemdraw_file = CDXFile(filename=filepath)
        return chemdraw_file.get_molecules(
            index=index, return_list=return_list
        )

    @classmethod
    def _read_chemsmart_dbfile(
        cls,
        filepath,
        return_list=False,
        record_index=None,
        record_id=None,
        structure_index="-1",
        structure_id=None,
        molecule_id=None,
    ):
        """Read molecules from a chemsmart database file (.db).

        Args:
            filepath (str): Path to the chemsmart .db file.
            return_list (bool): If True, always return a list.
            record_index (int, optional): 1-based record index to select.
            record_id (str, optional): Full record ID or unique prefix.
            structure_index (str or int): 1-based index or slice string
                applied within the resolved record(s). Only used together
                with record_index or record_id.
            structure_id (str, optional): Full structure ID or unique
                prefix; returns the corresponding single structure.
            molecule_id (str, optional): Full molecule ID or unique
                prefix; returns every conformer of that molecule.

        Returns:
            Molecule or list[Molecule]: Molecule object(s) from the database.
        """
        from chemsmart.io.database import DatabaseFile

        database_file = DatabaseFile(filename=filepath)
        if structure_id is not None:
            return database_file.get_molecule_by_structure_id(
                structure_id=structure_id,
                return_list=return_list,
            )
        if molecule_id is not None:
            return database_file.get_molecules_by_molecule_id(
                molecule_id=molecule_id,
                return_list=return_list,
            )
        if record_index is not None or record_id is not None:
            return database_file.get_molecules_by_record(
                record_index=record_index,
                record_id=record_id,
                structure_index=structure_index,
                return_list=return_list,
            )
        return database_file.get_all_molecules(return_list=return_list)

    @classmethod
    def _read_cif_file(cls, filepath, index="-1", return_list=False):
        """
        Read CIF (Crystallographic Information File) format.

        Args:
            filepath (str): Path to CIF file
            index (str or int): Index for multi-block files (one structure
                per data block). Use "-1" for last structure, ":" for all,
                or 1-based integer.
            return_list (bool): If True, return a list of molecules.

        Returns:
            Molecule or list[Molecule]: Molecule object(s) from CIF file.

        Note:
            - The file is parsed directly (elements and coordinates),
              without relying on ASE and without symmetry expansion, so
              the returned structure is the *asymmetric unit* of the data
              block. If the molecule lies on a symmetry element (e.g., an
              inversion centre), the asymmetric unit may contain only part
              of the molecule. Use ``Molecule.from_ccdc()`` with a
              licensed local CSD Python API installation to obtain the
              deposited discrete molecule.
            - For multi-block CIF files, use index to select specific
              structures.
        """
        from chemsmart.io.file import CIFFile

        cif_file = CIFFile(filepath)
        logger.debug(f"Read CIF file: {filepath} at index {index}")
        return cif_file.get_molecules(index=index, return_list=return_list)

    @classmethod
    def from_cif_file(cls, filepath, index="-1", return_list=False):
        """
        Create molecule from CIF (Crystallographic Information File).

        Args:
            filepath (str): Path to CIF file
            index (str or int): Index for multi-structure files.
                Use "-1" for last molecule, ":" for all, or 1-based integer.
                Default is "-1" (last structure).
            return_list (bool): If True, return a list of molecules.
                Default is False.

        Returns:
            Molecule or list[Molecule]: Molecule object(s) from CIF file.

        Raises:
            FileNotFoundError: If the file does not exist
            ValueError: If the file cannot be parsed

        Example:
            >>> mol = Molecule.from_cif_file('structure.cif')
            >>> mols = Molecule.from_cif_file('structure.cif', index=':', return_list=True)
        """
        filepath = os.path.abspath(filepath)
        if not os.path.exists(filepath):
            raise FileNotFoundError(f"{filepath} could not be found!")

        if os.path.getsize(filepath) == 0:
            raise ValueError(f"{filepath} is empty!")

        return cls._read_cif_file(
            filepath, index=index, return_list=return_list
        )

    # @staticmethod
    # @file_cache()
    # def _read_gromacs_gro(filepath, index, **kwargs):
    #     # TODO: add handling of index
    #     from chemsmart.io.gromacs.outputs import GroGroOutput
    #
    #     gro_output = GroGroOutput(filename=filepath)
    #     return gro_output.get_gro()
    #
    # @staticmethod
    # @file_cache()
    # def _read_gromacs_trr(filepath, index, **kwargs):
    #     from chemsmart.io.gromacs.outputs import GroTrrOutput
    #
    #     trr_output = GroTrrOutput(filename=filepath)
    #     return trr_output.get_atoms(index=index)

    @classmethod
    @file_cache()
    def _read_pdb_file(cls, filepath, index="-1", return_list=False):
        """Read PDB format molecular structure file preserving residue metadata."""
        from chemsmart.io.pdb.pdbfile import PDBFile

        pdb_file = PDBFile(filename=filepath)
        return pdb_file.get_molecules(index=index, return_list=return_list)

    @classmethod
    def _molecule_from_pybel(cls, ob_mol):
        """
        Convert an Open Babel ``pybel.Molecule`` to a CHEMSMART ``Molecule``.

        Geometry is obtained by writing the Open Babel molecule to an XYZ
        string and parsing the coordinate block. Charge and multiplicity are
        taken from the underlying ``OBMol`` when available.
        """
        xyz_string = ob_mol.write("xyz")
        lines = xyz_string.strip().splitlines()
        if len(lines) < 3:
            raise ValueError(
                "Open Babel produced an empty or incomplete XYZ representation."
            )
        try:
            n_atoms = int(lines[0].split()[0])
        except (ValueError, IndexError) as exc:
            raise ValueError(
                f"Unable to parse atom count from Open Babel XYZ: {lines[0]!r}"
            ) from exc

        symbols = []
        positions = []
        for line in lines[2 : 2 + n_atoms]:
            parts = line.split()
            if len(parts) < 4:
                raise ValueError(
                    f"Unable to parse Open Babel XYZ coordinate line: {line!r}"
                )
            symbols.append(parts[0])
            positions.append(
                [float(parts[1]), float(parts[2]), float(parts[3])]
            )

        if len(symbols) != n_atoms:
            raise ValueError(
                f"Open Babel XYZ atom count mismatch: expected {n_atoms}, "
                f"got {len(symbols)}."
            )

        charge = None
        multiplicity = None
        try:
            charge_val = int(ob_mol.OBMol.GetTotalCharge())
            # Propagate charge when non-zero; keep None for neutral so
            # downstream defaults remain unchanged.
            if charge_val != 0:
                charge = charge_val
            multiplicity = int(ob_mol.OBMol.GetTotalSpinMultiplicity())
        except Exception:  # pragma: no cover - defensive for stub OBMol
            pass

        return cls(
            symbols=symbols,
            positions=np.asarray(positions, dtype=float),
            charge=charge,
            multiplicity=multiplicity,
        )

    @classmethod
    def _read_via_openbabel(cls, filepath, index="-1", **kwargs):
        """
        Read a molecular structure file via Open Babel (``pybel``).

        Unsupported / empty reads raise so the caller can fall back to ASE.
        Zero-dimensional inputs (e.g. SMILES) are expanded to 3D with
        ``make3D()`` when possible.

        Args:
            filepath (str): Path to the input file.
            index (str): 1-based structure selector (``'-1'``, ``':'``, ``'1'``).
            **kwargs: Accepted for API compatibility; unused.

        Returns:
            Molecule or list[Molecule]: Selected structure(s).

        Raises:
            ImportError: If Open Babel is not installed.
            ValueError: If Open Babel cannot read any molecules from the file.
        """
        del kwargs  # reserved for _read_other passthrough

        try:
            from openbabel import pybel
        except ImportError as exc:
            raise ImportError(
                "Reading via Open Babel requires openbabel. Install with: "
                "``conda install -c conda-forge openbabel``"
            ) from exc

        fmt = os.path.splitext(filepath)[1].lstrip(".").lower()
        if not fmt:
            raise ValueError(
                f"Cannot infer Open Babel format from path: {filepath}"
            )

        try:
            ob_mols = list(pybel.readfile(fmt, filepath))
        except Exception as exc:
            raise ValueError(
                f"Open Babel could not read {filepath} as format '{fmt}': {exc}"
            ) from exc

        if not ob_mols:
            raise ValueError(f"Open Babel found no molecules in {filepath}")

        molecules = []
        for ob_mol in ob_mols:
            # SMILES / InChI etc. arrive as 0-D; generate 3D coordinates.
            if getattr(ob_mol, "dim", 3) < 3:
                try:
                    ob_mol.make3D()
                except Exception as exc:
                    logger.warning(
                        "Open Babel make3D failed for %s (%s); "
                        "returning molecule with incomplete 3D coordinates.",
                        filepath,
                        exc,
                    )
            molecules.append(cls._molecule_from_pybel(ob_mol))

        selected = molecules[string2index_1based(index)]
        return selected

    @staticmethod
    @file_cache()
    def _read_other(filepath, index, **kwargs):
        """
        Read an unsupported extension via Open Babel, falling back to ASE.

        Molecular formats try Open Babel first. Periodic / ASE-specific
        extensions listed in ``ASE_ONLY_EXTENSIONS`` (``.traj``, ``.cif``,
        ``.cfg``, ``.db``, VASP, etc.) skip Open Babel and go straight to ASE,
        because Open Babel either cannot read them or silently drops cell /
        PBC data.
        """
        from .atoms import AtomsChargeMultiplicity

        ext = os.path.splitext(filepath)[1].lstrip(".").lower()
        if ext not in ASE_ONLY_EXTENSIONS:
            try:
                return Molecule._read_via_openbabel(
                    filepath, index=index, **kwargs
                )
            except Exception as exc:
                logger.debug(
                    f"Open Babel could not read {filepath}; trying ASE. ({exc})"
                )

        # supplied index is 1-indexed, thus need to convert
        index = string2index_1based(index)

        try:
            ase_atoms = ase_read(filepath, index=index, **kwargs)
        except UnknownFileTypeError as exc:
            # ASE names only the extension, e.g. UnknownFileTypeError('xyzz').
            raise UnknownFileTypeError(
                f"Cannot read structures from {filepath}: neither Open Babel "
                f"nor ASE recognises the '.{ext}' format. Convert it to a "
                f"supported format such as .xyz."
            ) from exc
        logger.debug(f"Read ASE atoms: {ase_atoms} at index {index}")

        if isinstance(ase_atoms, list):
            logger.debug(f"Read {len(ase_atoms)} ASE atoms.")
            return [
                AtomsChargeMultiplicity.from_atoms(atoms).to_molecule()
                for atoms in ase_atoms
            ]
        return AtomsChargeMultiplicity.from_atoms(ase_atoms).to_molecule()

    @classmethod
    @lru_cache(maxsize=128)
    def from_pubchem(cls, identifier, return_list=False):
        """
        Create molecule object from PubChem database.

        Args:
            identifier (str): Compound identifier (name, CID, or SMILES string)
            return_list (bool): Whether to return list format. Default False

        Returns:
            Molecule or list or None: Molecule
            object from PubChem, None if not found

        Raises:
            requests.exceptions.RequestException:
            For network or HTTP-related issues
        """
        from chemsmart.io.molecules.pubchem import pubchem_search

        possible_attributes = (
            ["cid"]
            if identifier.isnumeric()
            else ["smiles", "name", "conformer"]
        )

        for attribute in possible_attributes:
            molecule = pubchem_search(**{attribute: identifier})
            if molecule is not None:
                logger.info(
                    f"Structure successfully created from pubchem with {attribute} = {identifier}"
                )
                if return_list:
                    return [molecule]
                return molecule

        logger.debug("Could not create structure from pubchem.")
        return None

    @classmethod
    def from_ccdc(
        cls, deposition_number, return_list=False, allow_asymmetric_unit=False
    ):
        """
        Create molecule object from CCDC database.

        Uses the local, licensed CSD Python API when available (returns the
        deposited discrete molecule). An HTTP CIF fallback is available only
        with explicit asymmetric-unit opt-in and a configured CIF endpoint.

        Note: no in-memory caching is applied here, since caching the
        Molecule object would also cache the ``return_list``
        transformation; retrieved CIF files are instead cached on disk by
        :class:`chemsmart.io.molecules.ccdc.CCDCReader`.

        Args:
            deposition_number (str or int): CCDC deposition number (e.g., 1428476)
            return_list (bool): Whether to return list format. Default False
            allow_asymmetric_unit (bool): Permit CIF fallback even though it
                may return an incomplete molecule. Default False.

        Returns:
            Molecule or list or None: Molecule object from CCDC, None if not found

        Raises:
            ValueError: If deposition number is invalid or structure cannot be retrieved
            requests.exceptions.RequestException: For network or HTTP-related issues

        Example:
            >>> mol = Molecule.from_ccdc(1428476)
            >>> mols = Molecule.from_ccdc(1428476, return_list=True)
        """
        from chemsmart.io.molecules.ccdc import CCDCReader

        molecule = CCDCReader(deposition_number).get_molecule(
            allow_asymmetric_unit=allow_asymmetric_unit
        )
        if molecule is not None:
            logger.info(
                f"Structure successfully created from CCDC deposition {deposition_number}"
            )
            if return_list:
                return [molecule]
            return molecule

        logger.debug(
            f"Could not create structure from CCDC deposition {deposition_number}."
        )
        return None

    @classmethod
    def from_molecule(cls, molecule):
        """
        Create molecule from another molecule object.
        """
        return cls(**molecule.__dict__)

    @classmethod
    def from_ase_atoms(cls, atoms):
        """
        Creates a Molecule instance from an ASE Atoms object.
        """
        from .atoms import AtomsChargeMultiplicity

        return AtomsChargeMultiplicity.from_atoms(atoms).to_molecule()

    @classmethod
    def from_rdkit_mol(cls, rdMol: Chem.Mol) -> "Molecule":
        """
        Creates a Molecule instance from an RDKit
        Mol object, assuming a single conformer.
        """
        if rdMol is None:
            raise ValueError("Invalid RDKit molecule provided.")

        num_confs = rdMol.GetNumConformers()
        if num_confs == 0:
            raise ValueError(
                "RDKit molecule has no conformers. Ensure 3D coordinates are generated."
            )
        if num_confs > 1:
            raise ValueError(
                f"Expected a single conformer but found {num_confs}. Please provide a single conformer."
            )

        # Extract atomic symbols
        symbols = [atom.GetSymbol() for atom in rdMol.GetAtoms()]

        # Extract atomic positions from the first
        # conformer (assuming single conformer)
        conf = rdMol.GetConformer(0)
        positions = np.array(
            [
                [
                    conf.GetAtomPosition(i).x,
                    conf.GetAtomPosition(i).y,
                    conf.GetAtomPosition(i).z,
                ]
                for i in range(rdMol.GetNumAtoms())
            ]
        )

        # Get molecular charge
        charge = Chem.GetFormalCharge(rdMol)

        # Estimate multiplicity (multiplicity = 2S + 1, where S is total spin)
        num_radical_electrons = sum(
            atom.GetNumRadicalElectrons() for atom in rdMol.GetAtoms()
        )
        multiplicity = (
            num_radical_electrons + 1 if num_radical_electrons > 0 else 1
        )  # Default to singlet

        # Store additional RDKit properties
        info = {
            "smiles": Chem.MolToSmiles(rdMol),
            "num_bonds": rdMol.GetNumBonds(),
        }

        rdkit_mol = cls(
            symbols=symbols,
            positions=positions,
            charge=charge,
            multiplicity=multiplicity,
            info=info,
        )

        rdkit_mol.num_atoms = rdMol.GetNumAtoms()

        return rdkit_mol

    def write_coordinates(self, f, program=None, fragment_ids=None):
        """
        Write molecular coordinates to file in specified format.

        Args:
            f (file): File object to write coordinates to
            program (str, optional): Format to use
            ('gaussian' or 'orca'). Default 'gaussian'
            fragment_ids (list[int], optional): Per-atom fragment IDs,
                written as Gaussian ``Element(Fragment=n)`` labels for
                ``Guess=Fragment``. Gaussian format only.

        Raises:
            ValueError: If program format is not supported

        Note:
            No empty end line at the end of the file
        """
        if program is None:
            program = "gaussian"  # use gaussian format by default
        if program.lower() == "gaussian":
            self._write_gaussian_coordinates(f, fragment_ids=fragment_ids)
            self._write_gaussian_pbc_coordinates(f)
        elif program.lower() == "orca":
            if fragment_ids is not None:
                raise ValueError(
                    "Fragment labels are only written in Gaussian format."
                )
            self._write_orca_coordinates(f)
            self._write_orca_pbc_coordinates(f)
        # elif program.lower() == "gromacs":
        # can implement other programs formats to write the coordinates for
        else:
            raise ValueError(
                f"Program {program} is not supported for writing coordinates."
            )

    def write(self, filename, format="xyz", mode="w", **kwargs):
        """
        Write molecule to file in specified format.

        Native writers handle ``xyz``, ``extxyz``, ``com``, ``pdb``, and
        ``cosmorsxyz``. Any other format falls back to Open Babel via
        :meth:`_write_via_openbabel` (requires the ``openbabel`` package).

        Args:
            filename (str): Output file path
            format (str): File format. Default ``'xyz'``
            mode (str): File write mode. Default ``'w'``
            **kwargs: Additional keyword arguments for format-specific writers

        Raises:
            ImportError: If a non-native format is requested and Open Babel
                is not installed.
            ValueError: If Open Babel cannot write the requested format.
        """
        fmt = format.lower()
        native = {
            "xyz": lambda: self.write_xyz(filename, mode=mode, **kwargs),
            "extxyz": lambda: self.write_extxyz(filename, mode=mode, **kwargs),
            "com": lambda: self.write_com(filename, **kwargs),
            "pdb": lambda: self.write_pdb(filename, mode=mode, **kwargs),
            "cosmorsxyz": lambda: self.write_cosmorsxyz(
                filename, mode=mode, **kwargs
            ),
        }
        if fmt in native:
            native[fmt]()
        else:
            self._write_via_openbabel(filename, fmt, mode=mode, **kwargs)

    def write_xyz(self, filename, mode, **kwargs):
        """
        Write molecule to XYZ format file.

        Args:
            filename (str): Output XYZ file path
            mode (str): File write mode
            **kwargs: Additional keyword arguments (unused)
        """
        with open(filename, mode, encoding="utf-8") as f:
            base_filename = os.path.basename(filename)
            if self.energy is not None:
                # energy found in file, e.g., .out, .log
                xyz_info = (
                    f"{base_filename}    Empirical formula: {self.chemical_formula}    "
                    f"Energy(Hartree): {self.energy:.6f}    "
                )
            else:
                # no energy found in file, e.g., .xyz or .com
                xyz_info = f"{base_filename}    Empirical formula: {self.chemical_formula}"

            logger.info(f"Writing outputfile to {filename}")
            f.write(f"{self.num_atoms}\n")
            f.write(f"{xyz_info}\n")
            self._write_orca_coordinates(f)

    def write_extxyz(self, filename, mode="w", **kwargs):
        """Write molecule to extended-XYZ format file.

        Args:
            filename (str): Output file path.
            mode (str): File write mode. Default 'w'.
            **kwargs: Additional keyword arguments (unused).
        """
        # Validate forces shape when present.
        forces_list = None
        if self.forces is not None:
            try:
                forces_arr = np.asarray(self.forces, dtype=float)
                if forces_arr.ndim == 2 and forces_arr.shape == (
                    self.num_atoms,
                    3,
                ):
                    forces_list = forces_arr.tolist()
            except (TypeError, ValueError):
                pass
        properties = "species:S:1:pos:R:3"
        if forces_list is not None:
            properties += ":forces:R:3"
        parts = [f"Properties={properties}"]
        if self.energy is not None:
            parts.append(f"energy={float(self.energy):.10f}")
            parts.append('energy_units="Hartree"')
        if forces_list is not None:
            parts.append('forces_units="Hartree/Bohr"')
        header = " ".join(parts)

        logger.info(f"Writing extended XYZ to {filename}")
        with open(filename, mode, encoding="utf-8") as f:
            f.write(f"{self.num_atoms}\n")
            f.write(f"{header}\n")
            if forces_list is None:
                self._write_orca_coordinates(f)
            else:
                for i, (s, (x, y, z)) in enumerate(
                    zip(self.chemical_symbols, self.positions)
                ):
                    fx, fy, fz = forces_list[i]
                    f.write(
                        f"{s:5} {x:15.10f} {y:15.10f} {z:15.10f} "
                        f"{fx:15.10f} {fy:15.10f} {fz:15.10f}\n"
                    )

    def write_com(
        self,
        filename,
        charge=0,
        multiplicity=1,
        route="# opt freq m062x def2svp",
        **kwargs,
    ):
        """
        Write the molecule to a Gaussian input file.
        """
        with open(filename, "w", encoding="utf-8") as f:
            basename = os.path.basename(filename).split(".")[0]
            f.write(f"%chk={basename}.chk\n")
            f.write("%mem=2GB\n")
            f.write("%nprocshared=32\n")
            f.write(f"{route}\n")  # example route
            f.write("\n")
            f.write(f"Generated from {filename}\n")
            f.write("\n")
            if self.charge is not None and self.multiplicity is not None:
                f.write(f"{self.charge} {self.multiplicity}\n")
            else:
                f.write(f"{charge} {multiplicity}\n")
            self.write_coordinates(f, program="gaussian")
            f.write("\n")

    def write_pdb(
        self,
        filename,
        mode="w",
        flavor=0,
        add_bonds=True,
        bond_cutoff_buffer=None,
        adjust_H=True,
        **kwargs,
    ):
        """
        Write molecule to PDB format file.

        Args:
            filename (str): Output PDB file path
            mode (str): File write mode. Default 'w'
            flavor (int): Formatting options for PDB output:
                - flavor & 1: Write MODEL/ENDMDL lines around each record
                - flavor & 2: Don't write any CONECT records
                - flavor & 4: Write CONECT records in both directions
                - flavor & 8: Don't use multiple CONECTs to encode bond order
                - flavor & 16: Write MASTER record
                - flavor & 32: Write TER record
                - TODO: this may be simplified in the future to use more intuitive
                  TODO: boolean flags (specifiable via CLI) instead of bitwise flavor
            add_bonds (bool): Flag to add bonds to molecule or not. Default True.
            bond_cutoff_buffer (float): Additional buffer for bond cutoff distance.
            adjust_H (bool): Adjust bond distances to H atoms.
            **kwargs: No additional keyword arguments are accepted.
                Legacy conformer-selection arguments like ``confId`` and
                ``conf_id`` raise :class:`TypeError`, and any other unexpected
                keyword arguments also raise :class:`TypeError`.
        """
        if kwargs:
            # Explicitly reject unsupported legacy conformer-selection arguments
            legacy_keys = {"confId", "conf_id"}
            provided_keys = set(kwargs.keys())
            legacy_provided = legacy_keys & provided_keys
            if legacy_provided:
                provided_str = ", ".join(sorted(legacy_provided))
                raise TypeError(
                    f"Legacy conformer-selection arguments not supported in "
                    f"write_pdb(): {provided_str}"
                )
            # Reject any other unexpected keyword arguments to avoid silently ignoring them
            unexpected_str = ", ".join(sorted(provided_keys))
            raise TypeError(
                f"write_pdb() got unexpected keyword argument(s): {unexpected_str}"
            )
        pdb_block = self.to_pdb(
            flavor=flavor,
            add_bonds=add_bonds,
            bond_cutoff_buffer=bond_cutoff_buffer,
            adjust_H=adjust_H,
        )
        with open(filename, mode, encoding="utf-8") as f:
            logger.info(f"Writing PDB file to {filename}")
            f.write(pdb_block)

    def write_pdb_pybabel(
        self,
        pdb_filename,
        mode="w",
        overwrite=True,
        cleanup=True,
    ):
        """
        Convert molecule to PDB format using Open Babel.

        This is an alternative to ``write_pdb`` for cases where Open Babel's
        interpretation of connectivity or atom typing is preferred over
        RDKit-based path.

        Parameters
        ----------
        pdb_filename : str
            Destination PDB file path.
        mode : str, default 'w'
            File mode passed to ``write_xyz`` when the XYZ file must be created.
        overwrite : bool, default True
            Whether to overwrite *pdb_filename* if it already exists.
        cleanup : bool, default True
            Remove any auto-generated temporary XYZ file after the conversion.

        Raises
        ------
        ImportError
            If Open Babel (``openbabel``) is not installed.
        ValueError
            If the XYZ file cannot be parsed by Open Babel.

        Examples
        --------
        >>> molecule.write_pdb_pybabel("output.pdb")
        """
        self._write_via_openbabel(
            pdb_filename,
            "pdb",
            mode=mode,
            overwrite=overwrite,
            cleanup=cleanup,
        )

    @contextmanager
    def _temp_xyz_path(self, mode="w", cleanup=True):
        """
        Yield a temporary XYZ path written from this molecule.

        When *cleanup* is ``True``, the temporary file is removed on exit.
        """
        tmp = tempfile.NamedTemporaryFile(suffix=".xyz", delete=False)
        tmp.close()
        xyz_filename = tmp.name
        logger.debug(f"Created temporary XYZ {xyz_filename}")
        self.write_xyz(xyz_filename, mode=mode)
        try:
            yield xyz_filename
        finally:
            if cleanup:
                try:
                    os.remove(xyz_filename)
                    logger.debug(f"Removed temporary XYZ file {xyz_filename}")
                except OSError as exc:
                    logger.warning(
                        f"Failed to remove temporary file {xyz_filename}: "
                        f"{exc}"
                    )

    def _write_via_openbabel(
        self,
        filename,
        format,
        mode="w",
        overwrite=True,
        cleanup=True,
        **kwargs,
    ):
        """
        Write molecule to *format* via Open Babel from a temporary XYZ.

        Used as a fallback for formats that CHEMSMART does not implement
        natively, and by :meth:`write_pdb_pybabel`.

        Parameters
        ----------
        filename : str
            Destination file path.
        format : str
            Open Babel format string (e.g. ``'mol2'``, ``'cml'``, ``'pdb'``).
        mode : str, default 'w'
            File mode passed to :meth:`write_xyz` for the temporary XYZ.
        overwrite : bool, default True
            Whether to overwrite *filename* if it already exists.
        cleanup : bool, default True
            Remove the auto-generated temporary XYZ file after conversion.
        **kwargs
            Unused; accepted for compatibility with :meth:`write` kwargs.

        Raises
        ------
        ImportError
            If Open Babel (``openbabel``) is not installed.
        ValueError
            If the temporary XYZ cannot be read, or Open Babel cannot write
            the requested format.
        """
        # kwargs reserved for write() passthrough; unused here
        del kwargs

        with self._temp_xyz_path(mode=mode, cleanup=cleanup) as xyz_filename:
            logger.debug(
                f"Using temporary XYZ {xyz_filename} for Open Babel "
                f"write (format={format})."
            )
            try:
                from openbabel import pybel
            except ImportError as exc:
                raise ImportError(
                    f"Writing format '{format}' via Open Babel requires "
                    "openbabel. Install with: "
                    "``conda install -c conda-forge openbabel``"
                ) from exc

            xyz_mol = next(pybel.readfile("xyz", xyz_filename), None)
            if xyz_mol is None:
                raise ValueError(
                    f"Unable to read molecule from temporary XYZ "
                    f"{xyz_filename}"
                )

            logger.info(
                f"Writing Molecule {self!r} to {filename} via Open Babel "
                f"(format={format}, overwrite={overwrite})"
            )
            try:
                xyz_mol.write(format, filename, overwrite=overwrite)
            except Exception as exc:
                raise ValueError(
                    f"Open Babel could not write format '{format}' to "
                    f"{filename}: {exc}"
                ) from exc

    def _write_gaussian_coordinates(self, f, fragment_ids=None):
        """
        Write coordinates in Gaussian format.

        Args:
            f (file): File object to write coordinates to.
            fragment_ids (list[int], optional): Per-atom fragment IDs,
                written as ``Element(Fragment=n)`` atom labels.
        """
        assert self.symbols is not None, "Symbols to write should not be None!"
        assert (
            self.positions is not None
        ), "Positions to write should not be None!"
        labels = self.chemical_symbols
        if fragment_ids is not None:
            if len(fragment_ids) != self.num_atoms:
                raise ValueError(
                    f"Expected {self.num_atoms} fragment IDs, "
                    f"got {len(fragment_ids)}."
                )
            labels = [
                f"{symbol}(Fragment={fragment_id})"
                for symbol, fragment_id in zip(labels, fragment_ids)
            ]
        if self.frozen_atoms is None or len(self.frozen_atoms) == 0:
            for i, (s, (x, y, z)) in enumerate(zip(labels, self.positions)):
                f.write(f"{s:5} {x:15.10f} {y:15.10f} {z:15.10f}\n")
        else:
            for i, (s, (x, y, z)) in enumerate(zip(labels, self.positions)):
                f.write(
                    f"{s:6} {self.frozen_atoms[i]:5} {x:15.10f} {y:15.10f} {z:15.10f}\n"
                )

    def _write_gaussian_pbc_coordinates(self, f):
        """
        Write the coordinates of the molecule with PBC conditions to a file.
        """
        if self.pbc_conditions is None or not any(self.pbc_conditions):
            # this happens when self.pbc_conditions = [False, False, False]
            # when the structure is read in from e.g., ASE database
            logger.debug("No PBC conditions to write.")
            return
        else:
            logger.debug(f"Writing PBC conditions: {self.pbc_conditions}")
            assert (
                self.translation_vectors is not None
            ), "Translation vectors should not be None when PBC conditions are given!"
            for i in range(len(self.translation_vectors)):
                f.write(
                    f"TV    {self.translation_vectors[i][0]:15.10f} "
                    f"{self.translation_vectors[i][1]:15.10f} "
                    f"{self.translation_vectors[i][2]:15.10f}\n"
                )

    def _write_orca_coordinates(self, f):
        """
        Write coordinates in ORCA format.
        """
        assert self.symbols is not None, "Symbols to write should not be None!"
        assert (
            self.positions is not None
        ), "Positions to write should not be None!"

        # if self.frozen_atoms is None:
        # commented above out since with frozen atom
        # or not, the geometry is written the same way
        for i, (s, (x, y, z)) in enumerate(
            zip(self.chemical_symbols, self.positions)
        ):
            f.write(f"{s:5} {x:15.10f} {y:15.10f} {z:15.10f}\n")

    def _write_orca_pbc_coordinates(self, f):
        """
        Write PBC coordinates for ORCA.
        """
        # ORCA cannot do PBC calculations
        pass

    def _determine_level_from_atom_index(self, atom_index):
        """Determine the partition level of
        an atom based on its integer index."""
        atom_index = str(atom_index)
        if self.high_level_atoms is not None:
            if atom_index in self.high_level_atoms:
                return "H"
            elif self.medium_level_atoms:
                if atom_index in self.medium_level_atoms:
                    return "M"
            else:
                # if high level atoms is given, then
                # low level atoms will be needed
                return "L"
        else:
            return None

    def __repr__(self):
        """
        Return string representation of molecule.
        """
        return f"{self.__class__.__name__}<{self.chemical_formula},energy: {self.energy}>"

    def __str__(self):
        """
        Return string representation of molecule.
        """
        return f"{self.__class__.__name__}<{self.empirical_formula},energy: {self.energy}>"

    @property
    def distance_matrix(self):
        """
        Compute pairwise distance matrix.
        """
        return cdist(self.positions, self.positions)

    def determine_bond_order_one_bond(self, bond_length, bond_cutoff):
        """
        Determine bond order for single bond based on length and cutoff.
        """
        for bond_type, multiplier in [
            ("triple", 3),
            ("double", 2),
            ("aromatic", 1.5),
            ("single", 1),
        ]:
            if (
                bond_length
                < bond_cutoff * self.bond_length_multipliers[bond_type]
            ):
                return multiplier
        return 0  # No bond

    def determine_bond_order(self, bond_length, bond_cutoff):
        """
        Vectorized determination of bond order based on bond length and cutoff.
        """
        multipliers = np.array([3, 2, 1.5, 1])
        bond_types = ["triple", "double", "aromatic", "single"]

        # Compute bond order matrix
        bond_multiplier_matrix = np.array(
            [
                self.bond_length_multipliers[bond_type]
                for bond_type in bond_types
            ]
        )

        valid_bond = bond_length[..., np.newaxis] < (
            bond_cutoff[..., np.newaxis] * bond_multiplier_matrix
        )
        # np.maximum.reduce avoids ndarray.max, which can break when ASE
        # reloads NumPy under coverage.py branch tracing (_NoValue TypeError).
        bond_order = np.maximum.reduce(
            np.where(valid_bond, multipliers, 0), axis=-1
        )

        return bond_order

    def bond_lengths(self):
        """
        Get all bond distances in the molecule.
        """
        # get all bond distances in the molecule
        return self.get_all_distances()

    def get_all_distances(self):
        """
        Calculate all pairwise atomic distances in the molecule.
        """
        bond_distances = []
        for i in range(self.num_atoms):
            for j in range(i + 1, self.num_atoms):
                bond_distances.append(
                    np.linalg.norm(self.positions[i] - self.positions[j])
                )
        return bond_distances

    def to_cosmorsxyz(self):
        """
        Convert Molecule to COSMORSXYZ format string.
        """
        lines = [f"{self.num_atoms}", f"{self.charge} {self.multiplicity}"]
        for symbol, pos in zip(self.symbols, self.positions):
            lines.append(
                f"{symbol:>4} {pos[0]:12.6f} {pos[1]:12.6f} {pos[2]:12.6f}"
            )
        return "\n".join(lines)

    def write_cosmorsxyz(self, filename, mode="w", **kwargs):
        """
        Write molecule to .cosmorsxyz format file.

        Args:
            filename (str): Output cosmorsxyz file path
            mode (str): File write mode
            **kwargs: Additional keyword arguments (unused)
        """
        with open(filename, mode, encoding="utf-8") as f:
            f.write(self.to_cosmorsxyz())
            f.write("\n")

    def to_smiles(self):
        """
        Convert molecule to SMILES string.
        """
        # Create an RDKit molecule
        rdkit_mol = self.to_rdkit()

        # Convert RDKit molecule to SMILES
        return Chem.MolToSmiles(rdkit_mol)

    def to_pdb(
        self,
        flavor=0,
        add_bonds=True,
        bond_cutoff_buffer=None,
        adjust_H=True,
    ):
        """
        Convert molecule to PDB format string.

        Args:
            flavor (int): Formatting options for PDB output:
                - flavor & 1: Write MODEL/ENDMDL lines around each record
                - flavor & 2: Don't write any CONECT records
                - flavor & 4: Write CONECT records in both directions
                - flavor & 8: Don't use multiple CONECTs to encode bond order
                - flavor & 16: Write MASTER record
                - flavor & 32: Write TER record
                - TODO: this may be simplified in the future to use more intuitive
                  TODO: boolean flags (specifiable via CLI) instead of bitwise flavor
            add_bonds (bool): Flag to add bonds to molecule or not. Default True.
                If bond detection fails, will retry without bonds.
            bond_cutoff_buffer (float): Additional buffer for bond cutoff distance.
            adjust_H (bool): Adjust bond distances to H atoms.

        Returns:
            str: PDB format string representation of the molecule

        Note:
            If bond detection fails due to kekulization issues, the method
            will automatically retry without bonds and log a warning.
            ``Molecule`` exports its single stored geometry; conformer
            selection is not supported.
        """
        from chemsmart.io.pdb.pdbfile import PDBFile

        # Try to create an RDKit molecule with bonds first
        try:
            rdkit_mol = self.to_rdkit(
                add_bonds=add_bonds,
                bond_cutoff_buffer=bond_cutoff_buffer,
                adjust_H=adjust_H,
            )
            pdb_block = Chem.MolToPDBBlock(rdkit_mol, flavor=flavor)
            return PDBFile.format_pdb_block(self, pdb_block)
        except (
            Chem.AtomKekulizeException,
            Chem.KekulizeException,
        ) as kekulize_error:
            # If kekulization fails, retry without bonds
            if add_bonds:
                logger.warning(
                    f"Bond detection failed with kekulization error: {kekulize_error}. "
                    "Retrying PDB conversion without bonds."
                )
                rdkit_mol = self.to_rdkit(add_bonds=False)
                pdb_block = Chem.MolToPDBBlock(rdkit_mol, flavor=flavor)
                return PDBFile.format_pdb_block(self, pdb_block)
            else:
                raise

    def delete_atoms_by_indices(self, atom_indices, *, one_based=True):
        """Return a new :class:`Molecule` with the specified atoms removed.

        Accepts one or more atom indices, builds a boolean keep-mask, and
        constructs a fresh ``Molecule`` containing only the retained atoms.
        Per-atom arrays (``frozen_atoms``, ``forces``, ``velocities``,
        ``vibrational_modes``) are filtered accordingly; per-mode scalars
        (frequencies, reduced masses, …) are passed as-is since
        ``Molecule.__init__`` wraps them in a new ``list`` internally.

        Args:
            atom_indices (int | Iterable[int]): Index or indices of atoms
                to delete.
            one_based (bool): If ``True`` (default) the indices are
                interpreted as 1-based (matching Gaussian / ORCA
                conventions).  Set to ``False`` for 0-based indexing.

        Returns:
            Molecule: A new molecule without the deleted atoms.

        Raises:
            ValueError: If *atom_indices* is ``None``, any index is out of
                range, or removing the atoms would leave an empty molecule.
            TypeError: If *atom_indices* is neither ``int`` nor iterable.

        Example::

            mol = Molecule.from_filepath("phenol.xyz")
            phenoxide = mol.delete_atoms_by_indices(atom_indices=13)        # 1-based
            phenoxide = mol.delete_atoms_by_indices(atom_indices=[13])
            phenoxide = mol.delete_atoms_by_indices(atom_indices=12, one_based=False)
        """
        if atom_indices is None:
            raise ValueError(
                "atom_indices must be provided when deleting atoms"
            )

        if isinstance(atom_indices, int):
            indices = [atom_indices]
        else:
            try:
                indices = list(atom_indices)
            except TypeError as exc:
                raise TypeError(
                    "atom_indices must be an int or iterable of ints"
                ) from exc

        if not indices:
            return copy.deepcopy(self)

        zero_indices = []
        for idx in indices:
            try:
                idx_int = int(idx)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"Atom index '{idx}' is not a valid integer"
                ) from exc
            zero_indices.append(idx_int - 1 if one_based else idx_int)

        zero_indices = sorted(set(zero_indices))
        total_atoms = len(self.symbols)

        for idx in zero_indices:
            if idx < 0 or idx >= total_atoms:
                label = idx + 1 if one_based else idx
                raise ValueError(
                    f"Atom index {label} out of range for molecule "
                    f"with {total_atoms} atoms"
                )

        keep_mask = np.ones(total_atoms, dtype=bool)
        keep_mask[zero_indices] = False

        if not keep_mask.any():
            raise ValueError(
                "Deleting the requested atoms would leave an empty molecule"
            )

        def _filter(seq):
            """Filter a per-atom list/array; return None if input is None."""
            if seq is None:
                return None
            arr = np.asarray(seq)
            if arr.shape[0] == total_atoms:
                return (
                    arr[keep_mask].tolist()
                    if isinstance(seq, list)
                    else arr[keep_mask].copy()
                )
            return seq

        new_vib_modes = (
            [np.asarray(m)[keep_mask].copy() for m in self.vibrational_modes]
            if self.vibrational_modes
            else None
        )

        return Molecule(
            symbols=[s for s, k in zip(self.symbols, keep_mask) if k],
            positions=np.asarray(self.positions)[keep_mask],
            charge=self.charge,
            multiplicity=self.multiplicity,
            frozen_atoms=_filter(self.frozen_atoms),
            pbc_conditions=self.pbc_conditions,
            translation_vectors=self.translation_vectors,
            energy=self.energy,
            forces=_filter(self.forces),
            velocities=_filter(self.velocities),
            vibrational_frequencies=self.vibrational_frequencies,
            vibrational_reduced_masses=self.vibrational_reduced_masses,
            vibrational_force_constants=self.vibrational_force_constants,
            vibrational_ir_intensities=self.vibrational_ir_intensities,
            vibrational_mode_symmetries=self.vibrational_mode_symmetries,
            vibrational_modes=new_vib_modes,
            info=self.info,
        )

    def to_rdkit(
        self,
        add_bonds=True,
        bond_cutoff_buffer=None,
        adjust_H=True,
        bond_method="chemsmart",
    ):
        """Convert Molecule object to RDKit Mol
        with proper stereochemistry handling.
        Args:
            add_bonds (bool): Flag to add bonds to molecule or not.
            bond_cutoff_buffer (float | None): Additional
            buffer for bond cutoff distance.
            From testing, see test_resonance_handling,
            it seems that a value of 0.1Å
            works for ozone, acetone, benzene,
            and probably other molecules, too.
            By default, bond orders use GRAPH_BOND_ORDER_BUFFER, and pairs of
            non-hydrogen atoms within GRAPH_CONNECTIVITY_BUFFER that this
            misses are added as single bonds, as in to_graph().
            adjust_H (bool): Adjust bond distances to H atoms.
            bond_method (str): Method used to perceive bonds. ``"chemsmart"``
                preserves the existing distance-based bond detection, while
                ``"rdkit"`` uses RDKit to determine connectivity and bond
                orders. Defaults to ``"chemsmart"``.
        Returns:
            RDKit Mol: RDKit molecule object.
        """

        if bond_method not in {"chemsmart", "rdkit"}:
            raise ValueError(
                "bond_method must be either 'chemsmart' or 'rdkit'"
            )

        if bond_method == "rdkit":
            if not add_bonds:
                raise ValueError(
                    "add_bonds=False is incompatible with bond_method='rdkit'"
                )

            xyz_lines = [str(self.num_atoms), ""]
            xyz_lines.extend(
                f"{symbol} {x:.10f} {y:.10f} {z:.10f}"
                for symbol, (x, y, z) in zip(
                    self.chemical_symbols, self.positions
                )
            )
            xyz_block = "\n".join(xyz_lines) + "\n"

            rdkit_mol = Chem.MolFromXYZBlock(xyz_block)
            if rdkit_mol is None:
                raise ValueError(
                    "RDKit failed to create a molecule from XYZ coordinates."
                )

            charge = 0 if self.charge is None else int(self.charge)
            rdDetermineBonds.DetermineBonds(rdkit_mol, charge=charge)
            Chem.SanitizeMol(rdkit_mol)
            return rdkit_mol

        # Create molecule and add atoms
        rdkit_mol = Chem.RWMol()

        # Add atoms with correct element types
        for symbol in self.symbols:
            rdkit_mol.AddAtom(Chem.Atom(symbol))

        # Apply bond detection algorithm if requested
        if add_bonds:
            rdkit_mol = self._add_bonds_to_rdkit_mol(
                rdkit_mol, bond_cutoff_buffer, adjust_H
            )

        # Create conformer with 3D coordinates
        conformer = rdchem.Conformer(len(self.symbols))
        for i, pos in enumerate(self.positions):
            conformer.SetAtomPosition(i, Point3D(*pos))
        rdkit_mol.AddConformer(conformer)

        # Compute valences (Fix for getNumImplicitHs issue)
        rdkit_mol.UpdatePropertyCache(strict=False)

        # Partial sanitization for stereochemistry detection
        # Chem.SanitizeMol(rdkit_mol,
        # Chem.SANITIZE_ALL ^ Chem.SANITIZE_ADJUSTHS
        # ^ Chem.SANITIZE_SETAROMATICITY)

        # I comment the following out since we
        # do not want to modify the molecule
        # Validate the RDKit molecule
        # try:
        #     Chem.SanitizeMol(rdkit_mol)
        # except Chem.AtomValenceException as e:
        #     raise ValueError(f"Sanitization failed: {e}") from e

        # Detect stereochemistry from 3D coordinates
        Chem.AssignStereochemistryFrom3D(rdkit_mol, conformer.GetId())
        Chem.AssignAtomChiralTagsFromStructure(rdkit_mol, conformer.GetId())

        # Force update of stereo flags
        Chem.FindPotentialStereoBonds(rdkit_mol, cleanIt=True)

        return rdkit_mol.GetMol()

    def get_rdkit_hash(self, ignore_hydrogens=False):
        """Return the canonical RDKit molecular-graph hash.

        Args:
            ignore_hydrogens (bool): Whether to remove hydrogens before
                calculating the hash. Defaults to False.

        Returns:
            str: Canonical SMILES hash generated by RDKit.
        """
        rdkit_mol = self.to_rdkit(bond_method="rdkit")
        if ignore_hydrogens:
            rdkit_mol = Chem.RemoveHs(rdkit_mol)
        return rdMolHash.MolHash(
            rdkit_mol, rdMolHash.HashFunction.CanonicalSmiles
        )

    def to_rdkit_connectivity_graph(self) -> nx.Graph:
        """Build an element-labeled connectivity graph using RDKit perception."""
        xyz_lines = [str(self.num_atoms), ""]
        xyz_lines.extend(
            f"{symbol} {x:.10f} {y:.10f} {z:.10f}"
            for symbol, (x, y, z) in zip(self.chemical_symbols, self.positions)
        )
        xyz_block = "\n".join(xyz_lines) + "\n"

        rdkit_mol = Chem.MolFromXYZBlock(xyz_block)
        if rdkit_mol is None:
            raise ValueError(
                "RDKit failed to create a molecule from XYZ coordinates."
            )

        rdDetermineBonds.DetermineConnectivity(rdkit_mol)

        graph = nx.Graph()
        for atom in rdkit_mol.GetAtoms():
            graph.add_node(atom.GetIdx(), element=atom.GetSymbol())
        for bond in rdkit_mol.GetBonds():
            graph.add_edge(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())

        return graph

    def _is_long_bond(self, i, j, distance):
        """Return True if a pair with no bond order is still bonded.

        Hydrogen pairs are excluded, so that hydrogen bonds stay unbonded.
        """
        if "H" in (self.symbols[i], self.symbols[j]):
            return False
        return distance < get_bond_cutoff(
            self.symbols[i], self.symbols[j], GRAPH_CONNECTIVITY_BUFFER
        )

    def _add_bonds_to_rdkit_mol(
        self, rdkit_mol, bond_cutoff_buffer=None, adjust_H=True
    ):
        """
        Add bonds to the RDKit molecule.
        """
        detect_long_bonds = bond_cutoff_buffer is None
        if detect_long_bonds:
            bond_cutoff_buffer = GRAPH_BOND_ORDER_BUFFER

        distances = self.distance_matrix
        for i in range(len(self.symbols)):
            for j in range(i + 1, len(self.symbols)):
                if adjust_H:
                    if self.symbols[i] == "H" and self.symbols[j] == "H":
                        # bond length of H-H is 0.74 Å
                        # covalent radius of H is 0.31 Å
                        cutoff_buffer = 0.2
                    elif self.symbols[i] == "H" or self.symbols[j] == "H":
                        # C-H bond distance of ~ 1.09 Å
                        # N-H bond distance of ~ 1.01 Å
                        # O-H bond distance of ~ 0.96 Å
                        # covalent radius of C is  0.76,
                        # covalent radius of N is 0.71,
                        # covalent radius of O is 0.66,
                        cutoff_buffer = 0.1
                    else:
                        cutoff_buffer = bond_cutoff_buffer
                else:
                    cutoff_buffer = 0.3  # default buffer
                cutoff = get_bond_cutoff(
                    self.symbols[i], self.symbols[j], cutoff_buffer
                )
                bond_order = self.determine_bond_order_one_bond(
                    bond_length=distances[i, j], bond_cutoff=cutoff
                )
                if (
                    bond_order == 0
                    and detect_long_bonds
                    and self._is_long_bond(i, j, distances[i, j])
                ):
                    bond_order = 1
                logger.debug(f"bond order: {bond_order}")
                if bond_order > 0:
                    bond_type = {
                        1: Chem.BondType.SINGLE,
                        1.5: Chem.BondType.AROMATIC,
                        2: Chem.BondType.DOUBLE,
                        3: Chem.BondType.TRIPLE,
                    }[bond_order]
                    rdkit_mol.AddBond(i, j, bond_type)
        return rdkit_mol

    def _add_bonds_to_rdkit_mol_vectorized(
        self, rdkit_mol, bond_cutoff_buffer=None, adjust_H=True
    ):
        """
        Add bonds to the RDKit molecule using a
        vectorized approach to compute bond orders.
        """
        detect_long_bonds = bond_cutoff_buffer is None
        if detect_long_bonds:
            bond_cutoff_buffer = GRAPH_BOND_ORDER_BUFFER

        num_atoms = len(self.symbols)

        # 1. Build an NxN cutoff matrix
        cutoff_matrix = np.zeros((num_atoms, num_atoms))
        for i in range(num_atoms):
            for j in range(i + 1, num_atoms):
                # Decide on a pair-specific buffer
                if adjust_H:
                    if self.symbols[i] == "H" and self.symbols[j] == "H":
                        # bond length of H-H is ~0.74 Å
                        cutoff_buffer_ij = 0.2
                    elif self.symbols[i] == "H" or self.symbols[j] == "H":
                        # bond length to H is ~1.0–1.1 Å
                        cutoff_buffer_ij = 0.1
                    else:
                        cutoff_buffer_ij = bond_cutoff_buffer
                else:
                    cutoff_buffer_ij = 0.3  # some default if not adjusting H

                cutoff_ij = get_bond_cutoff(
                    self.symbols[i], self.symbols[j], cutoff_buffer_ij
                )
                cutoff_matrix[i, j] = cutoff_ij
                cutoff_matrix[j, i] = cutoff_ij

        # 2. Vectorized bond order calculation
        distances = self.distance_matrix  # a property that recomputes each use
        bond_orders = self.determine_bond_order(
            bond_length=distances,  # NxN distances
            bond_cutoff=cutoff_matrix,  # NxN cutoffs
        )

        # 3. Add edges (bonds) for non-zero bond orders
        bond_type_map = {
            1.0: Chem.BondType.SINGLE,
            1.5: Chem.BondType.AROMATIC,
            2.0: Chem.BondType.DOUBLE,
            3.0: Chem.BondType.TRIPLE,
        }

        for i in range(num_atoms):
            for j in range(i + 1, num_atoms):
                bo = bond_orders[i, j]
                if (
                    bo == 0
                    and detect_long_bonds
                    and self._is_long_bond(i, j, distances[i, j])
                ):
                    bo = 1.0
                if bo > 0:
                    bond_type = bond_type_map.get(bo, Chem.BondType.SINGLE)
                    rdkit_mol.AddBond(i, j, bond_type)

        return rdkit_mol

    @property
    def rdkit_fingerprints(self):
        """
        Return RDKit molecular fingerprints.
        """
        rdkit_mol = self.to_rdkit()
        return Chem.RDKFingerprint(rdkit_mol)

    @property
    def bond_orders(self):
        """
        Return a list of bond orders from the molecular graph.
        Note that in conformers analysis, the bond orders should
        be the same for all conformers. In those cases, its best
        to use get_bond_orders_from_rdkit_mol(bond_cutoff_buffer=0.0)
        or get_bond_orders_from_graph(bond_cutoff_buffer=0.0) directly.
        """
        try:
            return self.get_bond_orders_from_graph()
        except Exception:
            return self.get_bond_orders_from_rdkit_mol()

    def get_bond_orders_from_rdkit_mol(self, **kwargs):
        """
        Return a list of bond orders from the RDKit molecule.
        """
        return [
            bond.GetBondTypeAsDouble()
            for bond in self.to_rdkit(**kwargs).GetBonds()
        ]

    def get_bond_orders_from_graph(self, **kwargs):
        """
        Return a list of bond orders from the molecular graph.
        """
        graph = self.to_graph(**kwargs)
        bond_orders = []
        for bond in graph.edges.values():
            bond_orders.append(bond["bond_order"])
        return bond_orders

    def to_graph(self, bond_cutoff_buffer=None, adjust_H=True) -> nx.Graph:
        """
        Convert a Molecule object to a connectivity
        graph with vectorized calculations.
        Bond cutoff value determines the maximum distance between two atoms
        to add a graph edge between them.
        Bond cutoff is obtained using Covalent
        Radii between the atoms via 𝑅_cutoff = 𝑅_𝐴 + 𝑅_𝐵 + tolerance_buffer.
        Args:
            bond_cutoff_buffer (float | None): Additional buffer for bond
            cutoff distance, used for both connectivity and bond orders. By
            default, bond orders use GRAPH_BOND_ORDER_BUFFER, and pairs of
            non-hydrogen atoms within GRAPH_CONNECTIVITY_BUFFER that this
            misses are added as single bonds.
            adjust_H (bool): Whether to adjust hydrogen bond cutoffs.

        Returns:
            nx.Graph: A networkx graph object representing the molecule.
        """

        detect_long_bonds = bond_cutoff_buffer is None
        if detect_long_bonds:
            bond_cutoff_buffer = GRAPH_BOND_ORDER_BUFFER

        G = nx.Graph()
        positions = np.array(self.positions)
        symbols = np.array(self.chemical_symbols)
        num_atoms = len(symbols)

        # Add nodes
        for i, symbol in enumerate(symbols):
            G.add_node(i, element=symbol)

        # Compute distance matrix if not already available
        distance_matrix = np.linalg.norm(
            positions[:, np.newaxis] - positions, axis=2
        )

        # Compute bond cutoff matrix
        cutoff_matrix = np.zeros((num_atoms, num_atoms))
        long_bond_cutoff_matrix = np.zeros((num_atoms, num_atoms))

        for i in range(num_atoms):
            for j in range(i + 1, num_atoms):
                element_i, element_j = str(symbols[i]), str(symbols[j])

                cutoff_buffer = bond_cutoff_buffer
                if adjust_H:
                    if element_i == "H" and element_j == "H":
                        cutoff_buffer = 0.12
                    elif element_i == "H" or element_j == "H":
                        cutoff_buffer = 0.05

                cutoff_matrix[i, j] = cutoff_matrix[j, i] = get_bond_cutoff(
                    element_i, element_j, cutoff_buffer
                )
                if detect_long_bonds and "H" not in (element_i, element_j):
                    long_bond_cutoff_matrix[i, j] = long_bond_cutoff_matrix[
                        j, i
                    ] = get_bond_cutoff(
                        element_i, element_j, GRAPH_CONNECTIVITY_BUFFER
                    )

        # Determine bond orders
        bond_orders = self.determine_bond_order(
            bond_length=distance_matrix, bond_cutoff=cutoff_matrix
        )
        is_long_bond = (bond_orders == 0) & (
            distance_matrix < long_bond_cutoff_matrix
        )
        bond_orders = np.where(is_long_bond, 1.0, bond_orders)

        # Add edges where bond order > 0
        i_indices, j_indices = np.where(bond_orders > 0)

        for i, j in zip(i_indices, j_indices):
            if i < j:  # Avoid duplicate edges
                G.add_edge(i, j, bond_order=bond_orders[i, j])

        return G

    def to_graph_non_vectorized(
        self, bond_cutoff_buffer=None, adjust_H=True
    ) -> nx.Graph:
        """Convert a Molecule object to a connectivity graph, non-vectorized.
        Bond cutoff value determines the maximum distance between two atoms
        to add a graph edge between them.
        Bond cutoff is obtained using Covalent
        Radii between the atoms via 𝑅_cutoff = 𝑅_𝐴 + 𝑅_𝐵 + tolerance_buffer.
        Args:
            bond_cutoff_buffer (float | None): Additional buffer for bond
            cutoff distance. See to_graph() for the default behaviour.
        Returns:
            nx.Graph: A networkx graph object representing the molecule.
        """
        detect_long_bonds = bond_cutoff_buffer is None
        if detect_long_bonds:
            bond_cutoff_buffer = GRAPH_BOND_ORDER_BUFFER

        G = nx.Graph()
        positions = self.positions

        # add nodes
        chemical_symbols = self.chemical_symbols
        for i, symbol in enumerate(chemical_symbols):
            G.add_node(i, element=symbol)

        # Add edges (bonds) with bond order
        distances = self.distance_matrix
        for i in range(len(positions)):
            for j in range(i + 1, len(positions)):
                element_i, element_j = (
                    chemical_symbols[i],
                    chemical_symbols[j],
                )

                cutoff_buffer = bond_cutoff_buffer

                if adjust_H:
                    if element_i == "H" and element_j == "H":
                        # bond length of H-H is 0.74 Å
                        # covalent radius of H is 0.31 Å
                        cutoff_buffer = 0.12
                    elif element_i == "H" or element_j == "H":
                        # C-H bond distance of ~ 1.09 Å
                        # N-H bond distance of ~ 1.01 Å
                        # O-H bond distance of ~ 0.96 Å
                        # covalent radius of C is  0.76,
                        # covalent radius of N is 0.71,
                        # covalent radius of O is 0.66,
                        cutoff_buffer = 0.05

                cutoff = get_bond_cutoff(
                    self.symbols[i], self.symbols[j], cutoff_buffer
                )
                bond_order = self.determine_bond_order_one_bond(
                    bond_length=distances[i, j], bond_cutoff=cutoff
                )
                if (
                    bond_order == 0
                    and detect_long_bonds
                    and self._is_long_bond(i, j, distances[i, j])
                ):
                    bond_order = 1.0
                if bond_order > 0:
                    G.add_edge(i, j, bond_order=bond_order)
        return G

    def to_ase(self):
        """
        Convert molecule object to ASE atoms object, with
        energy and forces in eV and eV per Angstrom, respectively.
        """
        from ase import units

        from .atoms import AtomsChargeMultiplicity

        logger.info("Converting molecule to ASE Atoms object.")

        # convert energy and forces to ASE-compatible
        # units if they are not None
        energy = self.energy
        if energy is not None:
            logger.debug(f"Converting energy from {energy} Hartree to eV")
            energy = energy * units.Hartree
            logger.debug(f"Converted energy from Hartree to eV: {energy} eV")
        forces = self.forces
        if forces is not None:
            logger.debug(
                f"Converting forces from {forces} Hartree/Bohr to eV/Å."
            )
            forces = forces * units.Hartree / units.Bohr
            logger.debug(
                f"Converted forces from Hartree/Bohr to eV/Å: {forces} eV/Å."
            )

        return AtomsChargeMultiplicity(
            symbols=self.chemical_symbols,
            positions=self.positions,
            pbc=self.pbc,
            cell=self.translation_vectors,
            charge=self.charge,
            multiplicity=self.multiplicity,
            frozen_atoms=self.frozen_atoms,
            energy=energy,
            forces=forces,
            velocities=self.velocities,
            info=self.info,
        )

    def to_pymatgen(self):
        """
        Convert molecule object to pymatgen IStructure.
        """

        from pymatgen.io.ase import AseAtomsAdaptor

        return AseAtomsAdaptor.get_molecule(atoms=self.to_ase())

    def to_X_data(self, wbo=False):
        """
        Convert molecule object to X_data for ML models.
        """
        if self.positions is None:
            raise ValueError(
                "Positions are not available in the molecule object."
            )

        # Ensure energy is always included
        energy_array = np.array(
            [self.energy if self.energy is not None else 0.0]
        )  # Ensures shape (1,)
        positions_array = (
            np.array(self.positions).flatten().reshape(1, -1)
        )  # Ensures shape (1, num_atoms*3)

        # Concatenate energy and positions
        X = np.hstack(
            [energy_array.reshape(1, -1), positions_array]
        )  # Ensures (1, num_features)
        if wbo:
            # Add Wiberg bond orders if requested
            bond_orders = np.array(self.bond_orders).flatten()
            bond_orders = bond_orders.reshape(1, -1)
            X = np.hstack([X, bond_orders])

        return X

    @property
    def soap_descriptors(self):
        """
        Return default SOAP descriptors for the molecule.
        """
        return self.calculate_soap()

    def calculate_soap(
        self,
        *,
        r_cut=6.0,
        n_max=8,
        l_max=6,
        sigma=1.0,
        species=None,
        centers=None,
        aggregation=None,
    ):
        """Compute SOAP descriptors from this molecule's geometry.

        Uses the built-in NumPy/SciPy SOAP implementation (numerically
        matching DScribe 2.1.2 GTO SOAP). Only finite (non-periodic)
        molecules are supported; active PBC flags and non-empty translation
        vectors are rejected.

        Args:
            r_cut (float): Cutoff radius in Å. Must be greater than 1 Å.
                Matching DScribe 2.1.2, neighbors within
                ``r_cut + sigma * sqrt(-2 * ln(1e-3))`` also contribute.
                Default ``6.0``.
            n_max (int): Number of radial basis functions. Default ``8``.
            l_max (int): Maximum angular momentum. Must be in
                ``0..20``. Default ``6``.
            sigma (float): Gaussian width in Å (standard deviation). Default
                ``1.0``.
            species (sequence of str, optional): Explicit SOAP species
                basis. When omitted, a sorted unique list of this
                molecule's elements is used. Pass a shared list for
                comparable features across a dataset. Symbols are
                case-normalized (``fe`` → ``Fe``). Channel order is
                by atomic number (not list order).
            centers (sequence of int, optional): 1-based atom indices on
                which to evaluate SOAP. When omitted, all atoms are used.
                Order is preserved; duplicates overweight aggregations.
            aggregation (str, optional): ``None`` returns local
                per-center vectors ``(n_centers, n_features)``.
                ``"mean"`` / ``"sum"`` average or sum local power spectra
                post-hoc (outer-average equivalent).

        Returns:
            numpy.ndarray: Dense ``float64`` SOAP feature array.

        Raises:
            ValueError: For invalid inputs, active PBC, or translation
                vectors.
        """
        from chemsmart.analysis.soap import calculate_soap

        return calculate_soap(
            self,
            r_cut=r_cut,
            n_max=n_max,
            l_max=l_max,
            sigma=sigma,
            species=species,
            centers=centers,
            aggregation=aggregation,
        )

    def vibrationally_displaced(
        self,
        mode_idx,
        amp: float = 0.1,
        nframes: int | None = None,
        phase: float = np.pi / 2,
        normalize: bool = False,
        return_xyz: bool = False,
    ):
        """
        Create a geometry (or trajectory) displaced
        along a *mass-weighted* normal mode.

        Args:
            mode_idx (int): Mode index (1-based, negatives allowed)
            amp (float): Target maximum atomic
            displacement in Å after normalization.
            nframes (int | None): If provided,
            generate that many frames over one period
                [0, 2π); else return a single frame at `phase`.
            phase (float): Phase angle (radians) for the single-frame case.
                Defaults to pi/2 so that sin(phase) = 1.
            normalize (bool): If True, scale the
            (un-weighted) mode so its largest
                per-atom displacement is 1.0,
                making `amp` the max displacement.
            return_xyz (bool): If True and `nframes`
            is set, return a multi-frame XYZ string.

        Returns:
            Molecule | list[Molecule] | str
        """

        if isinstance(mode_idx, (int, np.integer)):
            idx = int(mode_idx)
            logger.debug(f"Displacing vibrational mode number #{idx}")
            if idx < 0:
                mw_mode = np.asarray(self.vibrational_modes[idx], dtype=float)
            else:
                # accept 1-based indices
                mw_mode = np.asarray(
                    self.vibrational_modes[idx - 1], dtype=float
                )
        else:
            raise ValueError("Vibrational mode number should be integer.")

        if mw_mode.shape != (self.num_atoms, 3):
            raise ValueError(
                f"vibrational mode must have shape ({self.num_atoms}, 3); "
                f"got {mw_mode.shape} instead!"
            )

        logger.debug(
            "Convert from mass-weighted mode to Cartesian mode: \n"
            "multiplying by M^{-1/2} * mode"
        )
        cart_mode = mw_mode / np.sqrt(self.masses)[:, None]  # masses in amu

        if normalize:
            logger.debug("normalize so max per-atom displacement = 1")
            per_atom = np.linalg.norm(cart_mode, axis=1)
            max_disp = float(np.max(per_atom, initial=0.0))
            if max_disp == 0.0:
                raise ValueError("Provided vibrational mode has zero norm.")
            cart_mode = cart_mode / max_disp

        R0 = np.asarray(self.positions, float)
        logger.debug(f"Original positions: {R0}")
        symbols = list(self.symbols)

        def make_mol(theta: float):
            """Function to change the positions of the molecule by
            displacing along the vibrational mode."""
            Rt = R0 + (amp * np.sin(theta)) * cart_mode
            Rt_rounded = np.round(Rt, decimals=6)
            logger.debug(f"New positions: {Rt_rounded}")
            m = self.copy()
            m.positions = Rt_rounded
            return m

        if nframes is None:
            logger.debug(f"Return single frame/molecule with phase: {phase}")
            return make_mol(phase)

        thetas = np.linspace(0.0, 2.0 * np.pi, int(nframes), endpoint=False)
        frames = [make_mol(t) for t in thetas]
        logger.debug(
            f"Return {len(frames)} number of frames/molecules as a list."
        )

        if return_xyz:
            lines = []
            for t, m in zip(thetas, frames):
                lines.append(str(len(symbols)))
                lines.append(f"vib frame t={t:.6f} rad, amp={amp:.4f} Å")
                for s, (x, y, z) in zip(symbols, m.positions):
                    lines.append(f"{s:4s} {x: .6f} {y: .6f} {z: .6f}")
            return "\n".join(lines)

        return frames


class CoordinateBlock:
    """
    Class to create coordinate block object to abstract the geometry.
    """

    def __init__(self, coordinate_block):
        """
        Accepts a coordinate block either as text string or as a list of lines.
        If former, then convert to the latter before future usage.
        """
        coordinate_block_list = []
        if isinstance(coordinate_block, str):
            # Parse text format with newline separation
            for line in coordinate_block.split("\n"):
                coordinate_block_list.append(line.strip())
        elif isinstance(coordinate_block, list):
            # Use list format directly
            coordinate_block_list = coordinate_block
        else:
            raise TypeError(
                f"Coordinate block must be str or list, "
                f"got {type(coordinate_block)} instead!"
            )
        self.coordinate_block = coordinate_block_list

    @property
    def chemical_symbols(self):
        """
        Returns a list of chemical symbols for the molecule.
        """
        return self._get_symbols()

    @property
    def positions(self):
        """
        Returns a list of positions for the molecule.
        """
        return self._get_positions()

    @property
    def translation_vectors(self):
        """
        Return a list of translation vectors for systems with pbc.
        """
        return self._get_translation_vectors()

    @property
    def symbols(self) -> Symbols:
        """
        Returns a Symbols object.
        """
        return Symbols.fromsymbols(symbols=self.chemical_symbols)

    @property
    def molecule(self) -> Molecule:
        """
        Returns a molecule object.
        """
        return self.convert_coordinate_block_list_to_molecule()

    @property
    def constrained_atoms(self):
        """
        Returns a list of constraints in Gaussian
        format where 0 means unconstrained
        and -1 means constrained.
        """
        return self._get_constraints()

    @property
    def partitions(self):
        """Returns a list of partition levels for the atoms."""
        return self._get_partitions()

    @property
    def fragment_ids(self):
        """Return per-atom Gaussian ``Fragment=n`` IDs, or None if unlabelled.

        Atoms without a label get None, so a partial assignment can be
        reported by the caller instead of being silently renumbered.
        """
        ids = []
        for line_elements in self._atom_line_elements():
            match = re.search(
                gaussian_fragment_id_pattern, line_elements[0], re.IGNORECASE
            )
            ids.append(int(match.group(1)) if match else None)
        return ids if any(i is not None for i in ids) else None

    def convert_coordinate_block_list_to_molecule(self):
        """
        Function to convert coordinate block
        supplied as text or as a list of lines into
        Molecule class.
        """
        partitions, high_level_atoms, medium_level_atoms, low_level_atoms = (
            self.partitions
        )
        if not partitions:
            return Molecule(
                symbols=self.symbols,
                positions=self.positions,
                frozen_atoms=self.constrained_atoms,
                pbc_conditions=self.pbc_conditions,
                translation_vectors=self.translation_vectors,
            )
        else:
            return QMMMMolecule(
                symbols=self.symbols,
                positions=self.positions,
                frozen_atoms=self.constrained_atoms,
                pbc_conditions=self.pbc_conditions,
                translation_vectors=self.translation_vectors,
                high_level_atoms=high_level_atoms,
                medium_level_atoms=medium_level_atoms,
                low_level_atoms=low_level_atoms,
                mm_atom_info=QMMMMolecule.mm_atom_info_from_coordinate_lines(
                    self.coordinate_block
                ),
            )

    def _get_symbols(self):
        symbols = []

        def _token_to_symbol(token):
            token = str(token).strip()
            try:
                return p.to_symbol(atomic_number=int(token))
            except ValueError:
                pass

            try:
                float_token = float(token)
                if float_token.is_integer():
                    return p.to_symbol(atomic_number=int(float_token))
            except ValueError:
                pass

            m = re.match(r"^([A-Za-z][a-z]?)", token)
            if m:
                return p.to_element(element_str=m.group(1))
            return p.to_element(element_str=token)

        for line in self.coordinate_block:
            line_elements = line.split()
            # assert len(line_elements) == 4, (
            # f'The geometry specification, `Symbol
            # x y z` line should have 4 members \n'
            # f'but is {len(line_elements)} instead!')
            # not true for some cubes where the
            # atomic number is repeated as a float:
            # 6    6.000000  -12.064399   -0.057172   -0.099010
            # also not true for Gaussian QM/MM calculations where "H" or "L" is
            # indicated at the end of the line

            if (
                len(line_elements) < 4 or len(line_elements) == 0
            ):  # skip lines that do not contain coordinates
                logger.debug(f"Line {line} has less than 4 line elements!")
                continue

            if (
                line_elements[0].upper() == "TV"
            ):  # cases where PBC system occurs in Gaussian
                logger.debug(f"Skipping line {line} with TV!")
                continue
            if QMMMMolecule._is_charge_multiplicity_line(line_elements):
                # skip the charge and multiplicity
                # line of QM/MM coordinate block
                logger.debug(f"Skipping line {line} with all digit elements!")
                continue

            try:
                symbols.append(_token_to_symbol(line_elements[0]))
            except Exception as e:
                logger.error(
                    f"Unexpected error processing {line_elements[0]}: {str(e)}"
                )
        if len(symbols) == 0:
            raise ValueError(
                f"No symbols found in the coordinate block: {self.coordinate_block}!"
            )
        return symbols

    def _atom_line_elements(self):
        """Yield the tokens of each atom line, in atom order.

        Skips PBC translation vectors (``TV``), lines too short to hold
        coordinates, and charge/multiplicity lines, including the extended
        ONIOM and fragment-guess forms.
        """
        for line in self.coordinate_block:
            if line.startswith("TV"):
                continue
            line_elements = line.split()
            if len(line_elements) < 4:
                continue
            if QMMMMolecule._is_charge_multiplicity_line(line_elements):
                continue
            yield line_elements

    def _get_atomic_numbers_positions_and_constraints(self):
        atomic_numbers = []
        positions = []
        constraints = []
        for line_elements in self._atom_line_elements():
            token = str(line_elements[0]).strip()
            try:
                atomic_number = int(token)
            except ValueError:
                try:
                    float_token = float(token)
                    if float_token.is_integer():
                        atomic_number = int(float_token)
                    else:
                        raise ValueError
                except ValueError:
                    # sanitize token similar to _get_symbols to handle annotated tokens
                    m = re.match(r"^([A-Za-z][a-z]?)", token)
                    if m:
                        atomic_symbol = p.to_element(m.group(1))
                    else:
                        atomic_symbol = p.to_element(token)
                    atomic_number = p.to_atomic_number(atomic_symbol)
            atomic_numbers.append(atomic_number)

            # Decide how to interpret the second
            # token: constraint flag vs coordinate
            try:
                second_val_float = float(line_elements[1])
                second_val_int = int(second_val_float)
                is_exact_int = second_val_float == second_val_int
                is_constraint_flag = is_exact_int and second_val_int in (-1, 0)
            except (ValueError, IndexError):
                second_val_float = None
                second_val_int = None
                is_constraint_flag = False

            # If the last token is non-numeric
            # (e.g., partition label like H/M/L),
            # we should not attempt to treat the
            # second token as a constraint flag.
            def _is_numeric_token(token):
                try:
                    float(token)
                    return True
                except (ValueError, TypeError):
                    return False

            last_token_numeric = _is_numeric_token(line_elements[-1])
            oniom_freeze_then_xyz = (
                is_constraint_flag
                and len(line_elements) > 5
                and str(line_elements[5]).strip() in ("H", "M", "L")
                and _is_numeric_token(line_elements[2])
                and _is_numeric_token(line_elements[3])
                and _is_numeric_token(line_elements[4])
            )
            oniom_layer_at_xyz = len(line_elements) > 4 and str(
                line_elements[4]
            ).strip() in ("H", "M", "L")

            x_coordinate = 0.0
            y_coordinate = 0.0
            z_coordinate = 0.0
            if len(line_elements) > 4:
                if oniom_freeze_then_xyz or (
                    is_constraint_flag
                    and last_token_numeric
                    and not oniom_layer_at_xyz
                ):
                    # Frozen coordinate line: second
                    # token is an explicit -1/0 flag
                    constraints.append(second_val_int)
                    x_coordinate = float(line_elements[2])
                    y_coordinate = float(line_elements[3])
                    z_coordinate = float(line_elements[4])
                elif (
                    last_token_numeric
                    and second_val_float is not None
                    and np.isclose(atomic_number, second_val_float, atol=1e-6)
                ):
                    # Cube file style where the atomic
                    # number is repeated as float
                    x_coordinate = float(line_elements[2])
                    y_coordinate = float(line_elements[3])
                    z_coordinate = float(line_elements[4])
                else:
                    # Standard coordinate line (including
                    # cases like trailing partition labels)
                    x_coordinate = float(line_elements[1])
                    y_coordinate = float(line_elements[2])
                    z_coordinate = float(line_elements[3])
            else:
                x_coordinate = float(line_elements[1])
                y_coordinate = float(line_elements[2])
                z_coordinate = float(line_elements[3])
            position = [x_coordinate, y_coordinate, z_coordinate]
            positions.append(position)
            if len(constraints) < len(positions):
                # Atoms without an explicit freeze flag are unconstrained.
                constraints.append(0)
        if any(len(i) == 0 for i in [atomic_numbers, positions]):
            raise ValueError(
                f"No atomic numbers or positions found in the coordinate block: {self.coordinate_block}!"
            )
        return atomic_numbers, np.array(positions), constraints

    def _get_atomic_numbers(self):
        """
        Obtain a list of symbols as atomic numbers.
        """
        atomic_numbers, _, _ = (
            self._get_atomic_numbers_positions_and_constraints()
        )
        return atomic_numbers

    def _get_positions(self):
        """
        Obtain the coordinates of the molecule as numpy array.
        """
        _, positions, _ = self._get_atomic_numbers_positions_and_constraints()
        return positions

    def _get_constraints(self):
        _, _, constraints = (
            self._get_atomic_numbers_positions_and_constraints()
        )
        if len(constraints) == 0:
            return None
        if all(constraint == 0 for constraint in constraints):
            return None
        return constraints

    def _get_partitions(self):
        partitions = []
        high_level_atoms = []
        medium_level_atoms = []
        low_level_atoms = []
        i = 1
        for line_elements in self._atom_line_elements():
            if len(line_elements) > 5 and all(
                line_elements[i]
                .strip()
                .replace(".", "", 1)
                .replace("-", "", 1)
                .isdigit()
                for i in range(2, 5)
            ):
                # happens in cube file and frozen atoms case
                if line_elements[5] == "H":
                    high_level_atoms.append(i)
                    partitions.append("H")
                elif line_elements[5] == "M":
                    medium_level_atoms.append(i)
                    partitions.append("M")
                elif line_elements[5] == "L":
                    low_level_atoms.append(i)
                    partitions.append("L")
                i += 1
            elif len(line_elements) > 4 and all(
                line_elements[i]
                .strip()
                .replace(".", "", 1)
                .replace("-", "", 1)
                .isdigit()
                for i in range(1, 4)
            ):
                if line_elements[4].strip() == "H":
                    high_level_atoms.append(i)
                    partitions.append("H")
                elif line_elements[4].strip() == "M":
                    medium_level_atoms.append(i)
                    partitions.append("M")
                elif line_elements[4] == "L":
                    low_level_atoms.append(i)
                    partitions.append("L")
                i += 1
        return (
            partitions,
            high_level_atoms,
            medium_level_atoms,
            low_level_atoms,
        )

    def _get_translation_vectors(self):
        tvs = []
        for line in self.coordinate_block:
            if line.startswith(
                "TV"
            ):  # cases where PBC system occurs in Gaussian
                line_elements = line.split()
                if len(line_elements) == 4:
                    x_coordinate = float(line_elements[1])
                    y_coordinate = float(line_elements[2])
                    z_coordinate = float(line_elements[3])
                else:
                    x_coordinate = float(line_elements[-3])
                    y_coordinate = float(line_elements[-2])
                    z_coordinate = float(line_elements[-1])
                tv = [x_coordinate, y_coordinate, z_coordinate]
                tvs.append(tv)
        if len(tvs) == 0:
            return None
        return tvs

    @property
    def pbc_conditions(self):
        """
        Obtain PBC conditions from given translation vectors.
        """
        if self.translation_vectors is not None:
            if len(self.translation_vectors) == 1:
                return [1, 0, 0]
            elif len(self.translation_vectors) == 2:
                return [1, 1, 0]
            elif len(self.translation_vectors) == 3:
                return [1, 1, 1]
        else:
            return None


class PKaMolecule(Molecule):
    """Molecule subclass for pKa calculations.

    Wraps an existing ``Molecule`` and attaches a resolved
    ``proton_index`` (1-based) that identifies the acidic proton to
    be removed during deprotonation.

    The proton index can be supplied explicitly by the user or
    determined automatically from ChemDraw (CDXML) colour coding.

    Parameters
    ----------
    molecule : Molecule
        The parent molecule whose data is inherited.
    proton_index : int
        1-based index of the acidic proton in *molecule*.

    Examples
    --------
    >>> mol = Molecule(symbols=["O", "H", "H"],
    ...                positions=[[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    >>> pka_mol = PKaMolecule(molecule=mol, proton_index=2)
    >>> pka_mol.proton_index
    2
    >>> pka_mol.chemical_formula
    'H2O'
    """

    def __init__(self, molecule: "Molecule", proton_index: int):
        if molecule is None:
            raise ValueError(
                "A parent Molecule must be provided to PKaMolecule."
            )
        if proton_index is None or proton_index < 1:
            raise ValueError(
                "proton_index must be a positive 1-based integer."
            )
        if proton_index > molecule.num_atoms:
            raise ValueError(
                f"proton_index {proton_index} is out of range for a "
                f"molecule with {molecule.num_atoms} atoms."
            )
        atom_symbol = molecule.symbols[proton_index - 1]
        if atom_symbol != "H":
            raise ValueError(
                f"Atom at index {proton_index} is '{atom_symbol}', not 'H'. "
                "Only hydrogen atoms can be marked as the acidic proton."
            )

        # Collect valid Molecule.__init__ params from source instance state.
        sig = inspect.signature(Molecule.__init__)
        valid_params = set(sig.parameters.keys()) - {"self"}
        alias_keys = {"positions": "_positions", "energy": "_energy"}

        init_params = {}
        mol_state = molecule.__dict__
        for key in valid_params:
            if key in mol_state:
                init_params[key] = copy.copy(mol_state[key])
            else:
                alias = alias_keys.get(key)
                if alias is not None and alias in mol_state:
                    init_params[key] = copy.copy(mol_state[alias])

        super().__init__(**init_params)

        # Preserve any additional source attributes not part of __init__.
        for key, value in mol_state.items():
            if (
                key not in {"_positions", "_energy"}
                and key not in valid_params
            ):
                self.__dict__[key] = copy.copy(value)

        self.proton_index = proton_index

    @classmethod
    def from_molecule_and_proton_index(
        cls, molecule: "Molecule", proton_index: int
    ):
        """Create a ``PKaMolecule`` from an existing ``Molecule``.

        Parameters
        ----------
        molecule : Molecule
            Source molecule.
        proton_index : int
            1-based index of the acidic proton.
        """
        return cls(molecule=molecule, proton_index=proton_index)


class QMMMMolecule(Molecule):
    """
    Standardise QMMM-related objects subclass normal
    objects (settings, jobrunner, molecule, etc),
    without affecting the normal molecules.
    """

    def __init__(
        self,
        molecule: Molecule = None,
        high_level_atoms=None,
        medium_level_atoms=None,
        low_level_atoms=None,
        real_charge=None,
        real_multiplicity=None,
        bonded_atoms=None,
        scale_factors=None,
        mm_atom_info=None,
        mm_parameters=None,
        **kwargs,
    ):
        # store reference to the original molecule early to avoid
        # __getattr__ recursion when attribute access falls back to it.
        self.molecule = molecule

        if molecule is not None:
            # inherit all parameters from the
            # molecule object including class methods
            sig = inspect.signature(Molecule.__init__)
            valid_params = set(sig.parameters.keys()) - {"self"}

            # Keep only attributes of molecule that are valid init
            # params and override with any explicit kwargs if given
            init_params = {
                k: getattr(molecule, k)
                for k in valid_params
                if hasattr(molecule, k)
            }
            init_params.update(kwargs)

            self.__dict__.update(molecule.__dict__)
        else:
            # Otherwise, let QMMM behave like a Molecule itself
            super().__init__(**kwargs)

        self.high_level_atoms = high_level_atoms
        self.medium_level_atoms = medium_level_atoms
        self.low_level_atoms = low_level_atoms
        self.bonded_atoms = bonded_atoms
        self.scale_factors = scale_factors
        self.mm_atom_info = mm_atom_info
        self.mm_parameters = mm_parameters
        self.real_charge = real_charge
        self.real_multiplicity = real_multiplicity
        if self.real_charge is not None and self.real_multiplicity is not None:
            # the charge and multiplicity of the real system equal to
            # that of the low_level_charge and low_level_multiplicity
            self.charge = self.real_charge
            self.multiplicity = self.real_multiplicity

    @staticmethod
    def parse_element_type_charge(atom_label):
        """Parse ``Element-Type-Charge``; return ``(type, charge)`` or ``None``."""
        atom_label = str(atom_label).strip()
        neg = re.match(gaussian_mm_element_type_charge_neg_pattern, atom_label)
        if neg:
            return neg.group(2), -float(neg.group(3))
        pos = re.match(gaussian_mm_element_type_charge_pos_pattern, atom_label)
        if pos:
            return pos.group(2), float(pos.group(3))
        return None

    @staticmethod
    def _is_charge_multiplicity_line(line_elements):
        """Return True for a Gaussian ONIOM charge/multiplicity line."""
        if len(line_elements) < 2:
            return False
        return all(
            element.replace("-", "").isdigit()
            and element.replace("-", "") != ""
            for element in line_elements
        )

    @classmethod
    def mm_atom_info_from_coordinate_lines(cls, coordinate_lines):
        """Parse MM ``(type, charge, link_type, link_charge)`` from ONIOM coords.

        Returns ``None`` if no ``Element-Type-Charge`` labels are present.
        """
        records = []
        typed = False
        for line in coordinate_lines:
            if line.startswith("TV"):
                continue
            line_elements = line.strip().split()
            if len(line_elements) < 4 or cls._is_charge_multiplicity_line(
                line_elements
            ):
                continue

            parsed = cls.parse_element_type_charge(line_elements[0])
            link_type = None
            link_charge = None
            # Layer column index matches CoordinateBlock._get_partitions.
            layer_idx = None
            if len(line_elements) > 5 and all(
                line_elements[j]
                .strip()
                .replace(".", "", 1)
                .replace("-", "", 1)
                .isdigit()
                for j in range(2, 5)
            ):
                layer_idx = 5
            elif len(line_elements) > 4 and all(
                line_elements[j]
                .strip()
                .replace(".", "", 1)
                .replace("-", "", 1)
                .isdigit()
                for j in range(1, 4)
            ):
                layer_idx = 4
            if layer_idx is not None and len(line_elements) > layer_idx + 1:
                link_parsed = cls.parse_element_type_charge(
                    line_elements[layer_idx + 1]
                )
                if link_parsed is not None:
                    link_type, link_charge = link_parsed

            if parsed is None:
                records.append(None)
            else:
                typed = True
                atom_type, charge = parsed
                records.append((atom_type, charge, link_type, link_charge))

        if not typed:
            return None
        return records

    def __getattr__(self, name):
        # Forward any missing attribute to the underlying Molecule.
        # Use object.__getattribute__ to avoid re-entering this __getattr__
        # when accessing self.molecule (which would cause recursion).
        try:
            mol = object.__getattribute__(self, "molecule")
        except AttributeError:
            raise AttributeError(f"'QMMM' object has no attribute '{name}'")

        if mol is not None and hasattr(mol, name):
            return getattr(mol, name)
        raise AttributeError(f"'QMMM' object has no attribute '{name}'")

    @property
    def partition_level_strings(self):
        """Obtain the list of partition levels for the atoms in the system."""
        return self._get_partition_level_strings()

    def _get_partition_levels(self):
        """Obtain the list of partition levels for the atoms in the system.
        Returns:
            list: List of partition levels as strings
            (H, M, L) for the atoms in the system.
        """
        # convert atom indices to lists if they are not already so
        # for example high_level_atoms=[[18-28],
        # [29-39], [40-50], [51-61], [62-72]],
        # then we want high_level_atoms=[18,
        # 19, 20, ..., 28, 29, 30, ..., 39, ...]
        from chemsmart.utils.utils import get_list_from_string_range

        # Normalize inputs into lists of integer indices
        if self.high_level_atoms is None:
            raise ValueError("High level atoms should not be None!")

        high_level_atoms = (
            self.high_level_atoms
            if isinstance(self.high_level_atoms, list)
            else get_list_from_string_range(self.high_level_atoms)
        )

        medium_level_atoms = (
            self.medium_level_atoms
            if isinstance(self.medium_level_atoms, list)
            else (
                get_list_from_string_range(self.medium_level_atoms)
                if self.medium_level_atoms
                else []
            )
        )

        # If low level atoms are not provided and high level atoms exist,
        # assign the remainder of the atoms to low level. Otherwise normalize.
        if self.low_level_atoms is None:
            if len(high_level_atoms) != 0:
                default_layer = list(range(1, int(self.num_atoms) + 1))
                low_level_atoms = list(
                    set(default_layer)
                    - set(medium_level_atoms)
                    - set(high_level_atoms)
                )
                low_level_atoms.sort()
            else:
                low_level_atoms = []
        else:
            low_level_atoms = (
                self.low_level_atoms
                if isinstance(self.low_level_atoms, list)
                else get_list_from_string_range(self.low_level_atoms)
            )

        # Validation: indices must be within 1..num_atoms
        def _validate_indices(name, indices):
            if indices is None:
                return
            for idx in indices:
                try:
                    i = int(idx)
                except Exception:
                    raise ValueError(
                        f"Invalid atom index '{idx}' in {name}; must be integer."
                    )
                if i < 1 or i > int(self.num_atoms):
                    raise ValueError(
                        f"Atom index {i} in {name} out of range: must be between 1 and {int(self.num_atoms)}"
                    )

        _validate_indices("high_level_atoms", high_level_atoms)
        _validate_indices("medium_level_atoms", medium_level_atoms)
        _validate_indices("low_level_atoms", low_level_atoms)

        # Validation: ensure partitions do not overlap
        set_h = set(high_level_atoms)
        set_m = set(medium_level_atoms)
        set_l = set(low_level_atoms)

        overlaps = []
        if set_h & set_m:
            overlaps.append(("high", "medium", sorted(list(set_h & set_m))))
        if set_h & set_l:
            overlaps.append(("high", "low", sorted(list(set_h & set_l))))
        if set_m & set_l:
            overlaps.append(("medium", "low", sorted(list(set_m & set_l))))

        if overlaps:
            msgs = [
                f"Overlap between {a} and {b}: atoms {c}"
                for a, b, c in overlaps
            ]
            raise ValueError("; ".join(msgs))

        # If all three layers are provided, ensure they sum to the total atoms
        if (len(set_h) + len(set_m) + len(set_l)) != int(
            self.num_atoms
        ) and len(set_h) + len(set_m) + len(set_l) != 0:
            # allow the case where user only supplied
            # some layers and intended others empty
            # but raise if they provided explicit
            # low/medium/high that don't cover all atoms
            if self.low_level_atoms is not None:
                raise ValueError(
                    "The number of low + medium + high level atoms must equal the number of atoms in the molecule when low_level_atoms is explicitly provided."
                )

        return high_level_atoms, medium_level_atoms, low_level_atoms

    def _get_partition_level_strings(self):
        """Obtain the list of partition levels for the atoms in the system.
        H = high, M = medium, L = low."""
        high_level_atoms, medium_level_atoms, low_level_atoms = (
            self._get_partition_levels()
        )
        partition_level_strings = []
        for i in range(1, self.num_atoms + 1):
            if i in high_level_atoms:
                partition_level_strings.append("H")
            elif i in medium_level_atoms:
                partition_level_strings.append("M")
            elif i in low_level_atoms:
                partition_level_strings.append("L")
        if len(partition_level_strings) == 0:
            return None
        return partition_level_strings

    def _write_gaussian_coordinates(self, f, fragment_ids=None):
        if fragment_ids is not None:
            raise ValueError("Fragment labels are not supported for ONIOM.")
        assert self.symbols is not None, "Symbols to write should not be None!"
        assert (
            self.positions is not None
        ), "Positions to write should not be None!"
        from chemsmart.jobs.gaussian.settings import GaussianQMMMJobSettings

        if self.bonded_atoms is None:
            self.bonded_atoms = self._detect_cut_bonds()
        elif not isinstance(self.bonded_atoms, list):
            self.bonded_atoms = ast.literal_eval(self.bonded_atoms)

        for i, (s, (x, y, z)) in enumerate(
            zip(self.chemical_symbols, self.positions)
        ):
            mm_info = None
            if self.mm_atom_info is not None:
                mm_info = self.mm_atom_info[i]
            atom_label = GaussianQMMMJobSettings.format_mm_atom_label(
                s, mm_info
            )
            if mm_info is None:
                line = f"{s:5} {x:15.10f} {y:15.10f} {z:15.10f}"
                if self.frozen_atoms is not None:
                    line = (
                        f"{s:6} {self.frozen_atoms[i]:5} "
                        f"{x:15.10f} {y:15.10f} {z:15.10f}"
                    )
            else:
                line = f"{atom_label:16} {x:15.10f} {y:15.10f} {z:15.10f}"
                if self.frozen_atoms is not None:
                    line = (
                        f"{atom_label:16} {self.frozen_atoms[i]:5} "
                        f"{x:15.10f} {y:15.10f} {z:15.10f}"
                    )
            if self.partition_level_strings is not None:
                line += f" {self.partition_level_strings[i]}"

            if self.bonded_atoms:
                # Handle QM link atoms and bonded-to atoms
                link_atom_bonded_to = None
                for atom1, atom2 in self.bonded_atoms:
                    atom1_level = self._determine_level_from_atom_index(atom1)
                    atom2_level = self._determine_level_from_atom_index(atom2)
                    if (
                        (atom1_level == atom2_level == "H")
                        or (atom1_level == atom2_level == "M")
                        or (atom1_level == atom2_level == "L")
                    ):
                        raise ValueError(
                            f"Both atoms in a bond: ({atom1},{atom2}) cannot be at the same level!"
                        )
                    higher, lower = self._gaussian_link_atom_pair(
                        atom1, atom2, atom1_level, atom2_level
                    )
                    if lower is None or (i + 1) != lower:
                        continue
                    if link_atom_bonded_to is not None:
                        raise ValueError(
                            "Gaussian permits only one link-atom "
                            "specification per atom; "
                            f"atom {i + 1} is already linked to atom "
                            f"{link_atom_bonded_to} and cannot also be "
                            f"linked to atom {higher}."
                        )
                    line += " " + GaussianQMMMJobSettings.format_mm_link_atom(
                        higher, mm_info
                    )
                    link_atom_bonded_to = higher

            if self.scale_factors is not None:
                logger.warning(
                    "WARNING: Please be advised that you know what you are doing,"
                    " as you are overriding Gaussian defaults for determining"
                    "scale factors.\n Please specify scale factors for each required"
                    "bonded atoms."
                )
                if isinstance(self.scale_factors, str):
                    from chemsmart.utils.utils import parse_qmmm_scale_factors

                    self.scale_factors = parse_qmmm_scale_factors(
                        self.scale_factors
                    )
                for (
                    atom1,
                    atom2,
                ), scale_factors in self.scale_factors.items():
                    atom1_level = self._determine_level_from_atom_index(atom1)
                    atom2_level = self._determine_level_from_atom_index(atom2)
                    if not isinstance(scale_factors, list):
                        raise ValueError(
                            "Scale factors should be a list for each atom pair!"
                        )
                    if (
                        atom1_level == atom2_level == "H"
                        or atom1_level == atom2_level == "M"
                        or atom1_level == atom2_level == "L"
                    ):
                        raise ValueError(
                            f"Both atoms in a bond: ({atom1},{atom2}) cannot be at the same level!"
                        )
                    elif atom1_level == "H" and (
                        atom2_level == "M" or atom2_level == "L"
                    ):
                        if (i + 1) == atom2:
                            for scale_factor in scale_factors:
                                line += f" {float(scale_factor)}"
                    elif atom1_level == "M" and atom2_level == "L":
                        if (i + 1) == atom2:
                            for scale_factor in scale_factors:
                                line += f" {float(scale_factor)}"
                    elif (
                        atom1_level == "M" or atom1_level == "L"
                    ) and atom2_level == "H":
                        if (i + 1) == atom1:
                            for scale_factor in scale_factors:
                                line += f" {float(scale_factor)}"
                    elif atom1_level == "L" and atom2_level == "M":
                        if (i + 1) == atom1:
                            for scale_factor in scale_factors:
                                line += f" {float(scale_factor)}"
            f.write(line + "\n")
        return f

    def write_gaussian_connectivity(self, f):
        """Write a Gaussian Geom=Connectivity section from the bond graph."""
        graph = self.to_graph()
        for i in range(self.num_atoms):
            parts = [str(i + 1)]
            for j in sorted(graph.neighbors(i)):
                if j <= i:
                    continue
                bond_order = graph.edges[i, j].get("bond_order", 1.0)
                parts.append(str(j + 1))
                parts.append(f"{float(bond_order):.1f}")
            f.write(" ".join(parts) + "\n")
        f.write("\n")

    def _normalize_atom_indices(self, atoms):
        """Normalize layer atom specs to a 1-based integer list."""
        if atoms is None:
            return None
        if isinstance(atoms, list):
            return atoms
        from chemsmart.utils.utils import get_list_from_string_range

        return get_list_from_string_range(atoms)

    def _detect_cut_bonds(self):
        """Return 1-based pairs for covalent bonds that cross layer boundaries."""
        cut_bonds = []
        for i, j in sorted(self.to_graph().edges()):
            atom1 = i + 1
            atom2 = j + 1
            level1 = self._determine_level_from_atom_index(atom1)
            level2 = self._determine_level_from_atom_index(atom2)
            if level1 is None or level2 is None:
                continue
            if level1 != level2:
                cut_bonds.append((atom1, atom2))
        if cut_bonds:
            logger.debug(
                "Auto-assigned ONIOM link-atom boundary bonds from cut "
                f"covalent bonds: {cut_bonds}"
            )
        return cut_bonds

    @staticmethod
    def _gaussian_link_atom_pair(atom1, atom2, atom1_level, atom2_level):
        """Return (higher-layer atom, lower-layer host) for a boundary bond."""
        rank = {"H": 2, "M": 1, "L": 0}
        r1 = rank.get(atom1_level)
        r2 = rank.get(atom2_level)
        if r1 is None or r2 is None:
            return None, None
        if r1 > r2:
            return atom1, atom2
        return atom2, atom1

    def _determine_level_from_atom_index(self, atom_index):
        """Determine the partition level of
        an atom based on its integer index."""
        if isinstance(self.high_level_atoms, str):
            self.high_level_atoms = self._normalize_atom_indices(
                self.high_level_atoms
            )
        high_level_atoms = self.high_level_atoms
        if high_level_atoms is None:
            return None
        if atom_index in high_level_atoms:
            return "H"

        if isinstance(self.medium_level_atoms, str):
            self.medium_level_atoms = self._normalize_atom_indices(
                self.medium_level_atoms
            )
        medium_level_atoms = self.medium_level_atoms or []
        if atom_index in medium_level_atoms:
            return "M"
        return "L"
