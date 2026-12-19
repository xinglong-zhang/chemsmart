import logging
import re
import shlex
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np

from chemsmart.io.molecules.structure import Molecule
from chemsmart.utils.io import (
    _reposition_rings_and_metal,
    attach_eta_bonds_for_arene_rings,
    attach_eta_bonds_for_cp_rings,
)
from chemsmart.utils.mixins import FileMixin
from chemsmart.utils.utils import string2index_1based

logger = logging.getLogger(__name__)


def _find_element_parent(root, target):
    """Return the parent element of *target* inside *root*, or None."""
    for parent in root.iter():
        for child in parent:
            if child is target:
                return parent
    return None


class SDFFile(FileMixin):
    """
    SDF file object.
    """

    def __init__(self, filename):
        self.filename = filename

    @property
    def molecule(self):
        return self.get_molecule()

    def get_molecule(self):
        list_of_symbols = []
        cart_coords = []
        # sdf line pattern containing coordinates and element type
        from chemsmart.utils.repattern import sdf_pattern

        for line in self.contents:
            match = re.match(sdf_pattern, line)
            if match:
                x = float(match.group(1))
                y = float(match.group(2))
                z = float(match.group(3))
                atom_type = str(match.group(4))
                list_of_symbols.append(atom_type)
                cart_coords.append((x, y, z))

        cart_coords = np.array(cart_coords)

        if len(list_of_symbols) == 0 or len(cart_coords) == 0:
            raise ValueError("No coordinates found in the SDF file!")

        return Molecule.from_symbols_and_positions_and_pbc_conditions(
            list_of_symbols=list_of_symbols, positions=cart_coords
        )


class CIFFile(FileMixin):
    """
    CIF (Crystallographic Information File) object.

    Parses elements and atomic coordinates directly from the file,
    without relying on ASE and without symmetry expansion: the returned
    structure is the *asymmetric unit* of each data block. Note that for
    structures where the molecule sits on a symmetry element (e.g., an
    inversion centre), the asymmetric unit may contain only part of the
    molecule; full discrete-molecule reconstruction requires the licensed
    CSD Python API (see ``chemsmart.io.molecules.ccdc``).

    Args:
        filename (str or pathlib.Path): Path to the CIF file.
    """

    # reserved CIF keywords that terminate a data row stream
    _CIF_RESERVED = {"loop_", "data_", "save_", "stop_", "global_"}

    def __init__(self, filename):
        self.filename = (
            str(filename) if isinstance(filename, Path) else filename
        )

    @property
    def molecule(self):
        """Molecule from the last data block of the CIF file."""
        return self.get_molecule()

    def get_molecule(self):
        return self.get_molecules(index="-1", return_list=False)

    def get_molecules(self, index="-1", return_list=False):
        """
        Get molecules from the CIF file, one per data block.

        Args:
            index (str or int): "-1" for the last data block (default),
                ":" for all data blocks, or a 1-based integer.
            return_list (bool): If True, always return a list.

        Returns:
            Molecule or list[Molecule]: molecule(s) built from the
                asymmetric unit of the selected data block(s).
        """
        blocks = self._parse_data_blocks()
        if len(blocks) == 0:
            raise ValueError(
                f"No data block with atomic coordinates found in "
                f"CIF file {self.filename}!"
            )

        if index == ":":
            molecules = [self._molecule_from_block(b) for b in blocks]
            return molecules if return_list else molecules[0]

        # supplied index is 1-indexed; "-1" selects the last block
        index = string2index_1based(str(index))
        molecule = self._molecule_from_block(blocks[index])
        return [molecule] if return_list else molecule

    def _parse_data_blocks(self):
        """
        Split the file contents into data blocks, keeping only blocks
        that contain an ``_atom_site`` coordinate loop.

        Returns:
            list[list[str]]: list of line lists, one per usable block.
        """
        blocks = []
        current = []
        for line in self.contents:
            if line.strip().lower().startswith("data_"):
                if self._block_has_atom_sites(current):
                    blocks.append(current)
                current = []
            current.append(line)
        if self._block_has_atom_sites(current):
            blocks.append(current)
        return blocks

    @staticmethod
    def _block_has_atom_sites(lines):
        return any(
            line.strip().lower().startswith("_atom_site_") for line in lines
        )

    def _molecule_from_block(self, lines):
        """
        Build a Molecule from the asymmetric unit of one data block.

        Args:
            lines (list[str]): lines of a single CIF data block.

        Returns:
            Molecule: molecule with symbols and Cartesian positions.

        Raises:
            ValueError: If no coordinates are found, or fractional
                coordinates are given without cell parameters.
        """
        cell = self._parse_cell_parameters(lines)
        rows = self._parse_atom_site_loop(lines)

        symbols = []
        positions = []
        for row in rows:
            symbol = row.get("type_symbol") or row.get("label")
            symbol = self._clean_element_symbol(symbol)
            if symbol is None:
                continue

            if all(k in row for k in ("cartn_x", "cartn_y", "cartn_z")):
                positions.append(
                    (row["cartn_x"], row["cartn_y"], row["cartn_z"])
                )
            elif all(k in row for k in ("fract_x", "fract_y", "fract_z")):
                if cell is None:
                    raise ValueError(
                        f"CIF file {self.filename} gives fractional "
                        "coordinates but no unit cell parameters; "
                        "cannot convert to Cartesian coordinates."
                    )
                fract = np.array(
                    [row["fract_x"], row["fract_y"], row["fract_z"]]
                )
                positions.append(tuple(self._cell_matrix(cell) @ fract))
            else:
                continue
            symbols.append(symbol)

        if len(symbols) == 0:
            raise ValueError(
                f"No atomic coordinates found in CIF file {self.filename}!"
            )

        return Molecule.from_symbols_and_positions_and_pbc_conditions(
            list_of_symbols=symbols, positions=np.array(positions)
        )

    @classmethod
    def _parse_atom_site_loop(cls, lines):
        """
        Parse the ``_atom_site_*`` loop of a data block into rows of
        column-name → value mappings. Coordinate columns are converted
        to floats (ESD parentheses stripped).
        """
        i = 0
        n = len(lines)
        while i < n:
            if lines[i].strip().lower() != "loop_":
                i += 1
                continue
            # collect loop column headers
            headers = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_"):
                headers.append(lines[j].strip())
                j += 1
            if not any(h.lower().startswith("_atom_site_") for h in headers):
                i = j
                continue

            # read data tokens row by row
            rows = []
            tokens = []
            while j < n:
                stripped = lines[j].strip()
                if not stripped or stripped.startswith("#"):
                    j += 1
                    continue
                first = stripped.split()[0] if stripped else ""
                if (
                    first.startswith("_")
                    or first.lower() in cls._CIF_RESERVED
                    or first.lower().startswith(("data_", "save_"))
                ):
                    break
                tokens.extend(shlex.split(stripped, posix=True))
                j += 1
            for k in range(0, len(tokens) - len(headers) + 1, len(headers)):
                values = tokens[k : k + len(headers)]
                rows.append(cls._row_to_dict(headers, values))
            return rows
        return []

    @staticmethod
    def _row_to_dict(headers, values):
        """Map loop headers to values, converting coordinates to float."""
        row = {}
        for header, value in zip(headers, values):
            key = header.lower().removeprefix("_atom_site_")
            if key.startswith(("fract_", "cartn_")):
                row[key] = CIFFile._to_float(value)
            else:
                row[key] = value.strip("'\"")
        return row

    @staticmethod
    def _to_float(token):
        """Convert a CIF numeric token to float, stripping ESDs."""
        match = re.match(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", token)
        if match is None:
            raise ValueError(f"Invalid numeric value in CIF file: {token}")
        return float(match.group())

    @staticmethod
    def _clean_element_symbol(raw):
        """
        Extract the element symbol from a CIF ``_atom_site_type_symbol``
        or ``_atom_site_label`` value (e.g., "C12" → "C", "Fe3+" → "Fe").
        """
        if raw is None:
            return None
        match = re.match(r"^'?\"?([A-Za-z]{1,3})", str(raw))
        if match is None:
            return None
        symbol = match.group(1)
        # keep at most two-letter symbols, second letter lowercase
        if len(symbol) > 1 and symbol[1].islower():
            return symbol[:2]
        return symbol[0]

    @classmethod
    def _parse_cell_parameters(cls, lines):
        """
        Parse unit cell lengths and angles from a data block.

        Returns:
            tuple or None: (a, b, c, alpha, beta, gamma) in Å and
                degrees, or None if any parameter is missing.
        """
        params = {}
        for line in lines:
            stripped = line.strip().lower()
            for key in (
                "_cell_length_a",
                "_cell_length_b",
                "_cell_length_c",
                "_cell_angle_alpha",
                "_cell_angle_beta",
                "_cell_angle_gamma",
            ):
                if stripped.startswith(key):
                    value = stripped[len(key) :].strip()
                    try:
                        params[key] = cls._to_float(value)
                    except ValueError:
                        return None
        if len(params) < 6:
            return None
        return tuple(
            params[k]
            for k in (
                "_cell_length_a",
                "_cell_length_b",
                "_cell_length_c",
                "_cell_angle_alpha",
                "_cell_angle_beta",
                "_cell_angle_gamma",
            )
        )

    @staticmethod
    def _cell_matrix(cell):
        """
        Convert cell parameters to the fractional→Cartesian matrix.

        Args:
            cell (tuple): (a, b, c, alpha, beta, gamma) in Å and degrees.

        Returns:
            numpy.ndarray: 3x3 matrix M such that cart = M @ fract.
        """
        a, b, c, alpha, beta, gamma = cell
        alpha, beta, gamma = np.radians([alpha, beta, gamma])
        cos_a, cos_b, cos_g = np.cos(alpha), np.cos(beta), np.cos(gamma)
        sin_g = np.sin(gamma)
        bx, by = b * cos_g, b * sin_g
        cx = c * cos_b
        cy = c * (cos_a - cos_b * cos_g) / sin_g
        cz = np.sqrt(max(c**2 - cx**2 - cy**2, 0.0))
        return np.array([[a, bx, cx], [0.0, by, cy], [0.0, 0.0, cz]])


class CDXFile(FileMixin):
    """
    ChemDraw file object for reading .cdx and .cdxml files.

    Supports both binary (.cdx) and XML-based (.cdxml) ChemDraw formats.
    Uses RDKit for parsing and generates 3D coordinates using EmbedMolecule.

    Args:
        filename (str or pathlib.Path): Path to the ChemDraw file.
    """

    def __init__(self, filename):

        # Accept both str and pathlib.Path
        self.filename = (
            str(filename) if isinstance(filename, Path) else filename
        )

    @property
    def molecules(self):
        """
        Return all molecules from the ChemDraw file.
        """
        return self._parse_chemdraw_file()

    def get_molecules(self, index="-1", return_list=False):
        """Return molecule(s) for the requested 1-based ChemDraw index."""
        molecules = self.molecules

        if index == ":":
            selection = molecules
        else:
            parsed_index = (
                index
                if isinstance(index, slice)
                else string2index_1based(str(index))
            )
            if isinstance(parsed_index, slice):
                selection = molecules[parsed_index]
            else:
                selection = molecules[parsed_index]

        if return_list:
            return selection if isinstance(selection, list) else [selection]
        return selection

    def _parse_chemdraw_file(self):
        """
        Parse the ChemDraw file and return a list of Molecule objects.

        Uses RDKit to parse the file and generate 3D coordinates.
        Falls back to Open Babel (via obtain_mols_from_cdx_via_obabel) for .cdx
        if RDKit cannot read it.

        Returns:
            list[Molecule]: List of Molecule objects with 3D coordinates.

        Raises:
            ValueError: If no molecules can be read or no valid 3D structures
            can be generated from the ChemDraw file.
        """

        from rdkit import Chem

        suffix = Path(self.filename).suffix.lower()

        rdkit_mols = []
        try:
            # NOTE: RDKit's MolsFromCDXMLFile always supports CDXML.
            # CDX files are only supported if RDKit was built with ChemDraw CDX support.
            # Use sanitize=False to avoid kekulization errors during parsing
            # of organometallic complexes. We'll handle sanitization later.
            logger.debug(
                f"Generating rdkit mols from {self.filename} using RDKit"
            )
            if suffix == ".cdxml":
                # Preprocess CDXML to remove MultiAttachment phantom atoms
                # BEFORE RDKit reads the file.  ChemDraw represents η5/η6
                # hapticity with NodeType="MultiAttachment" nodes connected to
                # the metal via Display="Dash" bonds.  RDKit turns each such
                # node into a regular carbon atom, producing spurious CH₃
                # groups and masking real substituents (e.g. Ti–Me groups).
                # Removing them at the XML level keeps genuine ligands intact.
                logger.debug(
                    f"Preprocessing CDXML to remove MultiAttachment nodes: {self.filename}"
                )
                cleaned_cdxml = (
                    CDXFile._preprocess_cdxml_remove_multi_attachments(
                        self.filename
                    )
                )
                rdkit_mols = list(
                    Chem.MolsFromCDXML(
                        cleaned_cdxml, sanitize=False, removeHs=False
                    )
                )
            else:
                rdkit_mols = list(
                    Chem.MolsFromCDXMLFile(
                        self.filename, sanitize=False, removeHs=False
                    )
                )
        except Exception as e:
            logger.debug(
                f"RDKit MolsFromCDXMLFile failed for {self.filename}: {e}"
            )

        # Fallback for .cdx: use Open Babel helper if RDKit gave nothing.
        fallback_error = None
        if not rdkit_mols and suffix == ".cdx":
            logger.debug(
                f"RDKit did not return any molecules for {self.filename}; "
                "falling back to Open Babel CDX reader."
            )
            try:
                from chemsmart.utils.io import obtain_mols_from_cdx_via_obabel

                logger.debug(
                    f"Generating rdkit mols from {self.filename} using obabel"
                )
                rdkit_mols = obtain_mols_from_cdx_via_obabel(self.filename)
            except Exception as e:
                fallback_error = e
                logger.debug(
                    f"Open Babel CDX fallback failed for {self.filename}: {e}"
                )

        if not rdkit_mols:
            reason = f" {fallback_error}" if fallback_error else ""
            raise ValueError(
                f"No molecules could be read from ChemDraw file: "
                f"{self.filename}.{reason}"
            )

        # Update property cache for all molecules read from CDXML
        # This is necessary to avoid "Pre-condition Violation" errors
        # when checking atom properties like GetTotalNumHs()
        for mol in rdkit_mols:
            if mol is not None:
                mol.UpdatePropertyCache(strict=False)

        # Combine metal fragments with their aromatic ligands
        # ChemDraw sometimes draws metal complexes as separate fragments
        logger.debug("Combining metal fragments with ligands")
        rdkit_mols = self._combine_metal_and_ligand_fragments(rdkit_mols)

        molecules = []
        for rdkit_mol in rdkit_mols:
            if rdkit_mol is None:
                continue

            # Process molecule (handle organometallic complexes, add H, generate 3D coords)
            try:
                logger.debug(f"Processing rdkit mol: {rdkit_mol}")
                rdkit_mol = self._process_cdx_molecule(rdkit_mol)
            except Exception as e:
                logger.warning(
                    f"Error processing molecule in {self.filename}: {e}. "
                    f"Skipping this molecule."
                )
                continue

            # Convert RDKit Mol to Molecule
            mol = Molecule.from_rdkit_mol(rdkit_mol)
            molecules.append(mol)

        if not molecules:
            raise ValueError(
                "No valid molecules with 3D coordinates could be generated "
                f"from ChemDraw file: {self.filename}"
            )

        return molecules

    def _process_cdx_molecule(self, rdkit_mol):
        """
        Process a molecule from ChemDraw file, handling organometallic complexes.

        This method normalizes metal bonds and sanitizes the molecule appropriately
        for both organic and organometallic structures. It then adds hydrogens and
        generates 3D coordinates.

        Args:
            rdkit_mol (rdkit.Chem.Mol): RDKit molecule to process.

        Returns:
            rdkit.Chem.Mol: Processed molecule with hydrogens and 3D coordinates.

        Raises:
            Exception: If molecule processing fails.
        """
        from rdkit import Chem
        from rdkit.Chem import AllChem

        from chemsmart.utils.io import normalize_metal_bonds, safe_sanitize
        from chemsmart.utils.periodictable import NON_METALS_AND_METALLOIDS

        # Check if molecule contains metals
        has_metals = any(
            atom.GetAtomicNum() not in NON_METALS_AND_METALLOIDS
            for atom in rdkit_mol.GetAtoms()
        )
        logger.debug(
            f"The molecule: {rdkit_mol} has {has_metals} metal atoms."
        )

        logger.debug(f"Building metal indices for {rdkit_mol}.")
        metal_idxs = {
            a.GetIdx()
            for a in rdkit_mol.GetAtoms()
            if a.GetAtomicNum() not in NON_METALS_AND_METALLOIDS
        }

        # Normalize metal bonds first (removes aromatic flags from metal bonds)
        logger.debug(f"Normalize metal bonds in {rdkit_mol}.")
        rdkit_mol = normalize_metal_bonds(rdkit_mol)

        if has_metals:
            # Add ONE bond from the metal to each isolated 5-membered Cp ring
            # and each isolated 6-membered arene ring.  This also dearomatizes
            # the Cp ring with alternating single/double bonds so every ring
            # carbon is sp2 with exactly one implicit H.  One bond per ring is
            # enough for ETKDG to embed the molecule; the metal is repositioned
            # after embedding.
            logger.debug(f"Attach η5 bonds for Cp rings in {rdkit_mol}.")
            rdkit_mol = attach_eta_bonds_for_cp_rings(rdkit_mol, metal_idxs)
            logger.debug(f"Attach η6 bonds for arene rings in {rdkit_mol}.")
            rdkit_mol = attach_eta_bonds_for_arene_rings(rdkit_mol, metal_idxs)

        # Sanitize with or without kekulization based on metal presence
        logger.debug(f"Sanitize metal bonds in {rdkit_mol}.")
        rdkit_mol = safe_sanitize(rdkit_mol, skip_kekulize=has_metals)

        # Add explicit hydrogens for proper structure
        logger.debug(f"Adding explicit hydrogens in {rdkit_mol}.")
        rdkit_mol = Chem.AddHs(rdkit_mol)

        # Generate 3D coordinates
        # Try to embed the molecule to get 3D coordinates
        logger.debug(f"Embed molecule in {rdkit_mol}.")
        result = AllChem.EmbedMolecule(rdkit_mol, randomSeed=42)
        if result == -1:
            # Embedding failed, try with random coordinates
            logger.debug(f"Failed to embed molecule in {rdkit_mol}.")
            result = AllChem.EmbedMolecule(
                rdkit_mol,
                useRandomCoords=True,
                randomSeed=42,
            )
            if result == -1:
                raise ValueError(
                    "Could not generate 3D coordinates for molecule"
                )

        # For organometallic complexes, ETKDG places the metal and all ring
        # atoms in the same plane (coplanar with the single anchor bond).
        # Reposition ring atoms as rigid bodies and then move the metal to
        # achieve proper η5/η6 sandwich/half-sandwich coordination geometry.
        if has_metals:
            logger.debug(f"Reposition rings and metal in {rdkit_mol}.")
            rdkit_mol = _reposition_rings_and_metal(rdkit_mol, metal_idxs)

        # Optimize the geometry (may fail for exotic atom types)
        try:
            logger.debug(f"Optimize molecule {rdkit_mol} using MMFF.")
            AllChem.MMFFOptimizeMolecule(rdkit_mol)
        except Exception as e:
            logger.debug(
                f"MMFF optimization failed for a molecule in {self.filename}: {e}"
            )

        return rdkit_mol

    def _combine_metal_and_ligand_fragments(self, rdkit_mols):
        """
        Combine metal fragments with their aromatic ligand fragments.

        ChemDraw sometimes draws organometallic complexes as separate fragments
        (e.g., a metal center with coordinated aromatic rings as separate fragments).
        This method detects such cases and combines them into single molecules.

        The heuristic used:
        - A small metal-containing fragment (< 10 atoms) followed by aromatic ring
          fragments (6-atom benzene rings) are combined.

        Args:
            rdkit_mols (list[rdkit.Chem.Mol]): List of RDKit molecules (fragments).

        Returns:
            list[rdkit.Chem.Mol]: List of combined molecules.
        """
        from rdkit import Chem

        from chemsmart.utils.periodictable import NON_METALS_AND_METALLOIDS

        def has_metal(mol):
            """Check if molecule contains metal atoms."""
            if mol is None:
                return False
            return any(
                atom.GetAtomicNum() not in NON_METALS_AND_METALLOIDS
                for atom in mol.GetAtoms()
            )

        def is_small_ligand_ring(mol):
            """Check if molecule is a small aromatic ring (e.g., benzene, Cp)."""
            if mol is None:
                return False
            # Check for aromatic 5-member carbon ring (Cp) or 6-member carbon ring (benzene)
            ri = mol.GetRingInfo()
            if ri.NumRings() != 1:
                return False
            for ring in ri.AtomRings():
                if len(ring) in (5, 6):
                    ring_atoms = [mol.GetAtomWithIdx(i) for i in ring]
                    if all(a.GetSymbol() == "C" for a in ring_atoms):
                        return True
            return False

        combined_mols = []
        i = 0
        while i < len(rdkit_mols):
            mol = rdkit_mols[i]

            if mol is None:
                i += 1
                continue

            # Check if this is a small metal-containing fragment
            if has_metal(mol) and mol.GetNumAtoms() < 10:
                # Look ahead for aromatic ligand fragments
                ligands = []
                j = i + 1
                while j < len(rdkit_mols) and is_small_ligand_ring(
                    rdkit_mols[j]
                ):
                    ligands.append(rdkit_mols[j])
                    j += 1

                # If we found ligands, combine them with the metal fragment
                if ligands:
                    logger.debug(
                        f"Combining metal fragment {i} with {len(ligands)} ligand(s)"
                    )
                    # Remove degree-1 carbon stub atoms from the small metal
                    # fragment before combining.  ChemDraw sometimes draws
                    # η5/η6 complexes as a small metal fragment (M + 2 C stubs)
                    # plus separate ring fragments.  The C stubs are drawing
                    # artefacts representing the bond direction to the ring
                    # centroid; they are not real atoms and must be removed so
                    # that attach_eta_bonds_for_{cp,arene}_rings can later
                    # attach the metal directly to the ring atoms.
                    stub_idxs = [
                        nbr.GetIdx()
                        for a in mol.GetAtoms()
                        if a.GetAtomicNum() not in NON_METALS_AND_METALLOIDS
                        for nbr in a.GetNeighbors()
                        if nbr.GetAtomicNum() == 6 and nbr.GetDegree() == 1
                    ]
                    if stub_idxs:
                        rw = Chem.RWMol(mol)
                        for idx in sorted(set(stub_idxs), reverse=True):
                            rw.RemoveAtom(idx)
                        mol = rw.GetMol()
                        mol.UpdatePropertyCache(strict=False)

                    combined = Chem.CombineMols(mol, ligands[0])
                    for k in range(1, len(ligands)):
                        combined = Chem.CombineMols(combined, ligands[k])

                    # Update property cache after combining molecules
                    # This is critical to avoid "Pre-condition Violation" errors
                    combined.UpdatePropertyCache(strict=False)
                    combined_mols.append(combined)
                    i = j  # Skip the ligands we just combined
                else:
                    combined_mols.append(mol)
                    i += 1
            else:
                combined_mols.append(mol)
                i += 1

        return combined_mols

    @staticmethod
    def _preprocess_cdxml_remove_multi_attachments(filepath):
        """
        Read a CDXML file and return the XML content with all
        ``NodeType="MultiAttachment"`` atoms and their connecting bonds removed.

        ChemDraw uses ``MultiAttachment`` nodes to represent η5/η6 hapticity
        in structures like metallocenes.  These phantom atoms are connected to
        the metal via ``Display="Dash"`` bonds and carry no chemical meaning.
        When RDKit reads them as regular carbon atoms it produces spurious CH₃
        groups *and* masks real substituents bonded to the metal (e.g. the two
        Ti–Me groups in TiCp₂Me₂).

        Removing the phantom atoms at the XML level—before any RDKit
        processing—preserves every genuine ligand while leaving the ring atoms
        as isolated (disconnected) components inside the same CDXML fragment.
        ``attach_eta_bonds_for_cp_rings`` / ``attach_eta_bonds_for_arene_rings``
        then reconnect the metal to the rings in the correct η5/η6 fashion.

        Args:
            filepath (str): Path to the CDXML file.

        Returns:
            str: Modified CDXML content as a string (DOCTYPE declaration
            stripped, which is acceptable for ``Chem.MolsFromCDXML``).
        """
        import io
        import xml.etree.ElementTree as ET

        tree = ET.parse(filepath)
        root = tree.getroot()

        for frag in root.iter("fragment"):
            # Collect IDs of MultiAttachment atoms in this fragment.
            multi_ids: set[str] = set()
            nodes_to_remove = []
            for child in list(frag):
                if (
                    child.tag == "n"
                    and child.get("NodeType") == "MultiAttachment"
                ):
                    node_id = child.get("id")
                    if node_id:
                        multi_ids.add(node_id)
                    nodes_to_remove.append(child)

            if not multi_ids:
                continue

            # Collect bonds that reference any MultiAttachment atom.
            bonds_to_remove = [
                child
                for child in list(frag)
                if child.tag == "b"
                and (
                    child.get("B") in multi_ids or child.get("E") in multi_ids
                )
            ]

            for node in nodes_to_remove:
                frag.remove(node)
            for bond in bonds_to_remove:
                frag.remove(bond)

        buf = io.StringIO()
        tree.write(buf, encoding="unicode", xml_declaration=False)
        return buf.getvalue()

    # ------------------------------------------------------------------
    # CDXML atom-colour helpers
    # ------------------------------------------------------------------


class PKaCDXFile(CDXFile):
    """Specialized ``CDXFile`` subclass used in pKa workflows.

    This class adds utilities on top of :class:`CDXFile` for:

    * parsing ChemDraw CDXML atom colours and element labels,
    * distinguishing explicitly drawn hydrogens from implicit/functional-group
      protons based on label structure and colour differences, and
    * providing structured atom and proton information that can be consumed
      by higher-level pKa logic (for example, to build :class:`PKaMolecule`
      instances or similar pKa-aware molecule objects).

    The class does **not** perform the pKa calculation itself; instead it
    focuses on converting CDXML drawings into a representation where
    ionizable sites and their associated protons can be identified reliably.
    """

    def _resolve_proton_from_cdxml(self, color_code=None):
        """Auto-detect proton index from CDX/CDXML colour markup.

        Args:
            color_code: CDXML color-table index used for auto-detection.

        Returns:
            tuple[int | None, list | None]:
                - Proton index when a single molecule is resolved.
                - ``None`` for the index with a list of per-fragment molecules
                  when multiple molecules are detected.

        Raises:
            ValueError: If CDXML colour parsing fails.
        """
        try:
            pka_mols = self.get_pka_molecules(
                color_code=color_code, index=":", return_list=True
            )
        except ValueError as exc:
            raise ValueError(
                "Could not auto-detect proton from CDXML colour: "
                f"{exc}\n"
                "Use -pi/--proton-index to specify the proton explicitly."
            ) from exc

        if len(pka_mols) > 1:
            logger.info(
                "Detected %s molecules with per-fragment proton "
                "auto-detection in %s.",
                len(pka_mols),
                self.filename,
            )
            return None, pka_mols

        proton_index = pka_mols[0].proton_index
        logger.info(
            "Detected proton index %s from CDXML colour in %s.",
            proton_index,
            self.filename,
        )
        return proton_index, None

    @staticmethod
    def resolve_reference_proton(
        reference, reference_proton_index, reference_color_code
    ):
        """Resolve reference proton index for CDX/CDXML files.

        Args:
            reference: Reference structure file path.
            reference_proton_index: 1-based proton index supplied by user.
            reference_color_code: CDXML color-table index used for detection.

        Returns:
            int | None: Resolved reference proton index, or None when reference
                is not provided.

        Raises:
            ValueError: If CDXML parsing fails or color-code usage is invalid.
        """
        if reference_proton_index is not None:
            return reference_proton_index
        if reference is None:
            return None

        reference = str(reference)
        if reference.endswith((".cdx", ".cdxml")):
            ref_cdx = PKaCDXFile(reference)
            ref_pka_mol = ref_cdx.get_pka_molecules(
                index="-1", color_code=reference_color_code
            )
            return ref_pka_mol.proton_index

        if reference_color_code is not None:
            raise ValueError(
                "-rcc/--reference-color-code can only be used when --reference "
                "is a .cdx/.cdxml file."
            )

        return None

    def parse_cdxml_element_colors(self):
        """Parse the CDXML file and return per-atom colour information.

        Walks every ``<fragment>`` element in document order and collects
        ``<n>`` (node / atom) elements.  Atoms without an ``Element``
        attribute are implicit carbons and are still tracked for correct
        index mapping.

        For each atom the method also inspects the ``<t>``/``<s>`` text
        spans that make up the displayed label.  When a label contains
        an "H" character rendered in a **different** colour from the
        heavy-atom symbol (e.g. ``<s color="0">O</s><s color="4">H</s>``
        for a phenol –OH), the colour of that "H" span is recorded in
        ``implicit_h_color``.  This enables detection of functional-group
        protons (–OH, –NH, …) that are *not* represented as separate
        ``<n>`` nodes but instead as implicit hydrogens on the heavy atom.

        Returns:
            list[dict]: One entry per CDXML atom, in document order, with
                keys:

                * ``cdxml_id`` – the ``id`` attribute of the ``<n>`` element
                * ``element`` – integer atomic number (6 for C when omitted)
                * ``color`` – integer colour-table index (``0`` when absent)
                * ``symbol`` – element symbol string (``"C"``, ``"H"``, …)
                * ``num_hydrogens`` – number of implicit hydrogens attached
                  (from the ``NumHydrogens`` CDXML attribute, or ``None``)
                * ``implicit_h_color`` – colour-table index of an "H" span
                  in the label that differs from the atom's own colour, or
                  ``None`` when no such span exists

        Raises:
            ValueError: If the file cannot be parsed as valid CDXML.

        Note:
            The atom order matches the order RDKit uses when reading the
            same CDXML through ``Chem.MolsFromCDXMLFile``, **before**
            ``Chem.AddHs`` adds implicit hydrogens.
        """
        from chemsmart.utils.periodictable import PeriodicTable

        pt = PeriodicTable()
        root = self._parse_cdxml_root()

        list_of_elements = []
        for fragment in self._iter_top_level_fragments(root):
            list_of_elements.extend(self._parse_fragment_nodes(fragment, pt))

        return list_of_elements

    def _parse_cdxml_root(self):
        """Parse CDXML and return the XML root element."""
        try:
            tree = ET.parse(self.filename)
        except ET.ParseError as exc:
            raise ValueError(
                f"Failed to parse CDXML file {self.filename}: {exc}"
            ) from exc
        return tree.getroot()

    def _iter_top_level_fragments(self, root):
        """Yield top-level fragment elements, excluding nested node fragments."""
        for fragment in root.iter("fragment"):
            parent = _find_element_parent(root, fragment)
            if parent is not None and parent.tag == "n":
                continue
            yield fragment

    def _parse_fragment_nodes(self, fragment, periodic_table):
        """Convert all valid CDXML nodes in one fragment into atom dicts."""
        fragment_atoms = []
        for node in fragment.findall("n"):
            if node.get("NodeType") == "ExternalConnectionPoint":
                continue

            cdxml_id = node.get("id")
            element_num = int(node.get("Element", "6"))
            color = int(node.get("color", "0"))
            num_h_attr = node.get("NumHydrogens")
            num_hydrogens = int(num_h_attr) if num_h_attr is not None else None

            spans = []
            for t_elem in node.iter("t"):
                for s_elem in t_elem.iter("s"):
                    s_text = (s_elem.text or "").strip()
                    s_color = int(s_elem.get("color", "0"))
                    if s_text:
                        spans.append((s_text, s_color))

            if color == 0 and spans:
                for s_text, s_color in spans:
                    if s_text.upper() not in ("H",):
                        color = s_color
                        break
                else:
                    color = spans[0][1]

            implicit_h_color = None
            for s_text, s_color in spans:
                if "H" in s_text and s_color != color:
                    implicit_h_color = s_color
                    break

            try:
                symbol = periodic_table.to_symbol(element_num)
            except Exception:
                symbol = "?"

            fragment_atoms.append(
                {
                    "cdxml_id": cdxml_id,
                    "element": element_num,
                    "color": color,
                    "symbol": symbol,
                    "num_hydrogens": num_hydrogens,
                    "implicit_h_color": implicit_h_color,
                }
            )

        return fragment_atoms

    def _rdkit_atom_idx_by_cdxml_id(self, rdkit_mol, cdxml_id):
        """Return the 0-based RDKit index for a CDXML node id."""
        if rdkit_mol is None:
            return None
        target_id = int(cdxml_id)
        for atom in rdkit_mol.GetAtoms():
            if atom.HasProp("_CDX_ATOM_ID"):
                if atom.GetIntProp("_CDX_ATOM_ID") == target_id:
                    return atom.GetIdx()
        return None

    def _nested_deprotonatable_cdxml_ids(self, node_cdxml_id):
        """Return nested atom ids with explicit/implicit H inside a fragment node."""
        root = self._parse_cdxml_root()
        node = None
        for candidate in root.iter("n"):
            if candidate.get("id") == str(node_cdxml_id):
                node = candidate
                break
        if node is None or node.get("NodeType") != "Fragment":
            return []

        inner_fragment = node.find("fragment")
        if inner_fragment is None:
            return []

        ids = []
        for child in inner_fragment.findall("n"):
            if child.get("NodeType") == "ExternalConnectionPoint":
                continue
            num_h_attr = child.get("NumHydrogens")
            if num_h_attr is None or int(num_h_attr) < 1:
                continue
            element = int(child.get("Element", "0"))
            if element in (1, 7, 8, 16):
                child_id = child.get("id")
                if child_id is not None:
                    ids.append(child_id)
        return ids

    def _rdkit_heavy_idx_for_implicit_h(
        self, rdkit_mol_h, atom, local_idx=None
    ):
        """Map a coloured implicit-H heavy atom to a post-AddHs RDKit index."""
        heavy_idx = self._rdkit_atom_idx_by_cdxml_id(
            rdkit_mol_h, atom["cdxml_id"]
        )
        if heavy_idx is None:
            for nested_id in self._nested_deprotonatable_cdxml_ids(
                atom["cdxml_id"]
            ):
                heavy_idx = self._rdkit_atom_idx_by_cdxml_id(
                    rdkit_mol_h, nested_id
                )
                if heavy_idx is not None:
                    break

        if heavy_idx is None and local_idx is not None:
            if 0 <= local_idx < rdkit_mol_h.GetNumAtoms():
                heavy_idx = local_idx
        return heavy_idx

    def _proton_index_from_rdkit_heavy(self, rdkit_mol_h, heavy_idx, atom):
        """Return the 1-based index of an H bonded to *heavy_idx* after AddHs."""
        heavy_atom = rdkit_mol_h.GetAtomWithIdx(heavy_idx)
        h_indices = [
            bond.GetOtherAtom(heavy_atom).GetIdx()
            for bond in heavy_atom.GetBonds()
            if bond.GetOtherAtom(heavy_atom).GetSymbol() == "H"
        ]
        if not h_indices:
            raise ValueError(
                f"No hydrogen bonded to {atom['symbol']} "
                f"(CDXML id={atom['cdxml_id']}) after AddHs."
            )

        proton_index = h_indices[0] + 1
        logger.info(
            f"Functional-group H detected on {atom['symbol']} "
            f"(CDXML id={atom['cdxml_id']}): 1-based Molecule index "
            f"{proton_index} (implicit_h_color={atom['implicit_h_color']})."
        )
        return proton_index

    def get_colored_proton_index(self, color_code=None):
        """Identify the 1-based atom index of a proton marked by colour.

        Supports two kinds of coloured protons:

        1. **Explicit H nodes** – a standalone ``<n Element="1">`` atom
           drawn in a different colour (e.g. a separate –H fragment).
        2. **Functional-group H** – a heavy-atom node whose label contains
           an "H" character in a *different* colour from the atom symbol
           (e.g. ``<s color="0">O</s><s color="4">H</s>`` for phenol –OH).
           The hydrogen is implicit (``NumHydrogens >= 1``) and only
           becomes an explicit atom after RDKit's ``Chem.AddHs``.

        Two detection modes are available:

        **Default mode** (``color_code=None``):
            Auto-detect: find the atom (explicit H *or* functional-group H)
            whose colour differs from the majority.

        **User-specified mode** (``color_code=<int>``):
            Find atoms / functional-group H spans matching that colour.

        Args:
            color_code (int | None): Colour-table index to look for.
                ``None`` triggers automatic detection.

        Returns:
            int: 1-based index of the hydrogen atom in the Molecule
                produced by ``CDXFile.get_molecules`` (i.e. after
                ``Chem.AddHs`` and 3-D embedding).

        Raises:
            ValueError: When the proton cannot be identified unambiguously.
        """
        atoms = self.parse_cdxml_element_colors()

        if not atoms:
            raise ValueError(f"No atoms found in CDXML file: {self.filename}")

        if color_code is not None:
            return self._proton_index_by_color(atoms, color_code)
        return self._proton_index_auto(atoms)

    # ----- private helpers for get_colored_proton_index -----

    def _proton_index_by_color(self, atoms, color_code):
        """Return the 1-based proton index for a user-specified colour."""
        # Case 1: explicit H node with that colour
        explicit_h = [
            (i, a)
            for i, a in enumerate(atoms)
            if a["color"] == color_code and a["symbol"] == "H"
        ]
        if len(explicit_h) == 1:
            idx, atom = explicit_h[0]
            proton_index = idx + 1
            logger.info(
                f"User-specified colour: explicit H at 1-based index "
                f"{proton_index} (CDXML id={atom['cdxml_id']}, "
                f"color={color_code})."
            )
            return proton_index
        if len(explicit_h) > 1:
            raise ValueError(
                f"Multiple explicit H atoms ({len(explicit_h)}) have "
                f"color code {color_code}."
            )

        # Case 2: functional-group implicit H with that colour
        fg_matches = [
            (i, a)
            for i, a in enumerate(atoms)
            if a["implicit_h_color"] == color_code
        ]
        if len(fg_matches) == 0:
            # Also check if any non-H atoms have that node colour (give
            # a clear message distinguishing "no match" from "not H")
            any_match = [a for a in atoms if a["color"] == color_code]
            if any_match:
                raise ValueError(
                    f"Atom(s) with color code {color_code} found, but "
                    f"none are hydrogen. Symbols: "
                    f"{[a['symbol'] for a in any_match]}."
                )
            raise ValueError(
                f"No atoms with color code {color_code} found in "
                f"{self.filename}."
            )
        if len(fg_matches) > 1:
            raise ValueError(
                f"Multiple functional-group H spans ({len(fg_matches)}) "
                f"have color code {color_code}."
            )

        cdxml_idx, atom = fg_matches[0]
        return self._resolve_implicit_h_index(atoms, cdxml_idx, atom)

    def _proton_index_auto(self, atoms):
        """Auto-detect the uniquely coloured proton."""
        # Gather *all* colours that appear – both node colours and
        # implicit-H span colours.
        all_colors = []
        for a in atoms:
            all_colors.append(a["color"])
            if a["implicit_h_color"] is not None:
                all_colors.append(a["implicit_h_color"])

        color_counts = Counter(all_colors)
        if len(color_counts) < 2:
            raise ValueError(
                "All atoms in the CDXML file share the same colour. "
                "Cannot auto-detect the proton to remove. "
                "Use -cl/--color-code to specify the colour explicitly, "
                "or use -pi/--proton-index."
            )

        majority_color = color_counts.most_common(1)[0][0]

        # Candidates: explicit H with a non-majority colour
        explicit_h = [
            (i, a)
            for i, a in enumerate(atoms)
            if a["symbol"] == "H" and a["color"] != majority_color
        ]

        # Candidates: functional-group implicit H whose span colour
        # differs from the majority
        fg_h = [
            (i, a)
            for i, a in enumerate(atoms)
            if a["implicit_h_color"] is not None
            and a["implicit_h_color"] != majority_color
        ]

        total_candidates = len(explicit_h) + len(fg_h)

        if total_candidates == 0:
            # Collect all uniquely coloured atoms for the error message
            unique_atoms = [a for a in atoms if a["color"] != majority_color]
            if unique_atoms:
                symbols = [a["symbol"] for a in unique_atoms]
                raise ValueError(
                    f"Uniquely coloured atom(s) found but none are "
                    f"hydrogen (found: {symbols}). Only hydrogen atoms "
                    f"can be removed for pKa calculations."
                )
            raise ValueError(
                "No uniquely coloured atom found in the CDXML file."
            )

        if total_candidates > 1:
            raise ValueError(
                f"Multiple uniquely coloured hydrogen atoms found "
                f"({total_candidates}). Cannot determine which proton "
                f"to remove. Use -cl/--color-code or -pi/--proton-index "
                f"to specify explicitly."
            )

        # Exactly one candidate
        if explicit_h:
            idx, atom = explicit_h[0]
            proton_index = idx + 1
            logger.info(
                f"Auto-detected explicit H at 1-based index "
                f"{proton_index} (CDXML id={atom['cdxml_id']}, "
                f"color={atom['color']})."
            )
            return proton_index

        cdxml_idx, atom = fg_h[0]
        return self._resolve_implicit_h_index(atoms, cdxml_idx, atom)

    def _resolve_implicit_h_index(self, atoms, cdxml_idx, atom):
        """Map a functional-group implicit H to a 1-based Molecule index."""
        from rdkit import Chem

        num_h = atom.get("num_hydrogens")
        nested_ids = self._nested_deprotonatable_cdxml_ids(atom["cdxml_id"])
        if (num_h is None or num_h < 1) and not nested_ids:
            raise ValueError(
                f"Atom at CDXML position {cdxml_idx + 1} "
                f"(id={atom['cdxml_id']}, {atom['symbol']}) has a "
                f"coloured H in its label but NumHydrogens is "
                f"{num_h!r}. Cannot identify an implicit hydrogen."
            )

        rdkit_mols = list(
            Chem.MolsFromCDXMLFile(self.filename, removeHs=False)
        )
        if not rdkit_mols:
            raise ValueError(
                f"RDKit could not read {self.filename} for implicit-H "
                f"resolution."
            )

        for rdkit_mol in rdkit_mols:
            if rdkit_mol is None:
                continue
            rdkit_mol_h = Chem.AddHs(rdkit_mol)
            heavy_idx = self._rdkit_heavy_idx_for_implicit_h(
                rdkit_mol_h, atom, local_idx=cdxml_idx
            )
            if heavy_idx is None:
                continue
            try:
                return self._proton_index_from_rdkit_heavy(
                    rdkit_mol_h, heavy_idx, atom
                )
            except ValueError:
                continue

        raise ValueError(
            f"No hydrogen bonded to {atom['symbol']} "
            f"(CDXML id={atom['cdxml_id']}) after AddHs."
        )

    # ------------------------------------------------------------------
    # PKaMolecule factory
    # ------------------------------------------------------------------

    def get_pka_molecules(
        self,
        proton_index=None,
        color_code=None,
        index="-1",
        return_list=False,
    ):
        """Return :class:`PKaMolecule` instance(s) with the acidic proton resolved.

        Mirrors the signature and behaviour of :meth:`CDXFile.get_molecules`:

        * ``index='-1'`` (default) – returns a **single** ``PKaMolecule``.
        * ``index=':'``             – returns a **list** of ``PKaMolecule``.
        * ``return_list=True``      – always returns a list regardless of
          *index*.

        Proton detection priority:

        1. **User-supplied atom index** – ``proton_index`` (1-based).
        2. **User-supplied colour code** – ``color_code``; the matching
           coloured hydrogen is looked up via
           :meth:`get_colored_proton_index`.
        3. **Auto-detection** – :meth:`get_pka_molecules_auto` performs
           per-fragment colour analysis to identify the proton
           independently in each fragment.

        Args:
            proton_index (int | None): Explicit 1-based proton index.
                Skips all colour-based detection when provided.
            color_code (int | None): CDXML colour-table index.  Used
                only when *proton_index* is ``None``.
            index (str | slice): Fragment selector using the same
                1-based convention as :meth:`CDXFile.get_molecules`
                (``"-1"`` = last fragment, ``":"`` = all, ``"1"`` =
                first, etc.).  Defaults to ``"-1"``.
            return_list (bool): When ``True`` the return value is always
                a list even if *index* selects a single fragment.

        Returns:
            PKaMolecule | list[PKaMolecule]: A single ``PKaMolecule``
                when *index* selects one fragment and *return_list* is
                ``False``; a list otherwise.

        Raises:
            ValueError: If the proton cannot be identified or validated.
        """
        from chemsmart.io.molecules.structure import PKaMolecule

        # Build the full list of PKaMolecules for all fragments first.
        if proton_index is None and color_code is None:
            all_pka_mols = self.get_pka_molecules_auto()
        else:
            if proton_index is None:
                proton_index = self.get_colored_proton_index(
                    color_code=color_code,
                )
            all_pka_mols = [
                PKaMolecule(molecule=mol, proton_index=proton_index)
                for mol in self.molecules
            ]

        # Apply the same index semantics as CDXFile.get_molecules.
        if index == ":":
            selection = all_pka_mols
        else:
            parsed_index = (
                index
                if isinstance(index, slice)
                else string2index_1based(str(index))
            )
            selection = all_pka_mols[parsed_index]

        if return_list:
            return selection if isinstance(selection, list) else [selection]
        return selection

    # ------------------------------------------------------------------
    # Per-fragment colour parsing and auto-detection
    # ------------------------------------------------------------------

    def parse_cdxml_fragment_colors(self):
        """Parse per-fragment atom colour information from a CDXML file.

        Unlike :meth:`parse_cdxml_element_colors`, which returns a flat
        list across all fragments, this method returns a **list of lists**
        where each inner list contains the atom-colour dicts for one
        top-level ``<fragment>`` element.

        The per-fragment grouping preserves the 1-to-1 correspondence
        between fragments and the ``Molecule`` objects returned by
        :meth:`CDXFile.molecules` / ``Chem.MolsFromCDXMLFile``.

        Returns:
            list[list[dict]]: One sub-list per top-level fragment.
                Each dict has the same keys as
                :meth:`parse_cdxml_element_colors`.

        Raises:
            ValueError: If the file cannot be parsed as valid CDXML.
        """
        from chemsmart.utils.periodictable import PeriodicTable

        pt = PeriodicTable()
        root = self._parse_cdxml_root()

        fragments_atoms = []
        for fragment in self._iter_top_level_fragments(root):
            fragment_atoms = self._parse_fragment_nodes(fragment, pt)
            if fragment_atoms:
                fragments_atoms.append(fragment_atoms)

        return fragments_atoms

    def _detect_proton_in_fragment(self, atoms, fragment_index=None):
        """Auto-detect the uniquely coloured proton within a single fragment.

        The logic mirrors :meth:`_proton_index_auto` but operates on a
        fragment-local atom list and returns a **fragment-local** 0-based
        index (the offset within the fragment's atom list before
        ``AddHs``).

        For implicit / functional-group hydrogens the method returns a
        tuple ``(heavy_atom_local_idx, atom_dict)`` so the caller can
        resolve the final Molecule index via RDKit ``AddHs``.

        Args:
            atoms: List of atom dicts for one fragment (from
                :meth:`parse_cdxml_fragment_colors`).
            fragment_index: Optional fragment number for error messages.

        Returns:
            dict: With keys:
                * ``type`` – ``"explicit"`` or ``"implicit"``
                * ``local_idx`` – 0-based position in the fragment's
                  atom list (before ``AddHs``)
                * ``atom`` – the atom dict

        Raises:
            ValueError: When the proton cannot be identified.
        """
        frag_info = (
            f" (fragment {fragment_index})"
            if fragment_index is not None
            else ""
        )

        all_colors = []
        for a in atoms:
            all_colors.append(a["color"])
            if a["implicit_h_color"] is not None:
                all_colors.append(a["implicit_h_color"])

        color_counts = Counter(all_colors)
        if len(color_counts) < 2:
            raise ValueError(
                f"All atoms in fragment{frag_info} share the same colour. "
                "Cannot auto-detect the proton to remove."
            )

        majority_color = color_counts.most_common(1)[0][0]

        explicit_h = [
            (i, a)
            for i, a in enumerate(atoms)
            if a["symbol"] == "H" and a["color"] != majority_color
        ]
        # Functional-group implicit H on *heavy* atoms only — skip
        # explicit H nodes to avoid double-counting.
        fg_h = [
            (i, a)
            for i, a in enumerate(atoms)
            if a["symbol"] != "H"
            and a["implicit_h_color"] is not None
            and a["implicit_h_color"] != majority_color
        ]

        total = len(explicit_h) + len(fg_h)

        if total == 0:
            unique = [a for a in atoms if a["color"] != majority_color]
            if unique:
                raise ValueError(
                    f"Uniquely coloured atom(s) found in fragment{frag_info} "
                    f"but none are hydrogen (found: "
                    f"{[a['symbol'] for a in unique]})."
                )
            raise ValueError(
                f"No uniquely coloured atom found in fragment{frag_info}."
            )

        if total > 1:
            raise ValueError(
                f"Multiple uniquely coloured H atoms ({total}) in "
                f"fragment{frag_info}. Cannot determine which proton "
                f"to remove."
            )

        if explicit_h:
            idx, atom = explicit_h[0]
            return {"type": "explicit", "local_idx": idx, "atom": atom}

        idx, atom = fg_h[0]
        return {"type": "implicit", "local_idx": idx, "atom": atom}

    def get_pka_molecules_auto(self):
        """Per-fragment proton auto-detection → list of PKaMolecule.

        For each top-level ``<fragment>`` in the CDXML file:

        1. Parse atom colours within that fragment.
        2. Identify the dominant colour of the fragment.
        3. Find the uniquely coloured hydrogen (explicit or
           functional-group implicit).
        4. Map the proton back to the 1-based index in the
           ``Molecule`` produced after ``Chem.AddHs`` + embedding.
        5. Wrap the molecule as a :class:`PKaMolecule`.

        Falls back to :meth:`get_colored_proton_index` (file-global
        detection) if per-fragment parsing produces only one fragment.

        Returns:
            list[PKaMolecule]: One ``PKaMolecule`` per fragment with
                the per-fragment ``proton_index`` attached.

        Raises:
            ValueError: If detection fails for any fragment.
        """
        from rdkit import Chem

        from chemsmart.io.molecules.structure import PKaMolecule

        fragments_atoms = self.parse_cdxml_fragment_colors()
        molecules = self.molecules  # list[Molecule], one per fragment

        if len(fragments_atoms) != len(molecules):
            logger.warning(
                f"Fragment count ({len(fragments_atoms)}) differs from "
                f"molecule count ({len(molecules)}). Falling back to "
                f"global proton detection."
            )
            proton_index = self.get_colored_proton_index()
            return [
                PKaMolecule(molecule=mol, proton_index=proton_index)
                for mol in molecules
            ]

        # Read RDKit mols once for implicit-H resolution
        rdkit_mols = list(
            Chem.MolsFromCDXMLFile(self.filename, removeHs=False)
        )
        rdkit_mols_h = []
        for rm in rdkit_mols:
            if rm is not None:
                rdkit_mols_h.append(Chem.AddHs(rm))
            else:
                rdkit_mols_h.append(None)

        pka_molecules = []
        for frag_idx, (frag_atoms, mol, rdkit_mol_h) in enumerate(
            zip(fragments_atoms, molecules, rdkit_mols_h)
        ):
            detection = self._detect_proton_in_fragment(
                frag_atoms, fragment_index=frag_idx + 1
            )

            if rdkit_mol_h is None:
                raise ValueError(
                    f"RDKit molecule for fragment {frag_idx + 1} is "
                    f"None; cannot resolve proton index."
                )

            if detection["type"] == "explicit":
                heavy_idx = self._rdkit_atom_idx_by_cdxml_id(
                    rdkit_mol_h, detection["atom"]["cdxml_id"]
                )
                if heavy_idx is None:
                    heavy_idx = detection["local_idx"]
                proton_index = heavy_idx + 1
            else:
                heavy_idx = self._rdkit_heavy_idx_for_implicit_h(
                    rdkit_mol_h,
                    detection["atom"],
                    local_idx=detection["local_idx"],
                )
                if heavy_idx is None:
                    raise ValueError(
                        f"No hydrogen bonded to "
                        f"{detection['atom']['symbol']} "
                        f"(CDXML id={detection['atom']['cdxml_id']}) "
                        f"in fragment {frag_idx + 1} after AddHs."
                    )
                proton_index = self._proton_index_from_rdkit_heavy(
                    rdkit_mol_h, heavy_idx, detection["atom"]
                )

            logger.info(
                f"Fragment {frag_idx + 1}: detected proton at 1-based "
                f"index {proton_index} "
                f"(type={detection['type']}, "
                f"cdxml_id={detection['atom']['cdxml_id']})."
            )
            pka_molecules.append(
                PKaMolecule(molecule=mol, proton_index=proton_index)
            )

        return pka_molecules
