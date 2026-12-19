########################
 Molecule Input Formats
########################

CHEMSMART provides flexible molecule input capabilities, supporting multiple file formats and molecular representations.
This page describes the various ways you can create molecules for use in quantum chemistry calculations.

.. note::

   For more information about CHEMSMART's design and capabilities, see the preprint: https://arxiv.org/abs/2508.20042

*******************
 Workflow Overview
*******************

The following diagram illustrates how different input formats are processed to create molecules for quantum chemistry
calculations:

.. code:: text

   ┌──────────────────┐
   │  Input Sources   │
   └──────────────────┘
           │
           ├─── ASE Atoms
           ├─── Pymatgen Molecule
           ├─── RDKit Molecule
           ├─── File Formats (.xyz, .sdf, .pdb, .com/.log, .inp/.out, .db, .cdx/.cdxml, etc.)
           └─── PubChem queries (by name, CID, or SMILES)
           │
           ▼
   ┌──────────────────────────────┐
   │  Input Processing            │  ──────►  Creates Molecule Object
   │  (chemsmart.io)              │           (parses all supported input formats)
   └──────────────────────────────┘
           │
           ▼
   ┌──────────────────┐
   │    Molecule      │  ──────►  Central molecular representation
   │     Object       │           (symbols, positions, charge, multiplicity)
   └──────────────────┘
           │
           ├─────────────────────────────────┐
           ▼                                 ▼
   ┌──────────────────┐            ┌──────────────────┐
   │ chemsmart.jobs   │            │ chemsmart.jobs   │
   │ .gaussian.writer │            │   .orca.writer   │
   └──────────────────┘            └──────────────────┘
           │                                 │
           ▼                                 ▼
   ┌──────────────────┐            ┌──────────────────┐
   │  .com/.gjf files │            │    .inp files    │
   │  (Gaussian, Inc.)│            │      (ORCA)      │
   └──────────────────┘            └──────────────────┘

************************
 Supported File Formats
************************

Coordinate Files
================

XYZ Files
---------

Standard XYZ format for atomic coordinates:

.. code:: bash

   # Single structure
   chemsmart sub -s server gaussian -p project -f molecule.xyz -c 0 -m 1 opt

   # Multi-structure file (select 5th structure)
   chemsmart sub -s server gaussian -p project -f molecules.xyz -i 5 -c 0 -m 1 opt

.. note::

   XYZ files do not contain charge or multiplicity information. You must specify these using ``-c`` and ``-m`` flags.

NumPy Archives (.npz)
---------------------

The supported dataset layouts are DGL QM9 (``R``, ``Z``, ``N``) and official revQM9 (``coords``, ``charges``, optionally
``elements``). In revQM9, ``charges`` are atomic numbers, not partial charges. If additional element identities are
provided, they must agree. Coordinates must be in Angstrom.

Dataset downloads:

-  `qm9_eV.npz <https://data.dgl.ai/dataset/qm9_eV.npz>`_ (download hosted by DGL).
-  `revQM9.npz <https://zenodo.org/records/10689884>`_ (dataset authors' Zenodo page).

.. code:: bash

   chemsmart sub -s server gaussian -p project -f revQM9.npz -i 1 -c 0 -m 1 opt

The reader imports atomic species and coordinates. revQM9's total energy is assigned to ``molecule.energy``, in Hartree.
DGL QM9's ``U0`` is assigned to ``molecule.U0`` because it is an atom-reference-adjusted 0 K energy, rather than the
total molecular energy represented by ``molecule.energy``. For the supported QM9 and revQM9 layouts, the molecule read
from the file has charge 0 and multiplicity 1, but job commands still require ``-c`` and ``-m``. The Python API defaults
to the last structure. Other NPZ schemas and zero padding are not supported. Object arrays are read using restricted
NumPy reconstruction.

Supported per-molecule dataset properties are available as ``molecule.homo``, ``molecule.lumo``, and similar attributes,
using original field names and values without unit conversion. ``molecule.dataset_source`` identifies the detected
layout, not verified provenance. The ``atomization_test`` array in revQM9 has a different length from the structure
arrays and is not imported. The NPZ database import preserves supported per-molecule properties; specify ``--dataset``
to declare their source and units.

SDF Files
---------

Structure-Data Format files with 2D or 3D coordinates:

.. code:: bash

   chemsmart sub -s server gaussian -p project -f molecule.sdf -c 0 -m 1 opt

PDB Files
---------

Protein Data Bank (PDB) coordinate files, including single-model structures and multi-model ensembles delimited by
``MODEL`` / ``ENDMDL`` records:

.. code:: bash

   # Single-model PDB
   chemsmart sub -s server gaussian -p project -f molecule.pdb -c 0 -m 1 opt

   # Multi-model PDB (select 3rd model)
   chemsmart sub -s server gaussian -p project -f ensemble.pdb -i 3 -c 0 -m 1 opt

Gaussian Files
==============

Gaussian Input Files (.com, .gjf)
---------------------------------

Gaussian input files contain route, charge, multiplicity, and coordinates:

.. code:: bash

   chemsmart sub -s server gaussian -p project -f input.com opt

.. tip::

   CHEMSMART reads the existing charge and multiplicity from ``.com`` files. Override with ``-c`` and ``-m`` if needed.

Gaussian Output Files (.log, .out)
----------------------------------

Use optimized structures from Gaussian output:

.. code:: bash

   # Use last structure from optimization
   chemsmart sub -s server gaussian -p project -f opt.log sp

   # Use specific structure (e.g., 10th structure from scan)
   chemsmart sub -s server gaussian -p project -f scan.log -i 10 sp

ORCA Files
==========

ORCA Input Files (.inp)
-----------------------

ORCA input files with coordinates and calculation settings:

.. code:: bash

   chemsmart sub -s server gaussian -p project -f input.inp opt

ORCA Output Files (.out)
------------------------

Extract structures from ORCA calculations:

.. code:: bash

   chemsmart sub -s server gaussian -p project -f orca_opt.out sp

xTB Files
=========

xTB Main Output Files (.out)
----------------------------

An xTB calculation writes its results to a **directory** (containing ``charges``, ``xtbopt.log``, ``g98.out``, and so
on). For geometry input you can point ``-f`` at the xTB main output file; when given a file path, CHEMSMART
automatically resolves it to the parent calculation directory and reads the associated auxiliary files. Each xTB
calculation directory must contain exactly one xTB main output.

.. code:: bash

   chemsmart sub -s server gaussian -p project -f co2_ohess/co2_ohess.out sp

CREST Files
===========

A CREST calculation writes its results to a **directory** (containing ``crest_conformers.xyz``, ``crest.energies``,
``crest_dynamics.trj``, and other auxiliary files).

CREST Ensemble XYZ Files
------------------------

These are standard single- or multi-frame XYZ files and can be passed directly with ``-f``: ``crest_best.xyz`` is the
lowest-energy conformer (a single structure) and the usual starting point for follow-up DFT jobs;
``crest_conformers.xyz`` is the conformer ensemble sorted by energy, for conformational sampling; and
``crest_rotamers.xyz`` is the rotamer ensemble, for cases where rotamers rather than only conformers are needed as
geometry input.

.. code:: bash

   # Using Gaussian via the gaussian subcommand: Optimization on CREST best conformer
   chemsmart sub -s server gaussian -p project -f crest_best.xyz -c 0 -m 1 opt

   # Using Gaussian via the gaussian subcommand: TS optimization on CREST conformer ensemble
   chemsmart sub -s server gaussian -p project -f crest_conformers.xyz -c 0 -m 1 crest -j ts

   # Using ORCA via the orca subcommand: Single-point calculation on a selected CREST rotamer
   chemsmart sub -s server orca -p project -f crest_rotamers.xyz -i 3 -c 0 -m 1 opt

   # Visualize an ensemble
   chemsmart run mol -f crest_conformers.xyz -i ':' visualize
   chemsmart run mol -f crest_rotamers.xyz -i ':' visualize

CREST Dynamics Trajectory File
------------------------------

CREST MD trajectories are saved as ``crest_dynamics.trj``. The trajectory can be inspected with:

.. code:: bash

   chemsmart run mol -f crest_dynamics.trj -i ':' visualize

CREST Optimization Log File
---------------------------

CREST geometry-optimization intermediates are written to ``crestopt.log``. The optimization trajectory can be inspected
with:

.. code:: bash

   chemsmart run mol -f crestopt.log -i ':' visualize

ChemDraw Files
==============

ChemDraw XML (.cdxml) and Binary (.cdx) Files
---------------------------------------------

CHEMSMART supports reading molecular structures directly from ChemDraw files, including **organometallic complexes**
with aromatic ligands such as Cp, Cp\*, and benzene rings.

.. code:: bash

   # Organic molecule
   chemsmart sub -s server gaussian -p project -f molecule.cdxml -c 0 -m 1 opt

   # Organometallic complex (charge and multiplicity must be specified explicitly)
   chemsmart sub -s server gaussian -p project -f ferrocene.cdxml -c 0 -m 1 opt

.. tip::

   You can submit a Gaussian optimization directly from a ChemDraw file in a single command:

   .. code:: bash

      chemsmart sub -s server gaussian -p project -f molecule.cdxml -c 0 -m 1 opt

   This will:

   #. Read the molecular structure from the ChemDraw file
   #. Generate 3D coordinates using RDKit's EmbedMolecule
   #. Create a Gaussian input file with specified charge and multiplicity
   #. Submit the geometry optimization job to the HPC cluster

.. note::

   -  Both binary (``.cdx``) and XML-based (``.cdxml``) ChemDraw formats are supported.

   -  RDKit is used internally to parse ChemDraw files and generate 3D coordinates.

   -  For multi-molecule ChemDraw files, use ``-i`` to select a specific molecule when submitting jobs.

   -  3D coordinates are automatically generated from 2D structures.

   -  Reading binary ``.cdx`` files requires the Open Babel **CLI** (``obabel`` on ``PATH``) when RDKit cannot parse the
      file. This is separate from the Python ``openbabel`` / ``pybel`` bindings used for generic format conversion. If
      ``obabel`` is not available, save the file as ``.cdxml`` instead.

   -  Charge and multiplicity of organometallic complexes are **not** inferred from the ChemDraw file – always specify
      ``-c`` and ``-m`` explicitly.

**Example: Multi-molecule ChemDraw file**

.. code:: bash

   # Select the 2nd molecule from a ChemDraw file with multiple structures
   chemsmart sub -s server gaussian -p project -f molecules.cdxml -i 2 -c 0 -m 1 opt

.. warning::

   **Converting multi-fragment ChemDraw files:** by default, ``chemsmart run convert`` (and ``FileConverter``) writes
   only the **last** molecule, consistent with other multi-structure formats. To emit every fragment as numbered files
   (``basename_1.ext``, ``basename_2.ext``, …), pass ``-z`` / ``--include-intermediate-structures``:

   .. code:: bash

      chemsmart run convert -i two_molecules.cdxml -o two_molecules.xyz -z

For full details on organometallic complex support and its restrictions, see :doc:`chemdraw-organometallic`.

CIF Files (Crystallographic Information Files)
==============================================

**NEW**: CHEMSMART now supports reading molecular structures from CIF (Crystallographic Information File) format,
commonly used for crystal structures from databases like the Cambridge Crystallographic Data Centre (CCDC).

Reading Local CIF Files
-----------------------

CIF files contain crystallographic data including atomic coordinates and unit cell parameters:

.. code:: bash

   # Gaussian job with CIF file
   chemsmart sub -s server gaussian -p project -f structure.cif -c 0 -m 1 opt

   # ORCA job with CIF file
   chemsmart sub -s server orca -p project -f structure.cif -c 0 -m 1 opt

**Python API:**

.. code:: python

   from chemsmart.io.molecules.structure import Molecule

   # Read a single structure from a CIF file
   mol = Molecule.from_cif_file('structure.cif')

   # Read with return_list option
   mols = Molecule.from_cif_file('structure.cif', return_list=True)

   # Also works with from_filepath (auto-detects .cif extension)
   mol = Molecule.from_filepath('structure.cif')

.. note::

   -  CIF files are commonly used for crystallographic data

   -  CHEMSMART parses CIF files with its own ``CIFFile`` reader, which reads the **crystallographic asymmetric unit**
      without applying space-group symmetry. For molecules lying on special positions this may be only part of the
      discrete molecule (e.g., benzene, CCDC 725244, sits on an inversion centre in Pbca, so its asymmetric unit
      contains half a benzene molecule, C3H3). To obtain the deposited discrete molecule from a CCDC deposition number,
      use ``Molecule.from_ccdc()`` with a licensed local CSD Python API installation (see below).

   -  For multi-structure CIF files, use ``-i`` to select a specific structure

   -  Charge and multiplicity must be specified with ``-c`` and ``-m`` flags

*********************
 Molecular Databases
*********************

CHEMSMART Database Files (.db)
==============================

CHEMSMART ``.db`` files are produced by the database workflow, typically with ``chemsmart run database assemble`` (see
:doc:`database-assemble`). When a CHEMSMART database is used as molecular input, CHEMSMART first selects the requested
record, molecule, or structure, then passes the selected geometry, charge, and multiplicity to Gaussian, ORCA, or PyMOL
(see :doc:`database-workflow`).

.. tip::

   Use ``chemsmart run database query -f chemsmart.db`` to list available record indices and IDs before selecting
   structures from a database.

.. code:: bash

   # By index of the record (last structure by default)
   chemsmart sub -s server gaussian -p project -f chemsmart.db --ri 3 opt

   # By record ID and structure index
   chemsmart sub -s server gaussian -p project -f chemsmart.db --rid a1b2c3d4e5f6 -i 5 sp

   # By structure ID
   chemsmart sub -s server orca -p project -f chemsmart.db --sid c4d5e6f78a9b ts

   # By molecule ID (all structures in the molecule)
   chemsmart run mol -f chemsmart.db --mid ABCDEFGHIJKLMN-U visualize

PubChem Integration
===================

Query PubChem directly by name, CID, or SMILES:

.. code:: bash

   # By compound name
   chemsmart sub -s server gaussian -p project -P water -c 0 -m 1 -l water opt

   # By CID (Compound ID)
   chemsmart sub -s server gaussian -p project -P 962 -c 0 -m 1 -l water opt

   # By SMILES string
   chemsmart sub -s server gaussian -p project -P "O=Cc1ccccc1" -c 0 -m 1 -l benzaldehyde opt

.. note::

   -  When using ``-P`` (PubChem), the ``-l`` flag specifies the output filename.
   -  PubChem queries support compound names, CIDs (Compound IDs), and SMILES strings.
   -  SMILES strings are processed by PubChem to retrieve 3D structures and generate coordinates.

CCDC Database Integration
=========================

**NEW**: Retrieve crystal structures directly from the Cambridge Crystallographic Data Centre (CCDC) database by
deposition number.

.. code:: bash

   # Gaussian optimization with CCDC structure
   chemsmart sub -s server gaussian -p project -CC 1428476 -c 0 -m 1 opt

   # ORCA single point with CCDC structure
   chemsmart sub -s server orca -p project -CC 1428476 -c 0 -m 1 sp

   # With custom label
   chemsmart sub -s server gaussian -p project -CC 1428476 -l complex -c 0 -m 1 opt

.. note::

   The short flag is ``-CC`` (not ``-C``), because ``-C`` is already used for ``--custom-solvent`` in Gaussian jobs.

**Python API:**

.. code:: python

   from chemsmart.io.molecules.structure import Molecule

   # Retrieve structure from CCDC by deposition number
   mol = Molecule.from_ccdc(1428476)

   # With return_list option
   mols = Molecule.from_ccdc(1428476, return_list=True)

**Retrieval routes:**

The following retrieval routes are available:

#. **Local CSD Python API (preferred).** If the licensed ``ccdc`` package (CSD Python API) is installed and activated,
   the structure is retrieved directly from the local CSD installation and the deposited *discrete molecule* is returned
   (e.g., one benzene molecule, C6H6, for CCDC 725244). This is the recommended route for users with a CSD licence.

#. **HTTP CIF retrieval (explicit opt-in).** If a verified direct CIF endpoint is configured, Python callers may pass
   ``allow_asymmetric_unit=True`` to ``Molecule.from_ccdc``. This parses the crystallographic **asymmetric unit**, which
   may contain only part of a molecule. The command line requires the local CSD Python API.

**CSD Python API requirement and configuration:**

Using CCDC deposition numbers requires the **licensed** `CSD Python API
<https://www.ccdc.cam.ac.uk/solutions/csd-core/components/csd-python-api/>`_ (the ``ccdc`` package). Follow CCDC's `CSD
Python API installation notes <https://downloads.ccdc.cam.ac.uk/documentation/API/installation_notes.html>`_, with the
CHEMSMART-specific points below.

#. **Install csd-python-api into the CHEMSMART environment.** CHEMSMART imports ``ccdc`` in its own process, so the
   package must be installed in the environment that runs ``chemsmart``, not in a separate environment such as the
   ``my_env`` used in CCDC's examples, nor only in the Python bundled with the CSD Portfolio. Activate the CHEMSMART
   environment first, then use one of CCDC's routes:

   .. code:: bash

      conda activate chemsmart

      # conda, from CCDC's channel (dependencies from conda-forge, not the default channel)
      conda install --channel=https://conda.ccdc.cam.ac.uk csd-python-api

      # or pip, from CCDC's package index
      python -m pip install --extra-index-url https://pip.ccdc.cam.ac.uk/ csd-python-api

      # or offline, from the downloaded and unzipped CSD Python API conda package
      conda install -c <PATH to ccdc_conda_channel> csd-python-api

   CCDC provides packages for Python 3.10 to 3.13 (fully supported on 3.11 to 3.13); CHEMSMART uses Python 3.10. On
   macOS, CCDC supports only its conda package with the x86_64 Miniforge installer (run under Rosetta on Apple Silicon).
   The ``csd-python-api`` package cannot be listed in CHEMSMART's ``environment.yml`` or ``pyproject.toml``: it is
   licensed, served from CCDC's own channel or index, and its dependency pins may conflict with CHEMSMART's (see the
   warning below).

#. **Activate the licence.** If the CSD Portfolio is installed and activated, the CSD Python API picks up that licence
   automatically. For a standalone installation, set ``CCDC_LICENSING_CONFIGURATION`` to ``la-code;ACTIVATION-KEY`` (a
   node-locked activation key) or ``lf-server;http://SERVER-NAME:PORT`` (a licence server, common on HPC clusters),
   either in the shell or in the ``CCDC`` mapping below.

#. **Check the data location.** A standard installation writes ``CSD.ini`` (``~/.config/CCDC/CSD.ini`` on Linux and
   macOS, ``%HOMEPATH%\AppData\Roaming\CCDC\CSD.ini`` on Windows), whose ``root`` points to the ``ccdc-data`` folder.
   With a standard installation, no further settings are needed.

#. **Only for components in non-standard locations: configure CHEMSMART.** Run ``chemsmart config ccdc --folder
   <CCDC_FOLDER>`` (``--folder``/``-f`` is required) to create ``~/.chemsmart/usersettings.yaml`` from the bundled
   template if needed, set ``CSDHOME`` and fill in the paths of the commented variables, uncommenting those whose path
   exists. The installation notes list these six variables; the template includes all of them commented out:

.. code:: yaml

   # ~/.chemsmart/usersettings.yaml
   CCDC:
     CCDC_ISOSTAR_DATA_DIRECTORY: /home/user/CCDC/ccdc-data/isostar
     CCDC_MOGUL_DATA: /home/user/CCDC/ccdc-data/mogul
     CCDC_MOGUL_INITIALISATION_FILE: /path/to/site-packages/ccdc/parameter_files/mogul.ini
     CCDC_CROSSMINER_DATABASE: /home/user/CCDC/ccdc-data/crossminer/csd_pdb_crossminer.feat
     CCDC_CROSSMINER_FEATURE_DEFINITIONS: /home/user/CCDC/ccdc-data/crossminer/feature_definitions
     GOLD_DIR: /home/user/CCDC/ccdc-software/gold/GOLD

A CCDC installation folder (here ``/home/user/CCDC``) contains sibling ``ccdc-software`` and ``ccdc-data`` folders.
``GOLD_DIR`` lies in ``ccdc-software`` and the data variables in ``ccdc-data``. The template writes the installation
folder as the placeholder ``/path/to/CCDC``, so ``CSDHOME`` is ``/path/to/CCDC/ccdc-software``.

``chemsmart config ccdc --folder <CCDC_FOLDER>`` takes this installation folder (e.g. ``~/CCDC``; a system-wide macOS
installation is usually ``/Applications/CCDC``) and replaces ``/path/to/CCDC`` with it in every line, so ``CSDHOME``
becomes ``<CCDC_FOLDER>/ccdc-software`` and the ``GOLD_DIR`` and data paths point into the same installation. Each
filled line whose path exists is uncommented, so the variable is exported; a line whose path does not exist stays
commented and is reported, because exporting a nonexistent path would override the CSD Python API's own defaults.
Running the command again after installing a missing component uncomments its line. The folder must contain
``ccdc-software``; giving the ``ccdc-software`` folder itself is reported as an error. A relative folder is saved as an
absolute path, and only lines inside the ``CCDC`` section are changed. If the ``CCDC`` section of an existing settings
file lacks some of the template's lines (e.g. one written by an older CHEMSMART version), they are added first, so they
are filled too. Two values cannot be derived from the installation folder. ``CCDC_MOGUL_INITIALISATION_FILE`` points to
``ccdc/parameter_files/mogul.ini`` in the Python environment where the CSD Python API is installed, which may be a
different Python from CHEMSMART's (for example, the one bundled with the CSD Portfolio).
``CCDC_LICENSING_CONFIGURATION`` is ``la-code;<ACTIVATION-KEY>`` or ``lf-server;http://SERVER:PORT`` (step 2). Give
either explicitly with ``--mogul-ini`` (``-m``) or ``--licensing`` (``-l``); it is then written uncommented, after
``CCDC:`` and its other set keys and before the commented lines. Without these options, the commented template lines
(with the placeholders ``/path/to/site-packages`` and ``SERVER-NAME:PORT``) are kept for you to edit later:

.. code:: bash

   chemsmart config ccdc --folder <CCDC_FOLDER> \
       --mogul-ini /path/to/site-packages/ccdc/parameter_files/mogul.ini \
       --licensing "lf-server;http://SERVER:PORT"

Edit or comment out any filled variable your installation does not need. Values that still hold a placeholder
(``/path/to/CCDC``, ``/path/to/site-packages`` or ``SERVER-NAME:PORT``) are never exported.

On Windows, quote values that contain backslashes or spaces:

.. code:: yaml

   CCDC:
     CSDHOME: 'C:\Program Files\CCDC\ccdc-software'
     CCDC_MOGUL_DATA: 'C:\ProgramData\CCDC\ccdc-data\mogul'

CHEMSMART loads this mapping and exports the variables into the environment before importing the ``ccdc`` package;
variables already set in the shell take precedence and are not overwritten. Values may contain ``~`` (home directory)
and ``$VARIABLES``, which are expanded when the settings are loaded. If the CSD Python API is not installed or not
activated, molecule retrieval fails with guidance unless the Python caller explicitly opts into the asymmetric-unit
fallback and has configured a direct CIF endpoint.

Library search paths are different: ``LD_LIBRARY_PATH`` (Linux) and ``DYLD_LIBRARY_PATH`` (macOS) are read when a
program starts, so they cannot be set from this mapping. Set them in the shell if needed, and make sure they do not
still reference an older CSD Python API, as CCDC's notes warn.

**Verify the installation** inside the CHEMSMART environment. This runs the same check as ``-CC``: it exports the
``CCDC`` mapping, imports ``ccdc`` and checks the licence. ``True`` means CCDC deposition numbers can be retrieved.

.. code:: bash

   python -c "from chemsmart.io.molecules.ccdc import CCDCReader; print(CCDCReader.csd_api_available())"

.. warning::

   **Version compatibility:** match ``csd-python-api`` with both the Python version and the other packages in the
   environment. The CCDC conda packages for csd-python-api 3.7.2 and 3.8.x require ``scipy<1.15`` and
   ``scikit-learn<1.6``, whereas CHEMSMART currently pins ``scipy==1.15.2`` and ``scikit-learn>=1.6.1``. The scipy
   constraint can be resolved with scipy 1.14.1, but there is no scikit-learn version satisfying both constraints.
   Downgrading csd-python-api to 3.7.2 therefore does **not** resolve the scikit-learn conflict. Check the dependencies
   before installing the CSD Python API into an existing CHEMSMART environment; use a separate environment or adjust the
   version pins only after testing the affected functionality.

.. tip::

   The CCDC option ``-CC`` works similarly to the PubChem option ``-P``:

   -  Use ``-l`` to specify a custom output filename
   -  CCDC molecule retrieval through the CLI requires the licensed local CSD Python API

**Configuring an HTTP CIF endpoint:**

CCDC's Access Structures search page is not a direct CIF endpoint. No endpoint is configured by default. If you have
access to a verified direct CIF endpoint, set ``CCDC_CIF_URL_TEMPLATE`` to its URL with a literal
``{deposition_number}`` placeholder. Set this before starting Python. For example:

.. code:: bash

   export CCDC_CIF_URL_TEMPLATE='https://example.org/cif/{deposition_number}'

.. code:: python

   # May return an incomplete molecule; inspect the resulting structure.
   mol = Molecule.from_ccdc(725244, allow_asymmetric_unit=True)

Alternatively, download a CIF through CCDC's Access Structures website and read it with ``Molecule.from_cif_file``. The
same asymmetric-unit limitation applies.

**Caching:**

``CCDCReader`` accepts an optional ``cache_dir``. Local CSD exports and HTTP CIF downloads use separate cache files.
When ``cache=False``, callers of ``fetch_cif()`` own the returned temporary file and must delete it. Files created by
``get_molecule()`` are removed automatically after parsing.

**Error Handling:**

Clear error messages are provided for common issues:

-  Invalid deposition numbers
-  Network failures (with automatic retry)
-  Missing or restricted structures
-  CIF parsing errors

ASE Database and Trajectory Files (.db, .traj)
==============================================

Use structures from ASE database or trajectory files:

.. code:: bash

   # From ASE database
   chemsmart sub -s server gaussian -p project -f molecules.db -i 5 -c 0 -m 1 opt

   # From ASE trajectory
   chemsmart sub -s server gaussian -p project -f md.traj -i 10 -c 0 -m 1 opt

***************************
 Python Object Integration
***************************

CHEMSMART's ``Molecule`` class provides seamless integration with popular Python chemistry libraries:

From ASE Atoms
==============

.. code:: python

   from ase import Atoms
   from chemsmart.io.molecules.structure import Molecule

   # Create ASE Atoms object
   atoms = Atoms('H2O', positions=[[0, 0, 0], [0, 0, 1], [0, 1, 0]])

   # Convert to CHEMSMART Molecule
   molecule = Molecule.from_ase_atoms(atoms)

From RDKit Mol
==============

.. code:: python

   from rdkit import Chem
   from rdkit.Chem import AllChem
   from chemsmart.io.molecules.structure import Molecule

   # Create RDKit molecule from SMILES
   rdkit_mol = Chem.MolFromSmiles('CCO')
   AllChem.EmbedMolecule(rdkit_mol)

   # Convert to CHEMSMART Molecule
   molecule = Molecule.from_rdkit_mol(rdkit_mol)

Aromaticity Detection (``is_aromatic``)
---------------------------------------

The ``is_aromatic`` property detects aromaticity by converting the molecule to an RDKit representation and checking
whether any atom both carries the aromatic flag **and** belongs to a ring. This guards against false positives in
acyclic molecules (e.g. H₂O, MgI₂) that can arise when the geometry-based bond-order heuristic assigns a bond order of
1.5 to short single bonds.

.. note::

   **Known limitations of aromaticity detection:**

   -  Bond orders are inferred purely from 3D geometry (interatomic distances), not from an electronic structure
      calculation. This means the detection is **model-dependent** and may not match formal aromaticity criteria in all
      cases.

   -  **Edge cases** such as the cyclopropenyl cation (aromatic) versus the cyclopropenyl radical (non-aromatic) may not
      be distinguished correctly, because the outcome depends on how bond orders and electron counts are assigned from
      the geometry alone.

   -  For borderline or unusual systems (strained rings, metal-organic frameworks, non-Kekulé structures, etc.) the
      result should be treated as a heuristic estimate rather than a definitive answer.

   -  If precise aromaticity information is required, consider constructing the RDKit molecule directly from a SMILES
      string or from an output file that encodes explicit bond orders.

From Pymatgen
=============

CHEMSMART molecules can be converted to and from Pymatgen format:

.. code:: python

   from chemsmart.io.molecules.structure import Molecule

   # Convert CHEMSMART Molecule to Pymatgen
   molecule = Molecule.from_filepath('input.xyz')
   pymatgen_mol = molecule.to_pymatgen()

.. note::

   For converting Pymatgen molecules to CHEMSMART, you can use the ASE Atoms adaptor as an intermediate format.

****************
 Best Practices
****************

Charge and Multiplicity
=======================

Always specify charge and multiplicity for:

-  XYZ files
-  SDF files
-  PDB files
-  CIF files
-  ASE database/trajectory files
-  PubChem queries
-  CCDC queries
-  ChemDraw files

.. code:: bash

   # Correct usage with charge and multiplicity
   chemsmart sub -s server gaussian -p project -f molecule.xyz -c -1 -m 2 opt

Structure Selection
===================

For multi-structure files, use ``-i`` to select a specific structure:

.. code:: bash

   # Use 1-based indexing
   chemsmart sub -s server gaussian -p project -f scan.log -i 15 sp

For Gaussian and ORCA, multi-structure selections (such as ``-i ':'`` or ``-i 1,2``) are submitted as scheduler array
jobs that select each structure directly from the input file.

For xTB and CREST, when submitting multiple selected structures from an NPZ or multi-frame XYZ file, CHEMSMART writes a
separate XYZ input for each job. Keep the generated ``chemsmart_inputs_*`` directory accessible to the compute nodes
until all submitted jobs finish. For multi-structure submission from other file formats with xTB or CREST, first convert
the structures to a multi-frame XYZ file.

.. warning::

   CHEMSMART uses **1-based indexing** to match most molecular visualization software, unlike Python's 0-based indexing.

File Format Auto-Detection
==========================

CHEMSMART automatically detects file formats based on extensions:

-  ``.xyz`` → XYZ format
-  ``.sdf`` → SDF format
-  ``.pdb`` → PDB format
-  ``.cif`` → CIF (Crystallographic Information File) format
-  ``.com``, ``.gjf`` → Gaussian input
-  ``.log`` → Gaussian output
-  ``.inp`` → ORCA input
-  ``.out`` → Gaussian/ORCA/xTB output (auto-detected by reading file header)
-  ``.cdx``, ``.cdxml`` → ChemDraw format
-  ``.db`` → CHEMSMART/ASE database (auto-detected by validating the database schema)
-  ``.traj`` → ASE trajectory

.. note::

   For ``.out`` files, CHEMSMART automatically detects whether the file is from Gaussian, ORCA, or xTB by examining the
   file header. If detection fails, an error will be raised indicating the unsupported format. For xTB, the ``.out``
   file is resolved to its parent calculation directory so that the associated output files can be read.

For unsupported extensions, CHEMSMART first tries Open Babel (preferred for molecular formats such as ``.mol2``,
``.smi``, ``.cml``, ``.mol``). If Open Babel cannot read the file, CHEMSMART falls back to ASE. Periodic / ASE-specific
extensions (``.traj``, ``.cif``, ``.cfg``, ``.db``, VASP/POSCAR, ``.gen``, ``.castep``, ``.xsf``, ``.extxyz``, …) skip
Open Babel and go straight to ASE, because Open Babel either cannot read them or silently drops cell / PBC information.

Directory batch conversion (``--directory`` + ``--filetype``) still uses a fixed whitelist (``log``, ``com``, ``gjf``,
``out``, ``inp``, ``xyz``, ``sdf``, ``pdb``, ``cdxml``, ``cdx``). Formats such as ``.mol2`` / ``.smi`` are available via
single-file convert (``-i`` / ``-o``) only. See :doc:`convert-cli-options` for convert CLI options and output formats.

.. note::

   **Open Babel read limits:** the Open Babel → ``Molecule`` path round-trips geometry through XYZ, so bond orders,
   residue metadata, and atom typing are **not** preserved. Non-zero formal charge and spin multiplicity are taken from
   Open Babel when available; neutral charge is left as ``None``. Zero-dimensional inputs (e.g. SMILES) are expanded
   with Open Babel ``make3D()`` — coordinates are a force-field guess, not experimental geometry. If ``make3D`` fails,
   CHEMSMART logs a warning and may still return a molecule with incomplete 3D coordinates.

**********
 See Also
**********

-  :doc:`gaussian-cli-options`
-  :doc:`orca-cli-options`
-  :doc:`xtb-cli-options`
-  :doc:`crest-cli-options`
-  :doc:`pymol-cli-options`
-  :doc:`convert-cli-options`
-  :doc:`database-workflow`
-  :doc:`cli-overview`

For more technical details on the implementation, see the CHEMSMART preprint: https://arxiv.org/abs/2508.20042
