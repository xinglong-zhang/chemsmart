#####################
 Database Management
#####################

CHEMSMART provides a unified database subsystem for managing, querying, and reusing quantum chemistry calculation data.
The ``chemsmart run database`` command group converts heterogeneous computational output files and calculation folders
into a structured, identity-aware, and queryable database for downstream analysis, machine learning, and CHEMSMART
workflow automation.

************
 Motivation
************

Computational chemistry projects typically generate hundreds to thousands of output files spread across different
directories, programs, and levels of theory. Without a unified data model, it can be difficult to manage, compare,
query, and report these results in a consistent and reproducible way.

The CHEMSMART database module addresses this challenge by converting fragmented calculation outputs into normalized,
reusable database records. It is designed to:

-  parse computational output files into schema-driven records;
-  separate molecular identity from calculation context;
-  deduplicate chemical species and 3D conformers across calculations;
-  store everything in a portable, single-file CHEMSMART database (``.db``);
-  provide CLI tools for inspecting, querying, filtering, and exporting data;
-  enable stored records and structures to be reused directly in downstream CHEMSMART workflows.

Together, these features allow computational results to be treated not as isolated output files, but as structured,
traceable, and reusable scientific data.

************
 Data Model
************

The CHEMSMART database separates calculation data into three core entities: ``record``, ``molecule``, and ``structure``.
These entities represent *what was computed*, *what chemical species was studied*, and *which 3D geometry was used*.

.. list-table::
   :header-rows: 1
   :widths: 18 32 50

   -  -  Object
      -  Represents
      -  Description

   -  -  ``record``
      -  One calculation
      -  Identified by ``record_id``. Stores the calculation context, parsed results, runtime information, and
         provenance for one calculation.

   -  -  ``molecule``
      -  One chemical species
      -  Identified by ``molecule_id``. Stores connectivity-level molecular identity, such as formula, SMILES, InChI,
         composition, and basic molecular descriptors.

   -  -  ``structure``
      -  One 3D geometry
      -  Identified by ``structure_id``. Stores geometry-level information, including coordinates, charge, multiplicity,
         and simple geometric descriptors.

This organization allows CHEMSMART to recognize when the same molecule or conformer appears in multiple calculations,
while preserving calculation-specific information needed for analysis and reproducibility.

Identifiers
===========

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   -  -  Identifier
      -  CLI option
      -  Notes

   -  -  ``record_id``
      -  ``--rid``
      -  Hash-derived identifier for a calculation record. Prefixes of at least 12 characters are accepted.

   -  -  ``record_index``
      -  ``--ri``
      -  1-based index assigned in insertion order. Useful for quick interactive inspection.

   -  -  ``molecule_id``
      -  ``--mid``
      -  InChIKey-derived identifier for a molecular identity. Prefixes of at least 16 characters are accepted.

   -  -  ``structure_id``
      -  ``--sid``
      -  Hash-derived identifier based on geometry, charge, and multiplicity. Prefixes of at least 12 characters are
         accepted.

.. note::

   Partial IDs are resolved automatically. If a prefix uniquely matches one entry, the command proceeds; otherwise an
   explicit error is raised with the matching candidates.

**********
 Workflow
**********

A typical CHEMSMART database workflow is:

#. **Assemble** output files from a project directory into a single ``.db`` file using ``chemsmart run database
   assemble`` (see :doc:`database-assemble`).
#. **Query** database entries, with or without structured filters, using ``chemsmart run database query`` (see
   :doc:`database-query`).
#. **Inspect** selected entries in detail using ``chemsmart run database inspect`` (see :doc:`database-inspect`).
#. **Export** selected content as JSON, CSV, XYZ, or extended XYZ (with per-atom forces) for downstream analysis using
   ``chemsmart run database export`` (see :doc:`database-export`).
#. **Reuse** database entries in downstream CHEMSMART workflows (see :doc:`database-workflow`).

*****************
 Command Summary
*****************

.. list-table::
   :header-rows: 1
   :widths: 20 80

   -  -  Subcommand
      -  Purpose
   -  -  ``assemble``
      -  Parse computational chemistry output files and build a CHEMSMART database.
   -  -  ``inspect``
      -  Print detailed information for databases, records, molecules, and structures.
   -  -  ``query``
      -  Filter records, molecules, or structures using a structured query expression.
   -  -  ``export``
      -  Export the database or selected entries to JSON, CSV, XYZ, or extended XYZ.

*************
 Usage Notes
*************

-  **Supported programs.** Gaussian and ORCA output files and xTB calculation folders are currently parsed.
   Files/folders from other programs are skipped during ``assemble``. Note that xTB results are organized as calculation
   folders rather than single output files.

-  **Idempotent assembly.** Re-running ``assemble`` on the same directory will not duplicate records. Entries with the
   same ``record_id`` are replaced, and the number of replaced duplicates is reported.

-  **Custom basis metadata.** For Gaussian Gen/GenECP output, ``custom_basis`` stores the printed orbital functions in
   ``heavy_elements_basis_functions`` and any effective core potentials in ``heavy_elements_ecp_functions``.
   ``heavy_elements_basis`` is the basis set name, read together with ``heavy_elements``: one name when all heavy
   elements use the same basis set (e.g. ``def2-tzvp``), or one name per element in the order of ``heavy_elements`` when
   they differ (e.g. ``6-311g, 6-31g`` for ``Cl, Br``). It is null when any element is unidentified.
   ``heavy_elements_basis_by_element`` gives each element's name (null when unidentified). The names do not affect
   ``record_id``, so re-assembling an output keeps the record ID it had before these fields were added.

-  **Basis set names from printed functions.** Gaussian prints a heavy element's basis functions (with ``#p``), not the
   name of the basis set. CHEMSMART works the name out by comparing the functions with the Basis Set Exchange library,
   and only uses a name when the ECP (or the lack of one) also matches. Matches on the orbital functions alone are in
   ``heavy_elements_basis_candidates``. When several basis sets have identical functions, the shortest name is used,
   e.g. ``def2-tzvp`` rather than ``def2-tzvpd``. The first lookup for an element takes a few seconds and is then
   cached. Gaussian input is built from one heavy-element basis set name, so preparing input from an output whose heavy
   elements use different basis sets needs a ``gen_genecp_file`` with the per-element basis sets and ECPs.

-  **Database validation.** Every database operation first verifies that the input is a valid CHEMSMART database with
   the expected schema. Foreign ``.db`` files are rejected with a clear error.

-  **Portability.** A CHEMSMART database is stored as a single portable ``.db`` file. It can be copied between machines
   and shared alongside the source outputs for reproducibility, since each record carries provenance metadata.

***********************
 Important Assumptions
***********************

-  Molecular identity depends on the connectivity information that can be inferred from the parsed output. For unusual
   bonding situations, organometallic complexes, ion pairs, or transition states, users should inspect the assigned
   molecule and structure identifiers carefully.

-  Structure identity is geometry-based and includes charge and multiplicity. The same Cartesian geometry with different
   charge or spin state is treated as a different structure.

-  Structures of the same molecule, charge and multiplicity whose atoms all overlay within 0.001 Å are the same
   structure, in any orientation and atom order. They share the ``structure_id`` and the stored coordinates of the first
   one assembled, while each calculation keeps its own energy and forces. Forces, vibrational modes, dipole moments and
   atomic charges are rotated and reordered to match the stored coordinates. The ID of such near-duplicates can
   therefore depend on the order of assembly. A calculation that differs from a stored one only in this way replaces it.

-  Databases assembled with version 3.6.12 or earlier use other structure and record IDs. They are refused with a
   message to assemble the output files again into a new database.

-  Molecular descriptors such as ``is_aromatic``, ``is_multicomponent``, ``smiles``, and ``inchi`` are derived from 3D
   geometry using RDKit heuristics, not from first-principles electronic structure. Bond orders are inferred from
   interatomic distances, which may give incorrect results for unusual bonding, metal-ligand interactions, or strained
   systems. These tags should be treated as approximate.
