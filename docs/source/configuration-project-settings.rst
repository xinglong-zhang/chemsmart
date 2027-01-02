##################
 Project Settings
##################

Configure project-specific settings for Gaussian, ORCA, xTB, and CREST calculations.

***************************
 Updating Project Settings
***************************

Newer versions of CHEMSMART may support more programs and more settings. These commands add them to ``~/.chemsmart``:

.. code:: bash

   # add missing program folders
   chemsmart update programs

   # add missing project files; the commands below do this too
   chemsmart update projects

   # also rename older sections in existing files, leaving out read-only files
   chemsmart update projects --with-existing

   # the same for read-only files, leaving out the other existing files
   chemsmart update projects --with-read-only

   # the same for all existing files
   chemsmart update projects --with-existing --with-read-only

To also add missing settings as comments to the files that are updated, add ``--add-settings``:

.. code:: bash

   # existing files, leaving out read-only files
   chemsmart update projects --with-existing --add-settings

   # read-only files, leaving out the other existing files
   chemsmart update projects --with-read-only --add-settings

   # all existing files
   chemsmart update projects --with-existing --with-read-only --add-settings

``chemsmart update programs`` copies the folders of programs that you do not have yet, such as ``~/.chemsmart/pyscf/``.
Folders that you have are left as they are.

Running ``chemsmart config`` (or ``make configure``) adds missing program folders and project files automatically, and
also copies the ``server`` folder and ``usersettings.yaml`` from the templates when they are missing from
``~/.chemsmart``.

Add Missing Project Files
=========================

.. code:: bash

   chemsmart update projects

This copies the project templates that are missing from the program folders you have. Existing project files are not
changed, so it is safe to run while calculations are queued.

Also Update Existing Project Files
==================================

.. code:: bash

   chemsmart update projects --with-existing

This adds missing project files as above, and also updates the existing ones, ``~/.chemsmart/<program>/*.yaml``, leaving
out read-only files. Only section names are changed: ``gas`` is renamed to ``opt`` and ``solv`` to ``sp`` (see
:ref:`older-section-names`). Your settings stay the same, and nothing is added to your files.

.. warning::

   Calculations read their project file when they start, not when they are submitted. Protect the project files that
   queued calculations use, as described below, or update when none are queued.

Add Missing Settings as Comments
================================

Project settings are yours to control, so settings that your files lack are added only if you ask for them:

.. code:: bash

   chemsmart update projects --with-existing --add-settings

Each file is compared with the bundled template of the same name, or else with the ``test.yaml`` of that program.
Settings and whole sections that the file lacks are added **as comments**, so they do not change your calculations:

.. code:: yaml

   opt:
     functional: pbe1pbe
     basis: def2svp
     # Optional settings from the template; uncomment and edit if needed:
     # solvent_model: smd
     # solvent_id: dichloroethane

Uncomment and edit those you need; the values shown are only examples from the template. Settings that you have
commented out, and sections set to ``Null``, are left alone. Running the command again adds nothing twice.

``--add-settings`` needs ``--with-existing``, ``--with-read-only`` or both, which select the files. The default is
``--no-add-settings``.

Protect Project Files
=====================

``--with-existing`` leaves out read-only files and reports them as not updated. To protect a project file, or to make it
editable again, run:

.. code:: bash

   chmod a-w ~/.chemsmart/gaussian/project.yaml   # protect
   chmod u+w ~/.chemsmart/gaussian/project.yaml   # make editable again

To update the read-only files, use ``--with-read-only``:

.. code:: bash

   chemsmart update projects --with-read-only

They stay read-only afterwards. Symbolic links, and read-only files that belong to another user, are never updated.

.. warning::

   Before using ``--with-read-only``, check that no queued job uses these files.

Each option adds one group of files, and missing project files are always added. Give both options to update all
existing files:

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   -  -  Options
      -  Missing files
      -  Existing, editable
      -  Existing, read-only

   -  -  none
      -  added
      -  not changed
      -  not changed

   -  -  ``--with-existing``
      -  added
      -  updated
      -  skipped

   -  -  ``--with-read-only``
      -  added
      -  not changed
      -  updated

   -  -  ``--with-existing --with-read-only``
      -  added
      -  updated
      -  updated

***************************
 Gaussian Project Settings
***************************

The ``~/.chemsmart/gaussian/`` directory contains project settings files specifying DFT functionals, basis sets, and
other calculation parameters. This folder is created automatically when configuring CHEMSMART. Users can access and
freely modify the contents in this folder without affecting the CHEMSMART codes.

Job Type Settings
=================

Project settings are organized by job type, allowing you to specify different computational methods for different phases
of your calculations:

-  ``opt``: Used for all jobs other than single points and TD-DFT, such as geometry optimization, ``modred``, ``scan``,
   transition state searches and IRC.
-  ``sp``: Used for single point energy calculations.
-  ``td``: Used for TD-DFT (time-dependent DFT) calculations for excited states and UV-Vis spectra.

Each section can set a solvent with ``solvent_model`` and ``solvent_id``; without them, its jobs run in the gas phase.
If ``opt: Null`` is set, all job types use the ``sp`` settings; if ``sp: Null`` is set, they all use the ``opt``
settings. Jobs with a section of their own, such as ``td``, keep it.

.. note::

   Before v3.7, these sections were called ``gas`` and ``solv``, as shown in the earlier video tutorials. Files with the
   old names still work; see :ref:`older-section-names`.

Default Settings
================

CHEMSMART has built-in default values for the job settings keys, such as ``chk``, ``freq``, ``title``, ``dieze_tag``,
``solvent_model``, ``solvent_id`` and ``additional_route_parameters``. Every key can be customised in your own project
file (e.g. ``~/.chemsmart/gaussian/project.yaml``) under ``opt``, ``sp`` or ``td``; a value set there overrides the
default for that project only:

.. code:: yaml

   opt:
     functional: m062x
     basis: def2svp
     freq: False          # overrides the default "freq: True"
     title: My project    # overrides the default title
   sp:
     functional: m062x
     basis: def2tzvp
     solvent_model: smd
     solvent_id: toluene

An unknown key (for example a misspelt one) is rejected with an error naming it.

Changing the Defaults of Every Project (defaults.yaml)
------------------------------------------------------

To change the defaults of every project of a program at once, add an optional ``defaults.yaml`` to its project folder,
``~/.chemsmart/<program>/``, where ``<program>`` is ``gaussian``, ``orca`` or ``pyscf``. ``chemsmart config`` does not
create this file; without it, the built-in defaults are used.

Example files that list the job settings keys with their default values are in the CHEMSMART repository:

-  Gaussian: `tests/data/GaussianTests/project_yaml/defaults.yaml
   <https://github.com/xinglong-zhang/chemsmart/blob/main/tests/data/GaussianTests/project_yaml/defaults.yaml>`__
-  ORCA: `tests/data/ORCATests/project_yaml/defaults.yaml
   <https://github.com/xinglong-zhang/chemsmart/blob/main/tests/data/ORCATests/project_yaml/defaults.yaml>`__

To use them, run the following from the root of your CHEMSMART clone (``-n`` keeps a ``defaults.yaml`` you already
have):

.. code:: bash

   cp -n tests/data/GaussianTests/project_yaml/defaults.yaml ~/.chemsmart/gaussian/
   cp -n tests/data/ORCATests/project_yaml/defaults.yaml ~/.chemsmart/orca/

Then edit the copy. You may also write the file yourself and list only the keys to change; the keys left out keep their
built-in defaults. The keys are written directly, without ``opt``, ``sp`` or ``td`` sections, and each key only once:

.. code:: yaml

   # ~/.chemsmart/gaussian/defaults.yaml
   dieze_tag: p              # write "#p" in the route
   title: My calculations

A value is taken from the first of these places that sets it:

#. the command-line option, if there is one;
#. the ``opt``, ``sp`` or ``td`` section of the project file;
#. ``defaults.yaml`` in the same folder as the project file;
#. the built-in defaults.

.. note::

   -  The example Gaussian file sets ``dieze_tag: p``, so copying it changes the route from ``#`` to ``#p`` for projects
      that set no ``dieze_tag`` themselves. Remove that line if you do not want this.
   -  ``defaults.yaml`` is not a project itself, so ``-p defaults`` is rejected.
   -  xTB and CREST do not read ``defaults.yaml``.

Example 1: Basic Multi-Phase Settings
=====================================

This example (``~/.chemsmart/gaussian/test.yaml``) demonstrates how to configure different settings for optimizations,
single points, and TD-DFT calculations:

.. code:: yaml

   opt:
     ab_initio: Null
     functional: m062x
     basis: def2svp
     semiempirical: Null
     solvent_model: smd
     solvent_id: dichloroethane
   sp:
     functional: m062x
     basis: def2tzvp
     freq: False
     solvent_model: smd
     solvent_id: dichloroethane
   td:
     functional: cam-b3lyp
     basis: genecp
     heavy_elements: ['I']
     heavy_elements_basis: def2-SVPD
     light_elements_basis: def2SVP
     freq: False

In this configuration:

-  **Optimizations** (``opt``) use M062X/def2-SVP with SMD(dichloroethane) implicit solvation

-  **Single points** (``sp``) use M062X/def2-TZVP with higher basis set for better energies

-  **TD-DFT** calculations use CAM-B3LYP with mixed basis sets for systems containing iodine where ``I`` element takes
   def2-SVPD basis set whereas all other elements take def2-SVP basis set. Since iodine (Z=53) has atomic number > 36,
   the ``genecp`` keyword will be used in the Gaussian input file.

Example 2: Mixed Element Basis Sets
===================================

For systems with transition metals or heavy elements (or in fact any system), you can specify different basis sets for
different elements, as seen in example project settings file in ``~/.chemsmart/gaussian/test2.yaml``:

.. code:: yaml

   opt:
     functional: b3lyp
     basis: genecp
     additional_route_parameters: empiricaldispersion=gd3bj
     heavy_elements: ['Pd', 'Ag', 'Br', 'Cu', 'Mn']
     heavy_elements_basis: def2-TZVPPD
     light_elements_basis: def2-SVP
   sp:
     functional: b3lyp
     freq: False
     basis: def2qzvp
     additional_route_parameters: empiricaldispersion=gd3bj
     solvent_model: smd
     solvent_id: TetraHydroFuran

This configuration:

-  Uses B3LYP-D3(BJ) functional with Grimme's D3 dispersion correction
-  Assigns def2-TZVPPD basis to heavy elements (Pd, Ag, Br, Cu, Mn); if such elements do not occur in the molecule, it
   will be simply ignored.
-  Assigns def2-SVP basis to all other light elements (H, C, N, O, etc.)
-  Single point calculations use uniform def2-QZVP basis set for all atoms for high accuracy

.. note::

   **Automatic GEN/GENECP Selection**: CHEMSMART automatically determines whether to use ``gen`` or ``genecp`` keywords
   in the Gaussian input file based on the elements present in your molecule:

   -  If no heavy elements from the ``heavy_elements`` list are present, the ``light_elements_basis`` is used
   -  If all heavy elements have atomic number ≤ 36 (up to Kr), the ``gen`` keyword is used
   -  If any heavy element has atomic number > 36 (Rb and beyond), the ``genecp`` keyword is used

   For example, with ``heavy_elements: ['Pd', 'Ag', 'Br']``:

   -  A molecule containing only Br (Z=35) will use ``gen``
   -  A molecule containing Pd (Z=46) or Ag (Z=47) will use ``genecp``
   -  A molecule with no heavy elements will use ``light_elements_basis`` directly

   This ensures that effective core potentials (ECPs) are only applied when needed for heavier elements.

Example 3: Custom Solvent Parameters
====================================

For non-standard solvents, you can define custom solvent parameters (``~/.chemsmart/gaussian/test3.yaml``):

.. code:: yaml

   opt:
     functional: mn15
     basis: genecp
     heavy_elements: ['Rh','Ag','Br','Cu', 'Pd']
     heavy_elements_basis: def2tzvpd
     light_elements_basis: def2svp
   sp:
     functional: mn15
     basis: def2qzvp
     freq: False
     solvent_model: smd
     solvent_id: generic
     custom_solvent : |
       solventname=1,1,1,3,3,3-hexafluoropropan-2-ol
       eps=16.7
       epsinf=1.625625 !(not really needed for gs properties)
       HBondAcidity=0.77
       HBondBasicity=0.10
       SurfaceTensionAtInterface=23.23
       CarbonAromaticity=0.0
       ElectronegativeHalogenicity=0.60

This example shows how to:

-  Define custom solvent properties (dielectric constant, H-bonding parameters, etc.)
-  Use MN15 functional with mixed basis sets for transition metal systems
-  Set ``solvent_id: generic`` and provide detailed parameters via ``custom_solvent``

Special Settings
================

To use one level of theory for all calculations, write its settings once and set the other section to ``Null``. With
``sp: Null``, all jobs use the ``opt`` settings:

.. code:: yaml

   opt:
     functional: m062x
     basis: def2svp
     solvent_model: smd
     solvent_id: toluene
   sp: Null

With ``opt: Null``, all jobs use the ``sp`` settings:

.. code:: yaml

   opt: Null
   sp:
     functional: m062x
     basis: def2svp
     solvent_model: smd
     solvent_id: toluene

CHEMSMART logs which section is used. All its settings are shared, including the solvent and ``freq``: with ``freq:
False``, optimizations and transition state searches also run without frequencies. Jobs with a section of their own,
such as ``td``, keep it.

``sp: Null`` must be written out: a project with ``opt`` settings but no ``sp`` section is rejected with an error.

Other project settings can also be specified, for example, if one requires ``#p`` dieze tag for Gaussian input, then in
the project settings, one can add

.. code:: yaml

   opt:
     dieze_tag: p
     functional: M062X
     basis: def2svp

to specify it and allow automatically inclusion of it in input file writing.

.. note::

   If ``freq: False`` is not set, frequency calculations are performed by default for all geometry optimization jobs.

***********************
 ORCA Project Settings
***********************

The ``~/.chemsmart/orca/`` directory contains ORCA project settings files.

Job Type Settings
=================

Similar to Gaussian, ORCA project settings support multiple job types:

-  ``opt``: Used for geometry optimization, transition state searches and all other jobs except single points.
-  ``sp``: Used for single point energy calculations, often with higher-level methods.

As for Gaussian, the built-in defaults of the ORCA job settings keys (e.g. ``freq``, ``numfreq``, ``defgrid``,
``scf_maxiter``, ``aux_basis``) can be customised in your own ORCA project file under ``opt`` or ``sp``, or for every
ORCA project in an optional ``~/.chemsmart/orca/defaults.yaml`` (see `Changing the Defaults of Every Project
(defaults.yaml)`_ above).

Example: DFT Optimization with High-Level Single Points
=======================================================

This example (``~/.chemsmart/orca/test.yaml``) demonstrates a common workflow: geometry optimization with DFT followed
by high-accuracy single point calculations using coupled cluster methods:

.. code:: yaml

   opt:
     functional: M062X
     basis: def2-SVP
   sp:
     ab_initio: DLPNO-CCSD(T)
     functional: Null
     basis: Extrapolate(2/3,cc)
     aux_basis: AutoAux
     defgrid: DEFGRID3
     freq: False
     scf_tol: TightSCF
     scf_algorithm: KDIIS
     scf_maxiter: 500
     mdci_cutoff: Normal
     mdci_density: None
     dipole: False
     solvent_model: SMD
     solvent_id: "toluene"

This configuration:

-  **Optimization** (``opt``): Performs geometry optimizations using M062X/def2-SVP DFT method

-  **Single point** (``sp``): Performs high-accuracy single point energies with DLPNO-CCSD(T) using:

   -  Complete basis set (CBS) extrapolation from cc-pVDZ and cc-pVTZ (``Extrapolate(2/3,cc)``)
   -  Automatic auxiliary basis set selection (``AutoAux``)
   -  Tight SCF convergence with KDIIS algorithm
   -  SMD implicit solvation model with toluene as solvent
   -  MDCI (Modified Davidson Configuration Interaction) cutoff parameters

This workflow is efficient for obtaining highly accurate energies on DFT-optimized geometries, commonly used for
thermochemistry and reaction energetics. One can simply use Gaussian .log file as input for CHEMSMART to automatically
create ORCA single-point .inp file in a single command (see later examples).

Key ORCA-Specific Parameters
============================

-  ``ab_initio``: Specifies post-HF methods (e.g., DLPNO-CCSD(T), CCSD, MP2)
-  ``functional``: DFT functional (set to ``Null`` when using pure ab initio methods)
-  ``basis``: Basis set specification, supports extrapolation schemes
-  ``aux_basis``: Auxiliary basis for RI approximations (``AutoAux`` for automatic selection)
-  ``defgrid``: Integration grid quality (DEFGRID1-3)
-  ``scf_tol``: SCF convergence threshold (``TightSCF``, ``VeryTightSCF``)
-  ``scf_algorithm``: SCF convergence algorithm (``KDIIS``, ``SOSCF``)
-  ``mdci_cutoff``: MDCI method cutoff settings (``Loose``, ``Normal``, ``Tight``)
-  ``mdci_density``: Density treatment in MDCI (must be the string ``"None"``, not YAML null value)

Example: Custom Solvent Parameters for ORCA
===========================================

For non-standard solvents in ORCA, custom solvent parameters are written directly into the model's solvent block. Unlike
Gaussian (where ``custom_solvent`` is appended after the molecular coordinates), ORCA reads these parameters from the
appropriate block (``%cpcm`` or ``%cosmors``).

Supported solvent models and their corresponding ORCA blocks:

.. list-table::
   :header-rows: 1
   :widths: 15 30 55

   -  -  Model
      -  Route keyword
      -  Block written

   -  -  ``cpcm``
      -  ``CPCM(solvent)`` or bare ``CPCM``
      -  ``%cpcm … end``

   -  -  ``cpcmc``
      -  ``CPCMC(solvent)`` or bare ``CPCMC``
      -  ``%cpcm … end`` (CPCM with COSMO epsilon function; replaces legacy COSMO removed in ORCA 4.0)

   -  -  ``smd``
      -  ``SMD(solvent)`` or bare ``SMD``
      -  ``%cpcm … end`` only if ``custom_solvent`` / ``-so`` options present

   -  -  ``cosmors``
      -  ``COSMORS(solvent)`` or bare ``COSMORS``
      -  ``%cosmors … end``

**CPCM with custom dielectric** (``~/.chemsmart/orca/custom.yaml``):

.. code:: yaml

   opt:
     functional: m062x
     basis: def2-svp
     defgrid: DEFGRID3
   sp:
     functional: m062x
     basis: def2-tzvp
     defgrid: DEFGRID3
     freq: False
     solvent_model: cpcm
     custom_solvent : |
       Epsilon 16.7
       Refrac 1.275

This produces the following ORCA input for the ``sp`` job type:

.. code:: text

   ! CPCM M062X def2-tzvp DEFGRID3 ...
   %cpcm
     Epsilon 16.7
     Refrac 1.275
   end

**CPCMC with custom dielectric** (CPCM + COSMO epsilon; use instead of legacy COSMO):

.. code:: yaml

   sp:
     functional: m062x
     basis: def2-tzvp
     solvent_model: cpcmc
     custom_solvent : |
       Epsilon 16.7
       Refrac 1.275

This produces:

.. code:: text

   ! CPCMC M062X def2-tzvp ...
   %cpcm
     Epsilon 16.7
     Refrac 1.275
   end

**openCOSMO-RS with named solvent and full parameter block:**

.. code:: yaml

   sp:
     functional: m062x
     basis: def2-tzvp
     solvent_model: cosmors
     solvent_id: water
     custom_solvent : |
       aeff              5.925
       lnalpha           0.202
       lnchb             0.166
       chbt              1.50
       sigmahb           9.61e-3
       rav               0.50
       fcorr             2.40
       ravcorr           1.00
       astd              41.624
       zcoord            10.0
       dgsolv_eta       -4.4480
       dgsolv_omegaring  0.2630
       temp              298.15
       dftfunc           "BP86"
       dftbas            "def2-TZVPD"
       solventfilename   "water"
       orbs_vac          false

This produces:

.. code:: text

   ! COSMORS(water) M062X def2-tzvp ...
   %cosmors
     aeff              5.925
     lnalpha           0.202
     lnchb             0.166
     chbt              1.50
     sigmahb           9.61e-3
     rav               0.50
     fcorr             2.40
     ravcorr           1.00
     astd              41.624
     zcoord            10.0
     dgsolv_eta       -4.4480
     dgsolv_omegaring  0.2630
     temp              298.15
     dftfunc           "BP86"
     dftbas            "def2-TZVPD"
     solventfilename   "water"
     orbs_vac          false
   end

.. note::

   **ORCA 6.1 duplicate-keyword guard:** When ``solvent_id`` is set, ``COSMORS(solvent_id)`` already encodes the solvent
   in the route line. Writing ``solvent "name"`` inside the ``%cosmors`` block too would cause ORCA to raise an ``INPUT
   ERROR: DUPLICATED KEYWORD``. CHEMSMART automatically filters out any ``solvent "..."`` lines from the ``%cosmors``
   block when ``solvent_id`` is set.

   ``solventfilename "..."`` is a **different** keyword (it points to a ``.cosmorsxyz`` file) and is **never** filtered.

   If you want the solvent name to go into the ``%cosmors`` block only (omitting it from the route), leave
   ``solvent_id`` unset and add ``solvent "name"`` to ``custom_solvent`` — the route will then use bare ``COSMORS``
   without parentheses.

All other parameters listed in the ``custom_solvent`` block correspond directly to keywords in the ORCA ``%cosmors``
section. Any subset of these can be used — only the parameters you want to override from their defaults need to be
listed.

.. note::

   **Using a custom ``.cosmorsxyz`` file via ``-sf``:** If you have a custom solvent file (e.g.
   ``mysolvent.cosmorsxyz``), specify it via the ``-sf`` / ``--solventfilename`` CLI option instead of (or in addition
   to) the YAML ``custom_solvent`` block:

   .. code::

      chemsmart sub orca -p myproject -f molecule.xyz -c 0 -m 1 \
          -sm cosmors -si mysolvent -sf /path/to/mysolvent.cosmorsxyz sp

   The file is copied to the running directory (scratch or job folder) and ``solventfilename "mysolvent"`` is injected
   into the ``%cosmors`` block automatically. If scratch is enabled, CHEMSMART also detects ``solventfilename "..."``
   entries in the written input and copies the corresponding ``.cosmorsxyz`` file to scratch so ORCA can locate it.

**SMD with named solvent and extra parameters:**

.. code:: yaml

   sp:
     functional: m062x
     basis: def2-tzvp
     solvent_model: smd
     solvent_id: water
     custom_solvent : |
       Epsilon 78.36
       Refrac 1.33

This produces:

.. code:: text

   ! SMD(water) M062X def2-tzvp ...
   %cpcm
     Epsilon 78.36
     Refrac 1.33
   end

.. note::

   The ``custom_solvent`` block and ``-so``/``--solvent-options`` CLI parameters all appear together in a single solvent
   block, in that order: ``custom_solvent`` lines first, then any extra options from ``-so``.

   For SMD in ORCA 6.0, the model is activated by the ``SMD(solvent)`` route keyword alone — no ``SMD true`` /
   ``SMDsolvent`` lines are needed in the ``%cpcm`` block.

**********************
 xTB Project Settings
**********************

The ``~/.chemsmart/xtb/`` directory contains xTB project settings files. Supported job types are ``sp``, ``opt``, and
``hess``. For xTB optimization jobs, CHEMSMART follows the same convention as Gaussian: ``opt`` defaults to ``freq:
true``, which renders an xTB ``--ohess`` job unless ``freq: false`` is set explicitly. The ``xtb`` executable is used
for execution; install xTB so that it is available from the conda environment or ``PATH`` configured in the server YAML
``XTB`` section.

Example project file (``~/.chemsmart/xtb/test.yaml``):

.. code:: yaml

   sp:
     gfn_version: gfn2
     solvent_model: null
     solvent_id: null
     grad: false

   opt:
     gfn_version: gfn2
     optimization_level: vtight
     freq: true
     solvent_model: null
     solvent_id: null
     grad: false

   hess:
     gfn_version: gfn2
     solvent_model: null
     solvent_id: null
     grad: false

Common keys:

-  ``gfn_version``: ``gfn0``, ``gfn1``, ``gfn2``, or ``gfnff``
-  ``optimization_level``: used by ``opt`` (``crude`` … ``extreme``; packaged default is ``vtight``)
-  ``freq``: for ``opt`` jobs, ``true`` renders ``--ohess`` and ``false`` renders plain ``--opt``; default is ``true``
-  ``grad``: whether to pass ``--grad``
-  ``solvent_model`` / ``solvent_id``: implicit solvent; **both** must be set for solvent flags to be rendered
-  ``additional_flags``: optional extra CLI tokens appended to the xTB command

Solvent example:

.. code:: yaml

   opt:
     gfn_version: gfn2
     optimization_level: vtight
     freq: true
     solvent_model: alpb
     solvent_id: water
     grad: false

The packaged ``test`` project (``chemsmart/settings/templates/.chemsmart/xtb/test.yaml``), which ``chemsmart config``
copies to ``~/.chemsmart/xtb/test.yaml``, can be used as a starting point: copy it within ``~/.chemsmart/xtb/`` and
rename it for your project.

************************
 CREST Project Settings
************************

The ``~/.chemsmart/crest/`` directory contains CREST project settings files. Currently, the supported job type is
``conformers``. The ``crest`` executable is used for execution; install CREST (and typically ``xtb``) so that they are
available from the conda environment or ``PATH`` configured in the server YAML ``CREST`` section.

Example project file (``~/.chemsmart/crest/test.yaml``):

.. code:: yaml

   conformers:
     gfn_version: gfn2
     energy_window: 6.0
     optimization_level: vtight
     nci: false

Solvent example (``~/.chemsmart/crest/test2.yaml``):

.. code:: yaml

   conformers:
     gfn_version: gfn2
     energy_window: 6.0
     optimization_level: vtight
     solvent_model: gbsa
     solvent_id: water

Common keys:

-  ``gfn_version``: ``gfn1``, ``gfn2``, ``gfnff``, or ``gfn2//gfnff``
-  ``energy_window``: energy window for the conformer ensemble (kcal/mol)
-  ``optimization_level``: ANCOPT level (``crude`` … ``extreme``; packaged default is ``vtight``)
-  ``solvent_model`` / ``solvent_id``: implicit solvent (``gbsa`` or ``alpb``); both should be set together
-  ``nci``: enable non-covalent interaction search mode when ``true``
-  ``quick_mode``, ``rmsd_threshold``, ``energy_threshold``, and related MD/ensemble keys: optional CREST fine-tuning
   (see :doc:`crest-cli-options`)

The packaged ``test3`` project (``chemsmart/settings/templates/.chemsmart/crest/test3.yaml``), which ``chemsmart
config`` copies to ``~/.chemsmart/crest/test3.yaml``, can be used as a starting point: copy it within
``~/.chemsmart/crest/`` and rename it for your project.

.. _older-section-names:

****************************************
 Older Section Names (``gas``/``solv``)
****************************************

Before v3.7, the ``opt`` and ``sp`` sections of Gaussian, ORCA and PySCF project files were called ``gas`` and ``solv``.
The earlier video tutorials show these older names. They are still supported and give the same settings:

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Older name
      -  New name
      -  Used for

   -  -  ``gas``
      -  ``opt``
      -  All jobs other than single points, and TD-DFT or QM/MM jobs with a section of their own

   -  -  ``solv``
      -  ``sp``
      -  Single points

**New users should use** ``opt`` **and** ``sp``, as in the templates. The older names can be misleading, because jobs
configured under ``gas`` can also use a solvent model.

**Existing users do not need to change their project files.** For example, this older file:

.. code:: yaml

   gas:
     functional: m062x
     basis: def2svp
   solv:
     functional: m062x
     basis: def2tzvp
     freq: False
     solvent_model: smd
     solvent_id: toluene

gives the same settings as this new one:

.. code:: yaml

   opt:
     functional: m062x
     basis: def2svp
   sp:
     functional: m062x
     basis: def2tzvp
     freq: False
     solvent_model: smd
     solvent_id: toluene

Likewise, ``gas: Null`` means the same as ``opt: Null``, and ``solv: Null`` the same as ``sp: Null``.

To update an older file, rename ``gas:`` to ``opt:`` and ``solv:`` to ``sp:``; nothing else needs to change. ``chemsmart
update projects --with-existing`` does this for your project files, leaving out read-only ones.

.. note::

   -  A file must not contain both names of the same section, for example ``gas`` and ``opt``. CHEMSMART stops with an
      error, because it cannot tell which settings you want.
   -  Gaussian, ORCA and PySCF project files with ``opt`` and ``sp`` need CHEMSMART v3.7 or later. Before copying them
      to another computer or cluster, update CHEMSMART there.

*******************
 Scratch Directory
*******************

Set up a scratch directory path for Gaussian, ORCA, xTB, CREST, and NCIPLOT jobs. Scratch **mode** (on/off) is resolved
by ``JobRunner.from_job`` for CLI jobs; see :ref:`scratch-behavior` in :doc:`configuration-server-settings`.

.. code:: bash

   ln -s /path/to/scratch/ ~/scratch
