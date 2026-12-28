########################
 Configuration Overview
########################

After installation, users can further configure their own *User Settings*, *Server Settings*, and *Project Settings* by
modifying the **YAML** files in the ``~/.chemsmart/`` folder.

.. _where-program-settings-live:

*******************************************
 Where Program-Related Settings Are Placed
*******************************************

Each of the three kinds of settings answers a different question, and a setting belongs in the file that matches **when
and where CHEMSMART uses it**:

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   -  -  File
      -  Used
      -  Contains

   -  -  ``~/.chemsmart/usersettings.yaml``
      -  In the ``chemsmart`` process itself, on the machine where you run ``chemsmart``
      -  Settings about you and this machine: account number, email, and environment variables needed by Python
         libraries that CHEMSMART imports directly (``CCDC``).

   -  -  ``~/.chemsmart/server/*.yaml``
      -  In the generated submission script, on the compute node when the job starts
      -  How to run each program **as a job** on a given cluster: scheduler resources, and per program its
         ``EXEFOLDER``, ``CONDA_ENV``, ``MODULES``, ``SCRIPTS`` and ``ENVARS``.

   -  -  ``~/.chemsmart/<program>/*.yaml``
      -  When the job's input file is written
      -  What to calculate: functionals, basis sets and other calculation parameters per project.

In general:

-  A program that CHEMSMART **launches as a job** (Gaussian, ORCA, PySCF, xTB, CREST, NCIPLOT) gets a section in each
   server file. Its ``ENVARS``, ``MODULES`` and ``CONDA_ENV`` are written into the submission script by
   ``chemsmart.settings.executable`` and only take effect when the job runs. Because these differ between clusters and
   schedulers, they are repeated in every server file.

-  A library that CHEMSMART **imports into its own process** has no job, no submission script and possibly no server at
   all (for example, when called from Python). Its environment must exist in the ``chemsmart`` process before it is
   imported, so it belongs in ``usersettings.yaml``, which is read by every ``chemsmart`` command and is kept per
   machine.

-  Calculation choices that do not depend on the cluster belong in the project settings.

**Example: CCDC.** Retrieving a molecule by CCDC deposition number (``-CC/--ccdc`` or ``Molecule.from_ccdc()``) runs
inside the ``chemsmart`` process while it builds the input molecule, before any job or submission script exists.
``configure_csd_environment()`` in ``chemsmart.io.molecules.ccdc`` exports the ``CCDC`` mapping into that same process
just before ``import ccdc``. Variables placed in a server file's ``ENVARS`` would be exported only in the submission
script, after the molecule has already been retrieved (or retrieval has failed), and would not exist for Python callers
that use no server. The CSD installation also belongs to the machine rather than the scheduler, so one ``CCDC`` mapping
in ``usersettings.yaml`` replaces identical copies in every server file. See :doc:`configuration-user-settings` for the
``CCDC`` mapping.

When adding support for a new program, decide its place by the same test: if it runs as a job, add a section to the
server templates; if CHEMSMART imports it to prepare inputs or read results, put its settings in ``usersettings.yaml``.

************
 Next Steps
************

For specific settings, see the detailed tutorials:

-  :doc:`configuration-user-settings`
-  :doc:`configuration-server-settings`
-  :doc:`configuration-project-settings`
