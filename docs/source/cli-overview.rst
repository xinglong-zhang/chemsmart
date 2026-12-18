#################################
 Command Line Interface Overview
#################################

CHEMSMART provides a comprehensive command-line interface for quantum chemistry calculations and molecular analysis.
This guide covers the fundamental CLI structure, execution modes, and common options.

*************************
 Basic Command Structure
*************************

CHEMSMART offers two main execution modes:

-  **Local execution**: Use ``chemsmart run`` to execute tasks on the current terminal.
-  **HPC submission**: Use ``chemsmart sub`` to submit jobs to high-performance computing clusters.

The basic command structure is:

.. code:: bash

   chemsmart run/sub [OPTIONS] <CMD> [CMD_OPTIONS] <SUBCMD> [SUBCMD_OPTIONS]

.. _file-and-folder-names:

***********************
 File and Folder Names
***********************

.. warning::

   Although CHEMSMART accepts spaces in file and folder names, they are **strongly discouraged**. Use names without
   spaces, e.g. ``my_molecule.xyz`` in ``~/projects/catalysis``, rather than ``my molecule.xyz`` in ``~/My
   Projects/Catalysis``; replace spaces with ``_`` or ``-``. **Many quantum chemistry programs, schedulers and HPC tools
   do not handle spaces**, every such path must be quoted on the command line, and shell lines you write yourself (for
   example in server ``ENVARS``) break if you forget. The rules below exist so that an existing name with spaces still
   works, not to recommend one.

This applies to every path CHEMSMART handles: input files passed with ``-f``, the folder you run or submit from, and
paths in configuration files.

-  **Quote paths with spaces on the command line**, as for any shell command:

   .. code:: bash

      chemsmart run gaussian -p test -f "my molecule.xyz" opt

   Without the quotes the shell passes ``my`` and ``molecule.xyz`` as two separate arguments.

-  **Job output names don't contain spaces.** For calculation jobs (``gaussian``, ``orca``, ``pyscf``, ``xtb``,
   ``crest``, ``nciplot``, ``mol``, ``grouper`` and ``sterimol``), the job label comes from the input file name with
   spaces and other special characters replaced by ``_``, so ``my molecule.xyz`` gives ``my_molecule_opt.com`` and
   ``my_molecule_opt.log``. Use ``-l`` / ``--label`` to choose a different name.

-  **Folders with spaces** work for both ``chemsmart run`` and ``chemsmart sub``. CHEMSMART quotes the folder and the
   program paths in every command and submission script it writes.

-  **Windows paths** can use ``\`` or ``/``; CHEMSMART converts them where a command needs it.

-  **Configuration files** have a few extra rules, for example for shell blocks and backslashes in YAML; see
   :ref:`config-paths`.

All files CHEMSMART writes (inputs, run scripts, logs and results) are UTF-8 encoded on every operating system. On
Windows, open them in an editor that reads UTF-8, which modern editors do by default.

*****************************
 Common Options for All Jobs
*****************************

Server and Resource Options
===========================

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   -  -  Option
      -  Type
      -  Description

   -  -  ``-s, --server``
      -  string
      -  Server name from ``~/.chemsmart/server/*.yaml`` (auto-detected if not specified)

   -  -  ``-n, --num-cores``
      -  int
      -  Number of cores per job

   -  -  ``-g, --num-gpus``
      -  int
      -  Number of GPUs per node (defaults to server configuration)

   -  -  ``-m, --mem-gb``
      -  int
      -  Memory allocation in gigabytes

.. note::

   The ``-s`` option takes the server name without the ``.yaml`` extension. The ``-n``, ``-g``, and ``-m`` options
   override the server defaults.

Execution Control Options
=========================

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   -  -  Option
      -  Type
      -  Description

   -  -  ``-S/-R, --skip-completed/--no-skip-completed``
      -  bool
      -  Skip or rerun completed jobs (default: skip)

   -  -  ``--fake/--no-fake``
      -  bool
      -  Enable simulation mode with fake job runners (default: disabled)

   -  -  ``--scratch/--no-scratch``
      -  bool or None
      -  Force scratch on (``--scratch``) or off (``--no-scratch``). Omit both (``None``) to use program YAML
         ``SCRATCH`` when set, otherwise the job-runner class default (see :doc:`configuration-server-settings`)

.. note::

   Use ``-R`` at the end of the command to rerun a completed job.

.. note::

   **CLI (``chemsmart run`` / ``chemsmart sub``)**

   When both ``--scratch`` and ``--no-scratch`` are omitted, scratch mode is decided in ``JobRunner.from_job`` before
   the typed runner is built:

   #. Explicit ``--scratch`` or ``--no-scratch`` wins.
   #. Else program ``SCRATCH`` in server YAML for executable-backed runners.
   #. Else the job-runner class default (``True`` for Gaussian/ORCA/NCIPLOT; ``False`` for xTB, CREST, PyMOL,
      thermochemistry, etc.).

   **Programmatic API (direct constructor)**

   If you construct a runner yourself with ``scratch=None``, server YAML is **not** read—you get the class ``SCRATCH``
   default only. That can differ from the CLI path when YAML would override the class default.

   Scratch **path** (when mode is on) is resolved separately from program ``ENVARS``, then ``SERVER.SCRATCH_DIR``, then
   user settings. See :ref:`scratch-behavior` in :doc:`configuration-server-settings`.

.. note::

   ``--fake`` automatically selects the program-matched fake runner based on the command group:

   -  ``chemsmart run --fake gaussian ...`` / ``chemsmart sub --fake gaussian ...`` uses the Gaussian fake runner.
   -  ``chemsmart run --fake orca ...`` / ``chemsmart sub --fake orca ...`` uses the ORCA fake runner.
   -  ``chemsmart run --fake xtb ...`` / ``chemsmart sub --fake xtb ...`` uses the xTB fake runner.
   -  ``chemsmart run --fake crest ...`` / ``chemsmart sub --fake crest ...`` uses the CREST fake runner.

   In these fake modes, executable-path checks for the corresponding real program are not required and the corresponding
   fake runner will be used without needing to specify its path.

Debugging and Logging Options
=============================

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   -  -  Option
      -  Type
      -  Description

   -  -  ``-d, --debug/--no-debug``
      -  bool
      -  Enable debug logging (default: disabled)

   -  -  ``--stream/--no-stream``
      -  bool
      -  Enable logging to stdout (default: enabled)

*****************************
 Submission-Specific Options
*****************************

These options are only available with ``chemsmart sub``:

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   -  -  Option
      -  Type
      -  Description

   -  -  ``-t, --time-hours``
      -  float
      -  Maximum job runtime in hours

   -  -  ``-q, --queue``
      -  string
      -  HPC queue name

   -  -  ``-v, --verbose/--no-verbose``
      -  bool
      -  Enable verbose output and debug logging (default: disabled)

   -  -  ``--test/--no-test``
      -  bool
      -  Generate scripts without submitting (default: disabled)

   -  -  ``--print-command/--no-print-command``
      -  bool
      -  Print the generated command (default: disabled)

********************
 Available Commands
********************

-  ``gaussian``: Run or submit Gaussian jobs
-  ``orca``: Run or submit ORCA jobs
-  ``xtb``: Run or submit xTB jobs
-  ``crest``: Run or submit CREST conformational search jobs
-  ``mol``: Run PyMOL visualization and analysis jobs
-  ``thermochemistry``: Run thermochemistry analysis jobs
-  ``grouper``: Run structure grouping jobs
-  ``convert``: Convert molecular structure files between formats
-  ``sterimol``: Calculate Sterimol parameters of a substituent

************
 Next Steps
************

For specific job types, see the detailed tutorials:

-  :doc:`gaussian-cli-options`
-  :doc:`orca-cli-options`
-  :doc:`pyscf-cli-options`
-  :doc:`xtb-cli-options`
-  :doc:`crest-cli-options`
-  :doc:`pymol-cli-options`
-  :doc:`thermochemistry-analysis`
-  :doc:`grouper-cli-options`
-  :doc:`convert-cli-options`
-  :doc:`sterimol-parameters`
-  :doc:`molecule-input-formats`

.. note::

   CHEMSMART checks job name uniqueness. If a job with the same name is already running, submission will be blocked. Use
   ``-a`` (append label) or ``-l`` (label) options to create unique job names.
