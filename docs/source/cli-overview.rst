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

   chemsmart [--no-verbose] run/sub [OPTIONS] <CMD> [CMD_OPTIONS] <SUBCMD> [SUBCMD_OPTIONS]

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

      chemsmart run gaussian -p test -f "my molecule.xyz" -c 0 -m 1 opt

   Without the quotes the shell passes ``my`` and ``molecule.xyz`` as two separate arguments.

-  **Job output names don't contain spaces.** For calculation jobs (``gaussian``, ``orca``, ``pyscf``, ``xtb``,
   ``crest``, ``nciplot``, ``mol``, ``grouper`` and ``sterimol``), the job label comes from the input file name with
   spaces and other special characters replaced by ``_``, so ``my molecule.xyz`` gives ``my_molecule_opt.com`` and
   ``my_molecule_opt.log``. Use ``-l`` / ``--label`` to choose a different name.

-  **How job labels are assembled.** Every program builds its labels in the same order:

   .. code:: text

      <name>_idx<N>_<job type>_<qualifiers>

   ``<name>`` is the input file name, the ``-l`` label, or the file name with the ``-a`` text appended (which then
   replaces the job type): ``-f mols.xyz -a solv -i 1,2 opt`` gives ``mols_solv_idx1`` and ``mols_solv_idx2``. ``-l``
   and ``-a`` cannot be used together. ``<qualifiers>`` are added by the job itself, e.g. the solvent of a single point
   (``smd_water``) or ``qmmm``. ``_idx<N>`` is the structure ``-i`` selects (each one, when it selects several); without
   ``-i`` there is none. It follows ``<name>``, e.g. ``my_molecule_idx2_sp_smd_water``. Everything a job adds comes
   after it, so every file for one structure starts with the same ``<name>_idx<N>``: structure 1 of ``acids`` writes
   ``acids_idx1_pka_HA_opt`` and ``acids_idx1_pka_A_opt``. ``<name>`` is kept exactly as given, even when it ends in
   ``_idx<N>`` itself: ``-l mol_idx2 -i 2,3 opt`` gives ``mol_idx2_idx2_opt`` and ``mol_idx2_idx3_opt``, so it never
   shares a name with structure 2 of ``-l mol``. The job type is added to a ``-l`` label that doesn't already contain
   it, before a trailing ``_qmmm``: ``-l run1 sp`` gives ``run1_sp``, and ``-l run1_qmmm opt qmmm`` gives
   ``run1_opt_qmmm``.

   Analysis commands find a calculation's outputs by these names (see :ref:`pka-file-naming-caution`), so outputs that
   were renamed, or written by an older CHEMSMART version, may have to be passed to them explicitly.

   .. admonition:: Changed in version 3.6.5

      Job labels changed in these ways. Outputs from earlier versions keep their old names; CHEMSMART does not rename
      them, and analysis commands do not look for the old names.

      -  ``-l`` labels of ``gaussian``, ``orca``, ``xtb``, ``pyscf`` and ``crest`` jobs get the job type appended (``-l
         run1 sp`` gave ``run1``, now ``run1_sp``).

      -  The structure index moved to follow the name, before the job type: ``mols_sp_idx2_smd_water`` and
         ``mols_opt_idx2`` are now ``mols_idx2_sp_smd_water`` and ``mols_idx2_opt``. A pKa output is
         ``acid_idx2_pka_HA_opt``.

      -  ``xtb`` jobs, ``crest conformers`` jobs and ``orca td`` jobs on several structures are submitted by ``chemsmart
         sub`` as one scheduler array job, as other ``gaussian`` and ``orca`` jobs already were. The array is named like
         its jobs, without the index: ``<name>_<job type>_<qualifiers>_batch``.

      -  ``gaussian pka`` jobs from a table end in ``_pka`` like other pKa jobs (``acid1_pka_HA_opt``), and an ORCA
         reference single point is ``<reference>_sp``.

      -  ``nciplot`` and ``sterimol`` take ``-l``, ``-a`` and ``-i`` like the other programs: ``-i`` with several
         structures runs one job each (one array with ``chemsmart sub``). A ``sterimol`` label is
         ``<name>_idx<N>_<atom1>_<atom2>``, and the axis is now added to a ``-l`` label too (``chain_2_4_i3`` is now
         ``chain_idx3_2_4``).

      -  ``-i`` adds ``_idx<N>`` also when it selects a single structure, so array tasks and single runs of one
         structure share a name: ``-f mols.xyz -i 2 opt`` gives ``mols_idx2_opt`` (was ``mols_opt``).

      -  Without an input file (e.g. ``-P`` / ``--pubchem``) and without ``-l``, labels start with ``output``
         (``crest_output`` for CREST), also when ``-a`` is given.

-  **Folders with spaces** work for both ``chemsmart run`` and ``chemsmart sub``. CHEMSMART quotes the folder and the
   program paths in every command and submission script it writes.

-  **Windows paths** can use ``\`` or ``/``; CHEMSMART converts them where a command needs it.

-  **Configuration files** have a few extra rules, for example for shell blocks and backslashes in YAML; see
   :ref:`config-paths`.

All files CHEMSMART writes (inputs, run scripts, logs and results) are UTF-8 encoded on every operating system. On
Windows, open them in an editor that reads UTF-8, which modern editors do by default.

.. _quoting-special-characters:

****************************
 Quoting Special Characters
****************************

Put quotes around any option value that contains ``[ ]``, ``( )``, ``{ }``, ``*`` or spaces, such as a list of
coordinates, a basis set or a method:

.. code:: bash

   chemsmart sub orca -p project -f molecule.xyz -c 0 -m 1 scan -c "[[1,2]]" -x 1.0 -y 3.0 -n 20
   chemsmart sub gaussian -p project -f molecule.xyz -c 0 -m 1 -b "6-31G*" opt

Without quotes, the shell tries to interpret these characters itself before CHEMSMART sees them:

-  **zsh**, the default shell on macOS, stops at an unquoted ``[[1,2]]`` with ``zsh: no matches found: [[1,2]]``.
-  **bash**, the usual shell on Linux clusters, normally passes ``[[1,2]]`` on unchanged, but replaces it if a file in
   the current folder happens to match the pattern.
-  Unquoted parentheses, as in ``CCSD(T)``, are an error in both.

Single and double quotes both work for these values.

****************
 Quieter Output
****************

By default, every ``chemsmart`` command prints a banner and its log messages. Put ``--no-verbose`` right after
``chemsmart``, before the subcommand, to hide the log messages. The banner, results, warnings and errors are still
shown.

.. code:: bash

   chemsmart --no-verbose run gaussian -p project -f molecule.xyz -c 0 -m 1 opt

An explicit ``--stream`` after ``run`` or ``sub`` turns the log messages back on, and ``--debug`` adds debug messages.
With ``chemsmart --no-verbose sub``, only the submission is quiet: the submitted job still writes its log. To turn that
off too, use ``sub --no-stream``.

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

   -  -  ``--run-in-parallel/--no-run-in-parallel``

      -  bool

      -  With ``chemsmart sub``: allow concurrent scheduler array tasks and expand nestable jobs (QRC/DIAS/CREST/traj)
         into array tasks. Default is serial: top-level batches use one array task at a time (``%1``); nestable jobs
         submit as a single parent with nested serial children. Local ``run`` keeps children serial.

   -  -  ``-M, --max-tasks``
      -  int
      -  Max concurrent array tasks (``%M`` in SLURM/PBS/LSF). Ignored under serial mode. Alias: ``--max-concurrency``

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

   -  -  ``--debug/--no-debug``
      -  bool
      -  Enable debug logging (default: disabled)

   -  -  ``--stream/--no-stream``
      -  bool
      -  Enable logging to stdout (default: enabled, unless ``chemsmart --no-verbose`` is used). When disabled, warnings
         and errors go to stderr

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

   -  -  ``-N, --num-nodes``
      -  int
      -  Run all jobs in one scheduler allocation (SLURM, PBS/Torque or LSF) of this many nodes, packing as many jobs
         onto each node as ``-n``/``-m``/``-g`` allow (see :ref:`cli-node-batch-submission`)

   -  -  ``--test/--no-test``
      -  bool
      -  Generate scripts without submitting (default: disabled)

   -  -  ``--print-command/--no-print-command``
      -  bool
      -  Print the generated command (default: disabled)

.. _frequency-check:

******************
 Frequency Checks
******************

Some jobs need a structure that is a true minimum or transition state. When the input is the output file of an
optimization or a transition-state search, these jobs check its number of imaginary frequencies before they are built:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   -  -  Job
      -  Programs

   -  -  ``sp``
      -  Gaussian, ORCA, PySCF, xTB

   -  -  ``td``
      -  Gaussian, ORCA

   -  -  ``resp``
      -  Gaussian

   -  -  ``irc``
      -  Gaussian, ORCA, PySCF

   -  -  ``link``, ``fragment`` and ``traj`` with ``-j sp`` (``link`` and ``fragment`` also with ``-j td`` or ``-j
         irc``)
      -  Gaussian

The number must be:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   -  -  Input file
      -  Required
   -  -  Optimization (``opt``)
      -  No imaginary frequencies
   -  -  Transition-state search (``ts``)
      -  Exactly one imaginary frequency
   -  -  Any output file used for ``irc``
      -  Exactly one imaginary frequency

If the number is wrong, no job is created and the command reports the frequencies it found. To run the job anyway, for
example when a very small imaginary frequency is acceptable, add ``--no-checks-on-frequencies`` after the job name:

.. code:: bash

   chemsmart sub -s server gaussian -p project -f molecule_opt.log sp --no-checks-on-frequencies

-  The total number of frequencies is checked as well: 3N-6 for N atoms, 3N-5 for a linear molecule, either of them for
   a nearly linear molecule, or three per free atom when atoms are frozen. Any other number means that the output is
   incomplete or was not read correctly.

-  Without frequencies for the chosen structure, such as an optimization run without ``freq`` or an earlier step
   selected with ``-i``, the command gives a warning and continues.

-  Other inputs, such as ``.xyz`` files, scans and constrained optimizations, are not checked.

-  ORCA's ``irc -d down`` is not checked, since it starts from a structure that is not a transition state.

-  ``traj`` and ``link`` check the last structure only, which is the one an output file gives frequencies for.

-  Structures from a CHEMSMART database are checked with the frequencies stored in their record.

-  Only the numbers are checked, not whether the imaginary frequency belongs to the intended reaction.

.. _cli-batch-array-submission:

*********************************
 Batch jobs and scheduler arrays
*********************************

A top-level ``BatchJob`` (for example a multi-molecule pKa table, or other multi-target CLI batches) is submitted as
**one** scheduler array with **one task per child**. Nestable jobs (QRC, DIAS, CREST, traj) are different: see
``--run-in-parallel`` above.

**Default (serial array)**

Without ``--run-in-parallel``, batch arrays use one concurrent task (``%1`` on SLURM/PBS/LSF). Children still share a
single array job, but only one runs at a time.

**Concurrent tasks**

Pass ``--run-in-parallel`` and optionally ``-M`` / ``--max-tasks`` to cap concurrency (``%M`` in SLURM
``--array=1-N%M``, PBS ``#PBS -J 1-N%M``, or LSF ``#BSUB -J "name[1-N%M]"``). Each array task still uses one node;
``-M`` is **not** a node count. Without ``-M``, all tasks may run at once unless ``CHEMSMART_MAX_SUBMITTERS`` (or the
server / jobrunner max-submitters setting) limits concurrency.

.. code:: bash

   # Up to 4 concurrent tasks, 32 cores each (scheduler may pack them onto fewer nodes)
   chemsmart sub -s SLURM --run-in-parallel -M 4 -n 32 gaussian -p my_project -f mols.xyz -i 1,2,3,4 -c 0 -m 1 opt

   # Up to 4 concurrent tasks (cores from ``-n`` or server defaults)
   chemsmart sub -s SLURM --run-in-parallel -M 4 gaussian -p my_project -f mols.xyz -i 1,2,3,4 -c 0 -m 1 opt

   # QRC forward/reverse as two array tasks
   chemsmart sub -s SLURM --run-in-parallel gaussian -p my_project -f ts.log qrc

   # pKa table: one task per row, at most 4 concurrent
   chemsmart sub -s SLURM --run-in-parallel -M 4 gaussian -p my_project -f pka_input.csv pka -s direct batch

**Dry-run scripts**

.. code:: bash

   chemsmart sub --test --print-command gaussian -p my_project -f pka_input.csv pka -s direct batch

This writes submit and run scripts without queueing. ``--print-command`` prints the reconstructed ``chemsmart run``
arguments. Without ``-s``, the scheduler is auto-detected, so on a machine with no scheduler (for example a laptop) pass
one explicitly, such as ``chemsmart sub -s SLURM --test ...``, to preview the scripts for that cluster.

Batch array submission requires **SLURM**, **PBS/Torque**, or **LSF**. See :doc:`configuration-server-settings` for
``SCHEDULER`` and related server options.

.. _cli-node-batch-submission:

*******************************
 Node-limited batches (``-N``)
*******************************

``-N`` / ``--num-nodes`` runs all jobs of a submission in **one** scheduler allocation (SLURM, PBS/Torque or LSF) of
that many whole nodes, instead of an array. ``-n``, ``-m`` and ``-g`` then describe **each job**, while the server
settings describe one node. Each node runs as many jobs at once as its cores, memory and GPUs allow, and whenever a job
finishes the next one starts on the freed cores.

For example, on nodes with 128 cores and 256 GB:

.. code:: bash

   # 999 jobs (structures 1-999), 2 cores each: 128 / 2 = 64 jobs per node, so 5 x 64 = 320 run at once
   chemsmart sub -s SLURM -N 5 -n 2 gaussian -p my_project -f input.log -i 1:1000 opt

-  ``-m`` defaults to the job's share of node memory in proportion to its cores (here 256 GB x 2 / 128 = 4 GB). When
   ``-m`` is given, the scarcer of cores and memory sets the jobs per node.
-  ``-g`` defaults to ``0`` with ``-N`` so CPU jobs on a GPU node do not claim whole-node GPUs; pass ``-g`` explicitly
   to request GPUs per job (SLURM only).
-  Jobs always run in parallel, also with ``-N 1``; nestable jobs (QRC, DIAS, CREST, traj) are expanded into one task
   per child as with ``--run-in-parallel``.
-  ``-M`` throttles scheduler arrays only and is ignored with ``-N``.
-  Tasks are built like array tasks: each replays the command for its own structure (``-f input.log -i <N>``), so any
   input format that ``-i`` can select from works, and labels follow the usual ``<file>_idx<N>_<job>`` convention.

How a job reaches a node inside the allocation depends on the scheduler:

-  **SLURM**: every job runs as an ``srun --exact`` step that requests only its own cores and memory, and Slurm places
   it on a node with free cores (Slurm 21.08 or later). Slurm also enforces each job's memory and binds its GPUs.

-  **PBS/Torque and LSF**: CHEMSMART reads the allocated hosts (``PBS_NODEFILE`` or ``LSB_DJOB_HOSTFILE``) and starts
   each job on a host with a free slot, using the first available of ``pbs_tmrsh`` (PBS Pro), ``pbsdsh -h`` (Torque) or
   ``ssh`` on PBS, and ``blaunch`` or ``ssh`` on LSF. Set ``NODE_LAUNCHER`` in the server yaml to use another command
   (see :doc:`configuration-server-settings`).

Limits outside SLURM:

-  **Per-job memory is not enforced.** ``-m`` still sets how many jobs fit on a node, but a job that uses more than its
   share is not stopped, so set ``-m`` to what each job really needs.
-  **GPU jobs are rejected.** Unlike Slurm, these launchers cannot give each job its own GPUs, so jobs on one node would
   share them; use SLURM for GPU jobs.
-  **LSF launch nodes.** On LSF systems where ``LSB_DJOB_HOSTFILE`` also lists a separate launch (batch) node, CHEMSMART
   cannot tell it from a compute node and may start jobs on it. ``NODE_LAUNCHER`` does not change which hosts are used.

Each job runs through a small task script (``chemsmart_task_<label>_nodes.sh``) that enters the submission directory and
repeats the server's program setup, since remote launchers start in a bare shell. Each job's output is written to the
batch log (e.g. ``<label>_nodes.slurmout`` / ``.slurmerr`` or ``.pbsout`` / ``.pbserr``) as one headed block, and the
allocation fails if any job fails, listing the failed jobs at the end.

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
