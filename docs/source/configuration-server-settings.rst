#################
 Server Settings
#################

Configure server-specific settings for your HPC cluster or local machine. Server configuration files are YAML files
stored in the ``~/.chemsmart/server/`` directory that define how CHEMSMART submits and executes computational chemistry
jobs. This folder is created automatically when configuring CHEMSMART. Users can access and freely modify the contents
in this folder without affecting the CHEMSMART codes.

**********************
 Server Configuration
**********************

Overview
========

The ``~/.chemsmart/server/`` directory contains YAML files for different computing environments. Each file defines the
server configuration needed to generate submission scripts. CHEMSMART provides several template configurations in
``/path/to/chemsmart/chemsmart/settings/templates/.chemsmart/server/``:

-  ``SLURM.yaml`` - For clusters using the SLURM scheduler
-  ``PBS.yaml`` - For clusters using the PBS/Torque scheduler
-  ``local.yaml`` - For local workstations without a job scheduler
-  ``small.yaml`` - Example for SLURM with specific resource limits

To use a template, copy it to your ``~/.chemsmart/server/`` directory and customize it:

.. code:: bash

   cp ~/.chemsmart/server/SLURM.yaml ~/.chemsmart/server/myserver.yaml

Then use it with: ``chemsmart sub -s myserver <other commands>``

Configuration Structure
=======================

Each server configuration file contains:

#. **SERVER** section - Defines scheduler and resource allocation settings
#. **Program-specific sections** - Configure individual programs (GAUSSIAN, ORCA, XTB, CREST, NCIPLOT, etc.)

Program sections are for programs that CHEMSMART runs as jobs. Libraries imported by the ``chemsmart`` process itself,
such as the CSD Python API, are configured in ``usersettings.yaml`` instead; see :ref:`where-program-settings-live`.

.. _config-paths:

Paths in Configuration Files
============================

Folder settings such as ``EXEFOLDER`` and ``SCRATCH_DIR`` accept any absolute path, ``~`` for your home folder, and
paths that contain spaces.

.. note::

   Spaces in paths are accepted but **strongly discouraged**; see :ref:`file-and-folder-names` for the general rules,
   which apply to every path CHEMSMART handles. This section adds what is specific to YAML configuration files.

.. code:: yaml

   GAUSSIAN:
     EXEFOLDER: ~/bin/g16
   ORCA:
     EXEFOLDER: /opt/My Programs/orca_6_0_0

-  **Spaces**, if unavoidable, need no quoting or escaping in folder settings such as ``EXEFOLDER``. CHEMSMART quotes
   every path it puts into a command line or a submission script, so ``/opt/My Programs/orca_6_0_0`` is passed to ORCA
   as one path.

-  **Shell blocks are not expanded or quoted.** The commands in ``ENVARS``, ``MODULES``, ``CONDA_ENV`` and ``SCRIPTS``
   are copied into the submission script and run by the shell there. Only comments, blank lines and indentation are
   removed; a ``#`` starts a comment even within quotes, so do not use one in a value. Quote any path with spaces
   yourself:

   .. code:: yaml

      ENVARS: |
        export SCRATCH="/scratch/my user"   # quoted: one path
        export SCRATCH=/scratch/my user     # wrong: the shell sees two words

   The SCRATCH folder prompt in ``make configure`` writes into such a line, so choose a scratch path without spaces
   there, or add the quotes afterwards.

   CHEMSMART also reads the ``export NAME=value`` and ``NAME=value`` lines in ``ENVARS`` itself, to pass the variables
   to the program it runs. It replaces ``~`` and variables such as ``$HOME`` and ``$PATH``, but does not run commands: a
   line such as ``export ORCA_DIR=$(which orca)`` is skipped with a warning, so write the value out instead. Do not put
   ``export`` lines inside ``if`` blocks: CHEMSMART does not check the condition and always uses them.

-  **~** is expanded to your home folder when the job runs, so a configuration copied to another account still points at
   that account's home folder.

-  **Windows paths** can be written with forward slashes (``C:/Program Files/g16``), or with backslashes either unquoted
   or in single quotes:

   .. code:: yaml

      EXEFOLDER: C:/Program Files/g16      # recommended
      EXEFOLDER: C:\Program Files\g16      # also works
      EXEFOLDER: 'C:\Program Files\g16'    # also works

   Do **not** put a backslash path in double quotes. In YAML, ``\`` inside double quotes starts an escape sequence, so
   ``"C:\Program Files\g16"`` stops the file from loading. Use single quotes, or double every backslash (``"C:\\Program
   Files\\g16"``).

-  **Relative paths** are read relative to the folder you run ``chemsmart`` from, so absolute paths are safer.

SERVER Section
==============

The SERVER section defines the job scheduler and compute resource settings.

SCHEDULER
---------

**Type:** String

**Options:** ``SLURM``, ``PBS``, ``LSF``, ``Null``

**Description:** The job scheduler system used by your cluster. Set to ``Null`` for local execution without a scheduler.

Batch array submission (``chemsmart sub`` on a ``BatchJob``, for example multi-molecule pKa batches) requires **SLURM**,
**PBS/Torque**, or **LSF**. Other schedulers must submit child jobs individually. For CLI flags (``--run-in-parallel``,
``-M`` / ``--max-tasks``, ``--test``), see :ref:`cli-batch-array-submission`.

Array email: SLURM notifies once when the whole array ends or fails. PBS array scripts disable mail (``#PBS -m n``) to
avoid per-task spam.

**Examples:**

.. code:: yaml

   SERVER:
       SCHEDULER: SLURM    # For SLURM-based clusters

   SERVER:
       SCHEDULER: PBS      # For PBS/Torque-based clusters

   SERVER:
       SCHEDULER: Null     # For local workstation

QUEUE_NAME
----------

**Type:** String or Null

**Description:** The name of the queue/partition to submit jobs to. This is scheduler-specific and depends on your
cluster configuration. Set to ``Null`` for local execution.

**Examples:**

.. code:: yaml

   QUEUE_NAME: normal        # Generic queue name
   QUEUE_NAME: RM-shared     # SLURM partition name
   QUEUE_NAME: RM-small      # SLURM partition with limited resources
   QUEUE_NAME: Null          # No queue for local execution

NUM_HOURS
---------

**Type:** Integer or Null

**Description:** Maximum wall-clock time for the job in hours. Set to ``Null`` for local execution or when not required
by the scheduler.

**Examples:**

.. code:: yaml

   NUM_HOURS: 24    # 24-hour time limit
   NUM_HOURS: 48    # 48-hour time limit for long jobs
   NUM_HOURS: 8     # 8-hour time limit for small jobs
   NUM_HOURS: Null  # No time limit for local execution

MEM_GB
------

**Type:** Integer

**Description:** Amount of memory to request in gigabytes (GB). To set this correctly, users should first find out their
cluster specifications — in particular, the amount of memory available per CPU core on the target partition. The value
of ``MEM_GB`` should be set to slightly less than ``NUM_CORES * memory_per_core`` to stay within the node's memory
limit. For example, if a node provides approximately 6 GB per core and you are requesting ``NUM_CORES: 64``, then
``MEM_GB`` should be set to approximately ``375`` (i.e., slightly less than ``64 × 6 = 384``). Contact your system
administrator or consult your cluster's documentation to determine the memory-per-core ratio for the partition you are
using.

**Examples:**

.. code:: yaml

   MEM_GB: 375   # Request 375 GB memory for a 64-core job (~6 GB/core node)
   MEM_GB: 400   # Request 400 GB memory
   MEM_GB: 100   # Request 100 GB memory
   MEM_GB: 48    # Request 48 GB memory for smaller jobs
   MEM_GB: 40    # Request 40 GB for local workstation

NUM_CORES
---------

**Type:** Integer

**Description:** Number of CPU cores to request for the job.

**Examples:**

.. code:: yaml

   NUM_CORES: 64   # Request 64 cores
   NUM_CORES: 12   # Request 12 cores for smaller jobs

NUM_GPUS
--------

**Type:** Integer or Null

**Description:** Number of GPUs to request. Set to ``0`` or ``Null`` if GPUs are not needed.

**Examples:**

.. code:: yaml

   NUM_GPUS: 0     # No GPUs requested
   NUM_GPUS: 1     # Request 1 GPU
   NUM_GPUS: Null  # No GPU specification

NUM_THREADS
-----------

**Type:** Integer

**Description:** Number of threads to use for parallel execution. This typically matches NUM_CORES but can be set
differently depending on the application's threading model.

**Examples:**

.. code:: yaml

   NUM_THREADS: 64   # Use 64 threads
   NUM_THREADS: 12   # Use 12 threads

SUBMIT_COMMAND
--------------

**Type:** String or Null

**Description:** The command used to submit jobs to the scheduler. Set to ``Null`` for local execution.

**Examples:**

.. code:: yaml

   SUBMIT_COMMAND: sbatch   # For SLURM
   SUBMIT_COMMAND: qsub     # For PBS/Torque
   SUBMIT_COMMAND: Null     # For local execution

PROJECT
-------

**Type:** String or Null (optional)

**Description:** Project or account number for billing/accounting on HPC systems. Comment out or set to ``Null`` if not
required.

**Examples:**

.. code:: yaml

   PROJECT: 13002374
   PROJECT: Null         # No project specification

SCRATCH_DIR
-----------

**Type:** String or Null

**Description:** Path to the scratch directory for temporary files. Set to ``null`` if not using a specific scratch
location. This is one source for the scratch **path** when scratch mode is enabled (see :ref:`scratch-behavior`).
Gaussian, ORCA, and NCIPLOT runners default to scratch mode when the program ``SCRATCH`` key is absent, so it is
recommended to configure a valid scratch path.

**Examples:**

.. code:: yaml

   SCRATCH_DIR: /scratch/user
   SCRATCH_DIR: null

USE_HOSTS
---------

**Type:** Boolean

**Description:** Whether to use host-specific configurations. Set to ``true`` to enable host-based settings, ``false``
to disable.

**Examples:**

.. code:: yaml

   USE_HOSTS: true
   USE_HOSTS: false

EXTRA_SCHEDULER_DIRECTIVES
--------------------------

**Type:** Multiline string

**Description:** Additional scheduler directives to inject into the submission script header. Use this for scheduler
options that are not covered by built-in settings.

**Examples:**

.. code:: yaml

   # For SLURM
   EXTRA_SCHEDULER_DIRECTIVES: |
       #SBATCH --reservation=xlzhang_1

or

.. code:: yaml

   # For PBS/Torque
   EXTRA_SCHEDULER_DIRECTIVES: |
       #PBS -m abe

EXTRA_COMMANDS
--------------

**Type:** Multiline string

**Description:** Additional shell commands to include in the job submission script. This can be used to load modules,
set environment variables, or activate conda environments. Use the pipe (``|``) character to define multiline content.

**Examples:**

.. code:: yaml

   EXTRA_COMMANDS: |
       export PATH=$HOME/bin/chemsmart:$PATH
       export PYTHONPATH=$HOME/bin/chemsmart:$PYTHONPATH
       source ~/miniconda3/etc/profile.d/conda.sh
       conda activate chemsmart

NODE_LAUNCHER
-------------

**Type:** String (optional)

**Description:** Command that starts one job on a named host inside a ``chemsmart sub -N`` node batch on PBS/Torque or
LSF; ``{host}`` is replaced by the host name. Without it, CHEMSMART uses the first available of ``pbs_tmrsh``, ``pbsdsh
-h`` and ``ssh`` (PBS) or ``blaunch`` and ``ssh`` (LSF). SLURM always uses ``srun --exact`` and ignores this setting.
The setting changes only how a job is started; the hosts still come from the allocation (``PBS_NODEFILE`` or
``LSB_DJOB_HOSTFILE``). See :ref:`cli-node-batch-submission` for the limits of node batches outside SLURM.

**Examples:**

.. code:: yaml

   NODE_LAUNCHER: ssh -o BatchMode=yes {host}

Program-Specific Sections
=========================

Each computational chemistry program (GAUSSIAN, ORCA, XTB, CREST, NCIPLOT) has its own configuration section. These
sections define program-specific paths, execution settings, and environment variables.

GAUSSIAN Section
----------------

Configuration for Gaussian quantum chemistry software.

EXEFOLDER
^^^^^^^^^

**Type:** String

**Description:** Path to the Gaussian installation directory.

**Example:**

.. code:: yaml

   GAUSSIAN:
       EXEFOLDER: ~/bin/g16

LOCAL_RUN
^^^^^^^^^

**Type:** Boolean

**Description:** Whether to run Gaussian in local/serial mode (``True``) or parallel mode (``False``). When ``True``,
uses serial execution commands; when ``False``, uses parallel execution commands.

**Example:**

.. code:: yaml

   LOCAL_RUN: True   # Use serial execution
   LOCAL_RUN: False  # Use parallel execution

SCRATCH
^^^^^^^

**Type:** Boolean

**Description:** Default scratch mode for Gaussian when the user omits both ``--scratch`` and ``--no-scratch`` on the
CLI (see :ref:`scratch-behavior`). This YAML key is **not** read when the user passes ``--scratch`` or ``--no-scratch``.
When ``True``, jobs run under the resolved scratch path. When ``False``, jobs run in the job folder. If this YAML key is
absent or ``null``, CHEMSMART uses the Gaussian job-runner class default (``True``)—that is **not** the same as omitting
the CLI flags; CLI omission triggers the lookup of this key in the first place.

**Example:**

.. code:: yaml

   SCRATCH: True   # Use scratch directory
   SCRATCH: False  # Run in job directory
   SCRATCH: null   # Same as omitting the key (use class default)

CONDA_ENV
^^^^^^^^^

**Type:** Multiline string

**Description:** Commands to activate the conda environment for Gaussian. Use the pipe (``|``) character for multiline
content.

**Example:**

.. code:: yaml

   CONDA_ENV: |
       source ~/miniconda3/etc/profile.d/conda.sh
       conda activate chemsmart

MODULES
^^^^^^^

**Type:** Multiline string

**Description:** Module loading commands for HPC systems. Use this to load required modules before running Gaussian.

**Example:**

.. code:: yaml

   MODULES: |
       module purge
       module load craype-x86-rome
       module load libfabric/1.11.0.4.125

SCRIPTS
^^^^^^^

**Type:** Multiline string

**Description:** Additional scripts to run before executing Gaussian, such as initialization scripts.

**Example:**

.. code:: yaml

   SCRIPTS: |
       tcsh -c "source ~/bin/g16/bsd/g16.login"

ENVARS
^^^^^^

**Type:** Multiline string

**Description:** Environment variables required by Gaussian. Essential variables include SCRATCH, GAUSS_EXEDIR, and
g16root.

**Example:**

.. code:: yaml

   ENVARS: |
       export SCRATCH=~/scratch
       export GAUSS_EXEDIR=~/bin/g16
       export g16root=~/bin/g16

ORCA Section
------------

Configuration for ORCA quantum chemistry software.

EXEFOLDER
^^^^^^^^^

**Type:** String

**Description:** Path to the ORCA installation directory.

**Example:**

.. code:: yaml

   ORCA:
       EXEFOLDER: ~/bin/orca_6_0_0

LOCAL_RUN
^^^^^^^^^

**Type:** Boolean

**Description:** Whether to run ORCA in local/serial mode (``True``) or parallel mode (``False``). ORCA typically runs
in parallel mode (``False``).

**Example:**

.. code:: yaml

   LOCAL_RUN: False  # Use parallel execution

SCRATCH
^^^^^^^

**Type:** Boolean

**Description:** Default scratch mode for ORCA when the user omits both ``--scratch`` and ``--no-scratch`` on the CLI
(see :ref:`scratch-behavior`). This YAML key is **not** read when the user passes ``--scratch`` or ``--no-scratch``.
When ``True``, jobs run under the resolved scratch path. When ``False``, jobs run in the job folder. If this YAML key is
absent or ``null``, CHEMSMART uses the ORCA job-runner class default (``True``).

**Example:**

.. code:: yaml

   SCRATCH: True   # Use scratch directory
   SCRATCH: False  # Run in job directory
   SCRATCH: null   # Same as omitting the key (use class default)

CONDA_ENV
^^^^^^^^^

**Type:** Multiline string

**Description:** Commands to activate the conda environment for ORCA.

**Example:**

.. code:: yaml

   CONDA_ENV: |
       source ~/miniconda3/etc/profile.d/conda.sh
       conda activate ~/miniconda3/envs/chemsmart

MODULES
^^^^^^^

**Type:** Multiline string

**Description:** Module loading commands required for ORCA, typically including MPI libraries.

**Example:**

.. code:: yaml

   MODULES: |
       module purge
       module load libfabric
       module load openmpi

ENVARS
^^^^^^

**Type:** Multiline string

**Description:** Environment variables required by ORCA, including scratch directory and MPI paths.

**Example:**

.. code:: yaml

   ENVARS: |
       export SCRATCH=~/scratch
       export PATH=$HOME/bin/openmpi-4.1.6/build/bin:$PATH
       export LD_LIBRARY_PATH=$HOME/bin/openmpi-4.1.6/build/lib:$LD_LIBRARY_PATH

XTB Section
-----------

Configuration for the standalone xTB executable used by CHEMSMART xTB jobs.

EXEFOLDER
^^^^^^^^^

**Type:** String or ``null``

**Description:** Path to an xTB installation directory, or ``null`` to use the ``xtb`` executable from the activated
conda environment / ``PATH``.

**Example:**

.. code:: yaml

   XTB:
       EXEFOLDER: null  # use xtb from conda env / PATH

LOCAL_RUN
^^^^^^^^^

**Type:** Boolean

**Description:** Whether to treat xTB as a local/serial executable. Packaged templates typically use ``True``.

**Example:**

.. code:: yaml

   LOCAL_RUN: True

SCRATCH
^^^^^^^

**Type:** Boolean

**Description:** Whether to run xTB in a scratch directory. Packaged templates default to ``False`` (job folder).

**Example:**

.. code:: yaml

   SCRATCH: False  # run in job folder
   SCRATCH: True   # run in scratch, then copy results back

CONDA_ENV
^^^^^^^^^

**Type:** Multiline string

**Description:** Commands to activate the conda environment that provides ``xtb`` (and CHEMSMART).

**Example:**

.. code:: yaml

   CONDA_ENV: |
       source ~/miniconda3/etc/profile.d/conda.sh
       conda activate ~/miniconda3/envs/chemsmart

ENVARS
^^^^^^

**Type:** Multiline string

**Description:** Environment variables for xTB runs. Set ``SCRATCH`` if scratch mode is enabled.

**Example:**

.. code:: yaml

   ENVARS: |
       export SCRATCH=~/scratch

Full example:

.. code:: yaml

   XTB:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null

CREST Section
-------------

Configuration for the standalone CREST executable used by CHEMSMART CREST conformational search jobs.

EXEFOLDER
^^^^^^^^^

**Type:** String or ``null``

**Description:** Path to a CREST installation directory, or ``null`` to use the ``crest`` executable from the activated
conda environment / ``PATH``.

**Example:**

.. code:: yaml

   CREST:
       EXEFOLDER: null  # use crest from conda env / PATH

LOCAL_RUN
^^^^^^^^^

**Type:** Boolean

**Description:** Whether to treat CREST as a local/serial executable. Packaged templates typically use ``True``.

**Example:**

.. code:: yaml

   LOCAL_RUN: True

SCRATCH
^^^^^^^

**Type:** Boolean

**Description:** Whether to run CREST in a scratch directory. Packaged templates default to ``False`` (job folder).

**Example:**

.. code:: yaml

   SCRATCH: False  # run in job folder
   SCRATCH: True   # run in scratch, then copy results back

CONDA_ENV
^^^^^^^^^

**Type:** Multiline string

**Description:** Commands to activate the conda environment that provides ``crest`` (and CHEMSMART). Most CREST
workflows also requires ``xtb`` to be available on ``PATH``.

**Example:**

.. code:: yaml

   CONDA_ENV: |
       source ~/miniconda3/etc/profile.d/conda.sh
       conda activate ~/miniconda3/envs/chemsmart

ENVARS
^^^^^^

**Type:** Multiline string or ``null``

**Description:** Environment variables for CREST runs. Set ``SCRATCH`` if scratch mode is enabled. Packaged templates
typically use ``null``.

**Example:**

.. code:: yaml

   ENVARS: null
   ENVARS: |
       export SCRATCH=~/scratch

Full example:

.. code:: yaml

   CREST:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null

NCIPLOT Section
---------------

Configuration for NCIPLOT software for Non-Covalent Interactions analysis.

EXEFOLDER
^^^^^^^^^

**Type:** String

**Description:** Path to the NCIPLOT installation directory.

**Example:**

.. code:: yaml

   NCIPLOT:
       EXEFOLDER: ~/bin/nciplot

LOCAL_RUN
^^^^^^^^^

**Type:** Boolean

**Description:** Whether to run NCIPLOT in local/serial mode (``True``) or parallel mode (``False``).

**Example:**

.. code:: yaml

   LOCAL_RUN: False

SCRATCH
^^^^^^^

**Type:** Boolean

**Description:** Default scratch mode for NCIPLOT when the user omits both ``--scratch`` and ``--no-scratch`` on the CLI
(see :ref:`scratch-behavior`). This YAML key is **not** read when the user passes ``--scratch`` or ``--no-scratch``.
When ``True``, jobs run under the resolved scratch path. When ``False``, jobs run in the job folder. If this YAML key is
absent or ``null``, CHEMSMART uses the NCIPLOT job-runner class default (``True``).

**Example:**

.. code:: yaml

   SCRATCH: True
   SCRATCH: False
   SCRATCH: null   # Same as omitting the key (use class default)

CONDA_ENV
^^^^^^^^^

**Type:** Multiline string

**Description:** Commands to activate the conda environment for NCIPLOT.

**Example:**

.. code:: yaml

   CONDA_ENV: |
       source ~/miniconda3/etc/profile.d/conda.sh
       conda activate ~/miniconda3/envs/chemsmart

MODULES
^^^^^^^

**Type:** Multiline string

**Description:** Module loading commands for NCIPLOT.

**Example:**

.. code:: yaml

   MODULES: |
       module purge

ENVARS
^^^^^^

**Type:** Multiline string

**Description:** Environment variables required by NCIPLOT, including NCIPLOT_HOME.

**Example:**

.. code:: yaml

   ENVARS: |
       export SCRATCH=~/scratch
       export NCIPLOT_HOME=~/bin/nciplot

Complete Configuration Examples
===============================

SLURM Cluster Configuration
---------------------------

Complete example for a SLURM-based HPC cluster:

.. code:: yaml

   SERVER:
       SCHEDULER: SLURM
       QUEUE_NAME: normal
       NUM_HOURS: 24
       MEM_GB: 400
       NUM_CORES: 64
       NUM_GPUS: 0
       NUM_THREADS: 64
       SUBMIT_COMMAND: sbatch
       SCRATCH_DIR: null
       USE_HOSTS: true
       EXTRA_COMMANDS: |
           #extra commands to activate chemsmart environment in submission script
   GAUSSIAN:
       EXEFOLDER: ~/bin/g16
       LOCAL_RUN: True
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate chemsmart
       MODULES: |
           module purge
           module load craype-x86-rome
           module load libfabric/1.11.0.4.125
       SCRIPTS: |
           tcsh -c "source ~/bin/g16/bsd/g16.login"
       ENVARS: |
           export SCRATCH=~/scratch
           export GAUSS_EXEDIR=~/bin/g16
           export g16root=~/bin/g16
   ORCA:
       EXEFOLDER: ~/bin/orca_6_1_0
       LOCAL_RUN: False
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: |
           module purge
           module load libfabric
           module load openmpi
       ENVARS: |
           export SCRATCH=~/scratch
   XTB:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null
   CREST:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null
   NCIPLOT:
       EXEFOLDER: ~/bin/nciplot
       LOCAL_RUN: False
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: |
           module purge
       ENVARS: |
           export SCRATCH=~/scratch
           export NCIPLOT_HOME=~/bin/nciplot

PBS/Torque Cluster Configuration
--------------------------------

Complete example for a PBS/Torque-based HPC cluster:

.. code:: yaml

   SERVER:
       SCHEDULER: PBS
       QUEUE_NAME: normal
       NUM_HOURS: 24
       MEM_GB: 400
       NUM_CORES: 64
       NUM_GPUS: 0
       NUM_THREADS: 64
       SUBMIT_COMMAND: qsub
       ##PROJECT: 13003611
       SCRATCH_DIR: null
       USE_HOSTS: true
       EXTRA_COMMANDS: |
           #extra commands to activate chemsmart environment in submission script
   GAUSSIAN:
       EXEFOLDER: ~/bin/g16
       LOCAL_RUN: True
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate chemsmart
       MODULES: |
           module purge
           module load craype-x86-rome
           module load libfabric/1.11.0.4.125
       SCRIPTS: |
           tcsh -c "source ~/bin/g16/bsd/g16.login"
       ENVARS: |
           export SCRATCH=~/scratch
           export GAUSS_EXEDIR=~/bin/g16
           export g16root=~/bin/g16
   ORCA:
       EXEFOLDER: ~/bin/orca_6_0_0
       LOCAL_RUN: False
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: |
           module purge
           module load libfabric
           module load openmpi
       ENVARS: |
           export SCRATCH=~/scratch
   XTB:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null
   CREST:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null
   NCIPLOT:
       EXEFOLDER: ~/bin/nciplot
       LOCAL_RUN: False
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: |
           module purge
       ENVARS: |
           export SCRATCH=~/scratch
           export NCIPLOT_HOME=~/bin/nciplot

Local Workstation Configuration
-------------------------------

Complete example for a local workstation without a job scheduler:

.. code:: yaml

   SERVER:
       SCHEDULER: Null
       QUEUE_NAME: Null
       NUM_HOURS: Null
       MEM_GB: 40
       NUM_CORES: 12
       NUM_GPUS: 0
       NUM_THREADS: 12
       SUBMIT_COMMAND: Null
       PROJECT: Null
       SCRATCH_DIR: Null
       USE_HOSTS: True
       EXTRA_COMMANDS: |
           #extra commands to activate chemsmart environment in submission script
   GAUSSIAN:
       EXEFOLDER: ~/bin/g16
       LOCAL_RUN: True
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate chemsmart
       MODULES: |
           module purge
       SCRIPTS: |
           tcsh -c "source ~/bin/g16/bsd/g16.login"
       ENVARS: |
           export SCRATCH=~/scratch
           export GAUSS_EXEDIR=~/bin/g16
           export g16root=~/bin/g16
   ORCA:
       EXEFOLDER: ~/bin/orca_6_0_0
       LOCAL_RUN: False
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: |
           module purge
       ENVARS: |
           export SCRATCH=~/scratch
   XTB:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null
   CREST:
       EXEFOLDER: null
       LOCAL_RUN: True
       SCRATCH: False
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: null
       SCRIPTS: null
       ENVARS: null
   NCIPLOT:
       EXEFOLDER: ~/bin/nciplot
       LOCAL_RUN: False
       SCRATCH: True
       CONDA_ENV: |
           source ~/miniconda3/etc/profile.d/conda.sh
           conda activate ~/miniconda3/envs/chemsmart
       MODULES: |
           module purge
       ENVARS: |
           export SCRATCH=~/scratch
           export NCIPLOT_HOME=~/bin/nciplot

.. _scratch-behavior:

Scratch Behavior
================

CHEMSMART resolves whether to run in scratch from the CLI, the program ``SCRATCH`` key in server YAML, and the
job-runner class default. When scratch mode is enabled, the scratch **directory path** is resolved separately.

Scratch mode (on/off)
---------------------

CLI (``chemsmart run`` / ``chemsmart sub``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When both ``--scratch`` and ``--no-scratch`` are omitted, ``JobRunner.from_job`` resolves scratch **before** the typed
runner is constructed:

#. Explicit ``--scratch`` or ``--no-scratch`` wins.
#. Else program ``SCRATCH`` in server YAML for executable-backed runners.
#. Else the job-runner class default.

Programmatic API (direct constructor)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If you call a typed runner constructor with ``scratch=None``, server YAML is **not** read—you get the class ``SCRATCH``
default only. Example: with ``NCIPLOT.SCRATCH: False`` in YAML, an omitted CLI flag yields scratch off, but
``NCIPLOTJobRunner(..., scratch=None)`` still uses the class default (on).

.. note::

   Server YAML ``SCRATCH`` is read only for executable-backed programs such as ``GAUSSIAN``, ``ORCA``, ``XTB``,
   ``CREST``, and ``NCIPLOT``. A ``PYMOL:`` block (or other non-executable program) does not affect scratch when the CLI
   flag is omitted.

Resolution table (CLI path)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 20 25 20 35

   -  -  CLI
      -  YAML ``SCRATCH``
      -  Final ``scratch``
      -  Runs in

   -  -  ``--no-scratch``
      -  any
      -  ``False``
      -  job folder

   -  -  ``--scratch``
      -  any
      -  ``True``
      -  scratch directory if path exists; else job folder (warning)

   -  -  omit
      -  ``False``
      -  ``False``
      -  job folder

   -  -  omit
      -  ``True``
      -  ``True``
      -  scratch directory if path exists; else job folder (warning)

   -  -  omit
      -  absent *(class ``False``, e.g. xTB, PyMOL, thermochemistry)*
      -  ``False``
      -  job folder

   -  -  omit
      -  absent *(class ``True``, e.g. Gaussian, ORCA, NCIPLOT)*
      -  ``True``
      -  scratch directory if path exists; else job folder (warning)

When scratch mode resolves to ``True`` but no usable scratch path is found (no path configured, or a path that is not an
existing directory), CHEMSMART logs a warning, sets ``scratch=False``, and runs in the job folder.

Scratch directory path
----------------------

When scratch mode is ``True``, the scratch directory path is resolved in this order:

#. Program ``ENVARS`` (for example ``export SCRATCH=~/scratch`` under ``GAUSSIAN`` / ``ORCA`` / ``XTB`` / ``CREST`` /
   ``NCIPLOT``)
#. ``SERVER.SCRATCH_DIR``
#. User settings ``SCRATCH`` (from CHEMSMART user configuration)

If scratch mode is enabled but no scratch path can be resolved, or the resolved path is missing or not a directory,
CHEMSMART disables scratch with a warning and runs in the job folder. Create the scratch directory when you need scratch
execution, or pass ``--no-scratch`` to run in the job folder without that warning.

``chemsmart sub`` reconstructs CLI arguments for the worker ``chemsmart run`` script. When ``--scratch`` /
``--no-scratch`` are omitted at submit time, those flags are also omitted in the reconstructed command so the worker
applies the same YAML / class-default resolution.

Customization Tips
==================

When customizing server configuration files:

#. **Scheduler-specific settings**: Adjust SCHEDULER, QUEUE_NAME, and SUBMIT_COMMAND based on your cluster's job
   scheduler.

#. **Resource limits**: Set NUM_HOURS, MEM_GB, NUM_CORES to match your cluster's queue limits and job requirements.
   Determine the memory-per-core ratio for your partition and set ``MEM_GB`` to slightly less than ``NUM_CORES ×
   memory_per_core``. For example, ``NUM_CORES: 64`` with ~6 GB/core → ``MEM_GB: 375``.

#. **Module system**: Update MODULES sections to load the correct versions of libraries and tools available on your
   system.

#. **Software paths**: Update EXEFOLDER paths to point to your actual installations of Gaussian, ORCA, and NCIPLOT. For
   xTB and CREST, ``EXEFOLDER`` may be ``null`` to use ``xtb`` / ``crest`` from the activated conda environment /
   ``PATH``. Paths for Gaussian, ORCA, and NCIPLOT are updated interactively when configuring CHEMSMART.

#. **Scratch directories**: Configure program ``SCRATCH`` (mode) and a valid scratch path (``ENVARS`` / ``SCRATCH_DIR``
   / user settings). Some HPC systems provide node-local scratch (e.g., ``/tmp``) while others use network-attached
   scratch directories. See :ref:`scratch-behavior`.

#. **Conda environments**: Adjust conda activation commands to match your conda installation path and environment names.

#. **Project accounting**: Add or remove PROJECT field based on whether your cluster requires project/account numbers
   for job submission.

#. **MPI configuration**: For ORCA, ensure the MPI library paths are correctly set in ENVARS to match your system's MPI
   installation.

Using Custom Server Configurations
==================================

After creating a custom server configuration file:

#. Save it in ``~/.chemsmart/server/`` with a descriptive name (e.g., ``myserver.yaml``)

#. Use it with ``chemsmart`` commands via the ``-s`` flag:

   .. code:: bash

      chemsmart sub -s myserver -g opt -i input.xyz

#. Verify the generated submission script to ensure all paths and settings are correct

#. Test with a small job first to validate the configuration works correctly on your system

Setting Up the Server Folder
============================

.. code:: bash

   chemsmart config server

``chemsmart config server`` sets up ``~/.chemsmart/server`` when it is missing: it copies the bundled scheduler
templates (``PBS.yaml``, ``SLURM.yaml``, ``local.yaml``, ...) and configures the copies for this machine, writing the
CHEMSMART ``export`` lines into ``SERVER.EXTRA_COMMANDS`` and pointing conda paths at the detected conda installation.
``chemsmart config`` does the same for a fresh or incomplete ``~/.chemsmart``. An existing server folder is left as it
is; update its files with ``chemsmart update server``.

Updating Existing Server YAML Files
===================================

When CHEMSMART adds support for a new program section in its bundled server template, or you move to another machine,
update the existing server YAML files with:

.. code:: bash

   chemsmart update server
   chemsmart update server -s SLURM
   chemsmart update server -s SLURM -s PBS

``chemsmart update server`` updates every server configuration file; ``chemsmart update server -s SLURM`` updates
``~/.chemsmart/server/SLURM.yaml``; whereas ``chemsmart update server -s SLURM -s PBS`` updates
``~/.chemsmart/server/SLURM.yaml`` and ``~/.chemsmart/server/PBS.yaml``. The older ``chemsmart update configs`` still
works as a deprecated alias.

The command compares each selected YAML file with the bundled template for its scheduler,
``chemsmart/settings/templates/.chemsmart/server/<SCHEDULER>.yaml``: ``SCHEDULER: PBS`` uses ``PBS.yaml``, ``SCHEDULER:
SLURM`` uses ``SLURM.yaml``, and a file without a scheduler (or with one that has no template) uses ``local.yaml``.
Missing program sections are copied from that template. A program you have commented out, header included (``#PYSCF:``),
is left that way. Values already in the file are kept, and custom top-level fields are preserved.

Template keys missing from a section you already have, ``SERVER`` included, are added as comments, so that they cannot
change a setup that works. Uncomment and edit the ones you need; keep the others commented, as deleted lines are added
again by the next update. The template's program folder is replaced by your own ``EXEFOLDER``, and its CHEMSMART folder
by the one you are running:

.. code:: yaml

   GAUSSIAN:
       EXEFOLDER: /apps/gaussian/g16
       MODULES: |
           module load gaussian/16
       # Optional settings from the template; uncomment and edit if needed:
       # SCRIPTS: |
       #     tcsh -c "source /apps/gaussian/g16/bsd/g16.login"

The exception is an ``EXEFOLDER`` that is ``null`` in the template (xTB and CREST). It means "use the program on
``PATH``", so it is added without a comment.

The CHEMSMART ``export`` lines are written once into ``SERVER.EXTRA_COMMANDS``, replacing earlier copies, including ones
for an older install folder; your other commands there are kept. A block without any CHEMSMART ``export`` lines or the
template's ``#extra commands to activate chemsmart environment ...`` comment is left as it is. The conda installation in
the files (``source <conda>/etc/profile.d/conda.sh`` and ``conda activate <conda>/envs/<env>``) is then replaced by the
detected one, whether it was ``~/miniconda3``, ``~/anaconda3`` or another folder. Environments kept outside that
installation, such as ``~/.conda/envs/<env>``, are left alone. Conda is taken from the environment running CHEMSMART,
then ``$CONDA_EXE``, then ``conda`` on ``PATH``. Links are followed, and only a folder with ``etc/profile.d/conda.sh``,
which the job scripts source, is accepted; if there is none, conda paths are left unchanged. Re-running the command
changes nothing further.

Without ``-s``, settings missing from ``~/.chemsmart/usersettings.yaml``, such as ``PROJECT``, ``EMAIL`` or ``CCDC``,
are also added to that file as comments; see :doc:`configuration-user-settings`.

Use ``-s`` / ``--server`` to select an existing YAML file from ``~/.chemsmart/server/``; the value may be given with or
without ``.yaml``. Repeat the option to select multiple files. Without ``-s``, all existing ``*.yaml`` files in the
server directory are checked. The command does not create missing server YAML files.

Read-only files, ``usersettings.yaml`` included, are skipped and reported as not updated; one selected with ``-s`` is an
error. Add ``--with-read-only`` to update them too, after checking that no queued job uses them; they stay read-only.
Symbolic links, and read-only files that belong to another user, are never updated.

In an interactive terminal, the command prompts at most once for the ``EXEFOLDER`` of each missing program discovered
across the selected files. Press Enter to keep the value from the bundled template. A supplied path is applied only to
newly copied program sections in files that were missing that program; existing program sections and paths are never
changed. Program names are discovered from the template rather than maintained in a fixed list.

When standard input is not an interactive terminal, the command does not prompt and uses the bundled template values.
