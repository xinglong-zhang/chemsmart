###############
 User Settings
###############

Configure user-specific settings in the ``~/.chemsmart`` directory.

.. note::

   You can modify files in ``~/.chemsmart`` freely without affecting or needing to understand the CHEMSMART source code.

********************
 User Settings File
********************

The ``~/.chemsmart/usersettings.yaml`` file contains:

-  Project or account numbers required for HPC job submissions.
-  Email address for job notifications.
-  Environment variables for the licensed CSD Python API (``CCDC`` mapping), used to retrieve molecules by CCDC
   deposition number.

Example configuration:

.. code:: yaml

   PROJECT: 1234567  # Account number for SLURM
   EMAIL: user@example.com
   CCDC:
     CSDHOME: /Applications/CCDC

The bundled template ships placeholder folders (``/path/to/ccdc-software`` and ``/path/to/ccdc-data``); ``chemsmart
config ccdc --folder <CCDC_SOFTWARE_FOLDER>`` fills them in from your CCDC software folder. The other CSD environment
variables, and when they are needed, are described under *CCDC Database Integration* in :doc:`molecule-input-formats`.

The ``CCDC`` mapping lives here rather than in a server file because the CSD Python API is imported by the ``chemsmart``
process itself, not run as a job; see :ref:`where-program-settings-live`.

To request additional features, submit an issue on the `GitHub repository
<https://github.com/xinglong-zhang/chemsmart/issues>`_.
