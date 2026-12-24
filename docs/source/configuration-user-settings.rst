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
-  Email address for job notifications (optional; see `Email Notifications`_).
-  Environment variables for the licensed CSD Python API (``CCDC`` mapping), used to retrieve molecules by CCDC
   deposition number.

Example configuration:

.. code:: yaml

   PROJECT: 1234567         # project or account number (PBS, SLURM and LSF)
   EMAIL: user@example.com  # your own address, for job notifications (PBS and SLURM)
   CCDC:
     CSDHOME: /Applications/CCDC/ccdc-software

The bundled template writes the CCDC installation folder as ``/path/to/CCDC``; ``chemsmart config ccdc --folder
<CCDC_FOLDER>`` replaces it with yours (e.g. ``/Applications/CCDC`` above). The other CSD environment variables, and
when they are needed, are described under *CCDC Database Integration* in :doc:`molecule-input-formats`.

The ``CCDC`` mapping lives here rather than in a server file because the CSD Python API is imported by the ``chemsmart``
process itself, not run as a job; see :ref:`where-program-settings-live`.

Settings that newer versions of CHEMSMART add to the template are not in an existing file. ``chemsmart update server``
adds the missing ones as comments, without changing your settings; uncomment and edit those you need.

Email Notifications
===================

No email address is set by default: the ``EMAIL`` line in the bundled template is commented out. To receive job
notifications at your own address, open ``~/.chemsmart/usersettings.yaml``, remove the ``##`` in front of ``EMAIL`` and
enter the address:

.. code:: yaml

   EMAIL: user@example.com

``chemsmart sub`` then adds the address to the job scripts it writes:

-  **SLURM:** an email when a job ends or fails.
-  **PBS/Torque:** an email when a job starts, ends or is aborted.
-  **LSF:** ``EMAIL`` is not used.

For batch array jobs, SLURM sends one email for the whole array and PBS sends none.

To stop the emails, comment the line out again. On PBS, also remove ``#PBS -m abe`` from ``EXTRA_SCHEDULER_DIRECTIVES``
in your server file (see :doc:`configuration-server-settings`) if it is there, as in the bundled ``PBS.yaml``. It asks
for emails even when ``EMAIL`` is not set, and PBS then normally sends them to your account on the cluster.

.. note::

   Older versions of the template had the placeholder ``EMAIL: abc@gmail.com`` switched on. If your file still has it,
   replace it with your own address or comment it out, so that notifications are not sent to someone else.

To request additional features, submit an issue on the `GitHub repository
<https://github.com/xinglong-zhang/chemsmart/issues>`_.
