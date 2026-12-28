#########################################
 Installation for Windows Using Git Bash
#########################################

This guide covers installing CHEMSMART on Windows using Git Bash.

********************
 Create Environment
********************

#. Install the required software:

   -  **Conda**: Install either Anaconda3 or Miniconda3 for Windows from the `conda installation guide
      <https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html>`_.
   -  **Git**: Install Git from https://git-scm.com/downloads (Git Bash is included).
   -  **Chocolatey**: Install from https://chocolatey.org/install to enable ``make`` support.

.. note::

   Ensure the environment variables for Git and Conda are added correctly.

2. Open Git Bash and install ``make``:

   .. code:: bash

      choco install make

#. Clone the repository:

   .. code:: bash

      git clone https://github.com/xinglong-zhang/chemsmart.git

#. Initialize conda for Git Bash in the Anaconda prompt:

   .. code:: bash

      conda init bash

#. Create the conda environment:

   .. code:: bash

      cd chemsmart
      conda env create -f environment.yml

.. note::

   ``environment.yml`` does **not** install ``crest`` automatically on native Windows (conda-forge has no ``win-64``
   build). ``xtb`` is installed. You can still use CREST on Windows by installing manually — for example from
   precompiled binaries or by compiling from source; see the `CREST installation guide
   <https://crest-lab.github.io/crest-docs/page/installation>`_ — then ensure ``crest`` is on ``PATH`` or set
   ``EXEFOLDER`` in the server YAML.

#. Activate the environment:

   .. code:: bash

      conda activate chemsmart

.. note::

   You may need to run ``conda init`` first on Windows.

*******************
 Make Installation
*******************

#. Install the package and dependencies:

   .. code:: bash

      make install

#. For developers, install additional packages:

   .. code:: bash

      make install-dev

*********************
 Configure CHEMSMART
*********************

Run the ``make configure`` command to set up the ``~/.chemsmart`` templates and register the ``chemsmart`` command in
your Git Bash environment:

.. code:: bash

   make configure

What ``make configure`` does on Git Bash:

#. **Copies templates** — copies the bundled ``.chemsmart`` configuration templates to ``~/.chemsmart``.

#. **Updates project templates** — adds missing project directories and files from newer bundled templates, and copies
   the ``server`` folder and ``usersettings.yaml`` if they are missing, without overwriting existing or user-created
   files. A newly copied ``server`` folder is configured for your machine (CHEMSMART exports and conda paths), as
   ``chemsmart config server`` does.

#. **Updates** ``~/.bashrc`` — writes CHEMSMART environment exports: for editable / source-checkout installs (``make
   install-dev``), it exports the checkout directory, ``chemsmart/cli`` and ``chemsmart/scripts`` on ``PATH`` together
   with ``PYTHONPATH``; for standard ``site-packages`` installs (``make install``), ``PYTHONPATH`` is omitted (only the
   ``chemsmart/scripts`` ``PATH`` entry is written) and the ``chemsmart`` command is available after running ``conda
   activate chemsmart``.

#. **Prompts for software paths** — after setting up the shell environment, ``make configure`` interactively asks for
   the installation folders of the following software:

   -  Gaussian g16
   -  ORCA
   -  NCIPLOT
   -  CCDC installation folder (e.g. ``~/CCDC``, containing ``ccdc-software`` and ``ccdc-data``)

   Press **Enter** to skip any prompt you don't need. The software paths are written to ``~/.chemsmart/server/*.yaml``;
   the CCDC folder replaces the ``/path/to/CCDC`` placeholder in ``~/.chemsmart/usersettings.yaml``, as ``chemsmart
   config ccdc --folder <CCDC_FOLDER>`` does. A CCDC folder that does not exist or has no ``ccdc-software`` is reported
   and skipped. These prompts use Python's ``click.prompt()`` and work correctly on all platforms.

   Type Windows folders as you normally would, e.g. ``C:\Program Files\g16`` or ``C:/Program Files/g16``; spaces and
   backslashes are kept. Even so, folders without spaces are strongly recommended (e.g. ``C:\programs\g16`` rather than
   ``C:\Program Files\g16``). The SCRATCH folder in particular must not contain spaces, because it is also written into
   ``export SCRATCH=...`` shell lines. See :ref:`config-paths` for editing paths in the YAML files by hand.

#. **Configures the conda path** — auto-detects the conda installation in use and, when ``chemsmart config server`` sets
   up a new ``~/.chemsmart/server`` folder, writes it into the copied YAML files. To update the CHEMSMART exports and
   conda paths of existing server YAML files, run ``chemsmart update server``. Do this too if you used ``make install``
   with an older version: it removes the old ``PYTHONPATH`` export of ``site-packages``, which can break other Python
   environments. If conda is not found, a message is logged — add conda to your PATH and re-run ``chemsmart update
   server``.

#. **Automatically sources** ``~/.bashrc`` — after writing to ``~/.bashrc``, ``make configure`` automatically runs ``.
   ~/.bashrc`` so that ``chemsmart`` is active for the rest of the current make session.

.. note::

   ``make configure`` sources ``~/.bashrc`` inside its own sub-shell process. Because a child process cannot export
   environment changes back to its parent, your **current** Git Bash terminal is *not* automatically updated. You must
   run ``source ~/.bashrc`` manually in your own terminal, or open a new Git Bash window.

After ``make configure`` completes, the ``chemsmart`` command is available immediately in any **new** terminal. To
activate it in your **current** Git Bash session without opening a new one, run:

.. code:: bash

   source ~/.bashrc

After this, you can verify the installation:

.. code:: bash

   chemsmart --version

or

.. code:: bash

   chemsmart --help

.. note::

   If ``~/.bashrc`` already contains a CHEMSMART section (i.e. ``make configure`` has been run before), it will *not* be
   modified again to avoid duplicate entries.

.. tip::

   If you prefer to use the Anaconda or Miniconda PowerShell Prompt instead of Git Bash, see
   :doc:`installation-windows-powershell`.
