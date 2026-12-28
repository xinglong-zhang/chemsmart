##################################
 Installation for Linux and macOS
##################################

This guide covers installing CHEMSMART on Linux and macOS systems.

********************
 Create Environment
********************

We recommend using conda to manage the packages required by CHEMSMART. Either Anaconda3 or Miniconda3 may be installed.
See the `conda installation guide <https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html>`_ for
more information.

#. Clone the repository:

   .. code:: bash

      git clone https://github.com/xinglong-zhang/chemsmart.git

#. Change to the ``chemsmart`` directory and create the environment:

   .. code:: bash

      cd chemsmart
      make env

   This creates a conda environment named ``chemsmart`` with all required Python packages. The environment also installs
   the ``xtb`` and ``crest`` command-line executables from conda-forge.

   If conda is not installed, you can use virtualenv instead:

   .. code:: bash

      make env USE_CONDA=false

   or:

   .. code:: bash

      make virtualenv

   However, using conda is recommended.

   .. tip::

      Run ``make help`` to see all available make targets.

3. Activate the conda environment:

   .. code:: bash

      conda activate chemsmart

*******************
 Make Installation
*******************

#. Install the package and dependencies:

   .. code:: bash

      make install

#. For developers, install additional packages (dev, test, docs):

   .. code:: bash

      make install-dev

*********************
 Configure CHEMSMART
*********************

Run the ``make configure`` command to set up the ``~/.chemsmart`` templates and register the ``chemsmart`` command in
your shell environment:

.. code:: bash

   make configure

What ``make configure`` does on Linux and macOS:

#. **Copies templates** — copies the bundled ``.chemsmart`` configuration templates to ``~/.chemsmart``.

#. **Updates project templates** — adds missing project directories and files from newer bundled templates, and copies
   the ``server`` folder and ``usersettings.yaml`` if they are missing, without overwriting existing or user-created
   files. A newly copied ``server`` folder is configured for your machine (CHEMSMART exports and conda paths), as
   ``chemsmart config server`` does.

#. **Updates your shell rc file** — writes CHEMSMART environment exports to ``~/.bashrc`` (bash) or ``~/.zshrc`` (zsh):
   for editable / source-checkout installs (``make install-dev``), it exports the checkout directory, ``chemsmart/cli``
   and ``chemsmart/scripts`` on ``PATH`` together with ``PYTHONPATH``; for standard ``site-packages`` installs (``make
   install``), ``PYTHONPATH`` is omitted (only the ``chemsmart/scripts`` ``PATH`` entry is written) and the
   ``chemsmart`` command is available after running ``conda activate chemsmart``.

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

#. **Configures the conda path** — auto-detects the conda installation in use and, when ``chemsmart config server`` sets
   up a new ``~/.chemsmart/server`` folder, writes it into the copied YAML files. To update the CHEMSMART exports and
   conda paths of existing server YAML files, run ``chemsmart update server``. Do this too if you used ``make install``
   with an older version: it removes the old ``PYTHONPATH`` export of ``site-packages``, which can break other Python
   environments. If conda is not found, a message is logged — add conda to your PATH and re-run ``chemsmart update
   server``.

#. **Automatically sources your shell config** — after writing the ``export`` lines, ``make configure`` sources every
   shell rc file that exists (``~/.bashrc``, ``~/.zshrc``, ``~/.profile``) so that ``chemsmart`` is active for the rest
   of the current make session, regardless of which file CHEMSMART wrote to.

.. note::

   ``make configure`` sources the rc files inside its own sub-shell process. Because a child process cannot export
   environment changes back to its parent, your **current** terminal session is *not* automatically updated. You must
   run the ``source`` command below in your own terminal, or open a new terminal window.

After ``make configure`` completes, the ``chemsmart`` command is available immediately in any **new** terminal. To
activate it in your **current** terminal without opening a new one, run the command for your shell:

.. code:: bash

   source ~/.bashrc   # bash
   # or
   source ~/.zshrc    # zsh
   # or
   source ~/.profile  # sh / other

Then verify the installation:

.. code:: bash

   chemsmart --version

or

.. code:: bash

   chemsmart --help

.. note::

   If ``~/.bashrc`` (or ``~/.zshrc``) already contains a CHEMSMART section (i.e. ``make configure`` has been run
   before), it will *not* be modified again to avoid duplicate entries.
