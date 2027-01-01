############################
 Auxiliary Scripts Overview
############################

CHEMSMART includes auxiliary Python scripts for data management and electronic structure analysis. These scripts are
standalone utilities that complement the main CLI.

Available script categories:

-  **File Management**: Organize computational chemistry files
-  **Electronic Structure Analysis**: Extract and analyze properties from output files

See the following pages for detailed documentation:

-  :doc:`scripts-data-management`
-  :doc:`scripts-electronic-analysis`

.. _removed-scripts:

*****************
 Removed Scripts
*****************

These scripts were removed because ``chemsmart run`` does the same work:

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   -  -  Removed script
      -  Use instead
      -  Documentation

   -  -  ``get_thermochemistry.py``
      -  ``chemsmart run thermochemistry``
      -  :doc:`thermochemistry-analysis`

   -  -  ``structure_filter.py``
      -  ``chemsmart run grouper``
      -  :doc:`grouper-cli-options`

   -  -  ``file_converter.py``
      -  ``chemsmart run convert``
      -  :doc:`convert-cli-options`

   -  -  ``write_xyz.py``
      -  ``chemsmart run convert``
      -  :doc:`convert-cli-options`

Thermochemistry
===============

.. code:: bash

   # get_thermochemistry.py -f molecule.log
   chemsmart run thermochemistry -T 298.15 -f molecule.log

   # get_thermochemistry.py -f molecule.log -q
   chemsmart run thermochemistry -T 298.15 -f molecule.log -csg 100 -ch 100

   # get_thermochemistry.py -f molecule.log -qs
   chemsmart run thermochemistry -T 298.15 -f molecule.log -csg 100

   # get_thermochemistry.py -f molecule.log -qh
   chemsmart run thermochemistry -T 298.15 -f molecule.log -ch 100

   # get_thermochemistry.py -d . -ft log
   chemsmart run thermochemistry -T 298.15 -d . -t log -o thermochemistry.dat

The temperature (``-T``) is now required. Without ``-o``, each file gets its own ``.dat`` file.

.. warning::

   With ``-q`` or ``-qs``, versions since August 2025 of ``get_thermochemistry.py`` left the vibrational entropy out of
   ``T.qh-S`` and ``qh-G(T)``. Recalculate such values with ``chemsmart run thermochemistry``.

Structure Filtering
===================

.. code:: bash

   # structure_filter.py -d . -t log -g rmsd -v 0.5
   chemsmart run grouper -d . -t log -T 0.5 rmsd

The ``fingerprint`` strategy is now called ``tanimoto``. ``structure_filter.py`` ignored its threshold (``-v``), so the
groups may differ from earlier results.

File Conversion
===============

.. code:: bash

   # file_converter.py -f molecule.log
   # write_xyz.py -f molecule.log
   chemsmart run convert -i molecule.log

   # file_converter.py -d . -t log -o com -i
   chemsmart run convert -d . -t log --output-filetype com -z

   # write_xyz.py -f molecule.log -i : --no-single-files
   chemsmart run convert -i molecule.log -z

``chemsmart run convert`` writes the last structure, or with ``-z`` every structure to its own numbered file. Unlike
``write_xyz.py``, it cannot pick a structure by its index or write all structures to one file.
