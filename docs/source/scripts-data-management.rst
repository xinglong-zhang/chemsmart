#################
 File Management
#################

This page documents file management scripts for organizing computational chemistry files, and how to convert them.

**************************
 File Organization Script
**************************

The ``file_organizer.py`` script organizes computational chemistry output files based on an Excel spreadsheet. It
creates folders, renames files, and moves them to their corresponding directories.

For this script, ``-t/--filetype`` is only a filename-suffix filter. It matches extensions such as ``.log`` or ``.out``
and does not inspect file contents or detect whether a file came from Gaussian, ORCA, or another program.

Usage
=====

.. code:: text

   file_organizer.py [-d path/to/directory] [-f excel_file] [-t filetype]
                     [-n sheet_name] [-c columns] [-s skip_row(s)]
                     [-r organize_row(s)] [--keep-default-na|--no-keep-default-na]

Options
=======

.. list-table::
   :header-rows: 1
   :widths: 20 10 70

   -  -  Option
      -  Type
      -  Description

   -  -  ``-d, --directory``
      -  string
      -  Directory containing files to organize (default: current directory)

   -  -  ``-f, --filename``
      -  string
      -  Excel file with metadata (required)

   -  -  ``-t, --filetype``
      -  string
      -  File extension to organize (default: log). This is suffix-based only; the script does not parse file content.

   -  -  ``-n, --name``
      -  string
      -  Excel sheet name (required)

   -  -  ``-c, --cols``
      -  string
      -  Column range for metadata (default: B:D)

   -  -  ``-s, --skip``
      -  int
      -  Rows to skip at start

   -  -  ``-r, --row``
      -  int
      -  Number of rows to process

   -  -  ``--keep-default-na/--no-keep-default-na``
      -  bool
      -  Include default NaN values when reading Excel

Example
=======

Organize conformer files based on an Excel spreadsheet:

.. code:: bash

   file_organizer.py -f test.xlsx -n co2 -c B:D -s 2 -r 45

This skips the first 2 rows and processes up to 45 rows. The script:

#. Creates target folders if they don't exist
#. Copies files with new names to the target folders
#. Preserves original files

If you set ``-t out``, the script will organize every ``.out`` file that matches the spreadsheet mapping, regardless of
whether the file was created by Gaussian, ORCA, or another tool.

.. image:: _static/file_organizer_example.png
   :width: 700
   :align: center

*****************
 File Conversion
*****************

Use ``chemsmart run convert`` to convert structure files:

.. code:: bash

   chemsmart run convert -i molecule.pdb
   chemsmart run convert -i molecule.pdb -o .mol2
   chemsmart run convert -d /path/to/dir -t log --output-filetype xyz

See :doc:`convert-cli-options` and :doc:`molecule-input-formats` for convert options, supported formats, and the Open
Babel write fallback for non-native output types.

It replaces the ``file_converter.py`` and ``write_xyz.py`` scripts. See :ref:`removed-scripts` for the matching options.
