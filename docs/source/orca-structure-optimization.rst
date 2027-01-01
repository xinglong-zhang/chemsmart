###############################
 Structure Optimization (ORCA)
###############################

This page covers geometry optimization and single point calculations using ORCA.

***********************
 Geometry Optimization
***********************

Find the minimum energy structure by adjusting atomic positions.

.. code:: bash

   chemsmart sub [OPTIONS] orca [ORCA_OPTIONS] opt [SUBCMD_OPTIONS]

Optimization Options
====================

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   -  -  Option
      -  Type
      -  Description

   -  -  ``-f, --freeze-atoms``
      -  string
      -  Atom indices to freeze (1-based indexing)

   -  -  ``-i, --invert-constraints/--no-invert-constraints``
      -  bool
      -  Invert frozen atom constraints (default: disabled)

Basic Usage
===========

Standard geometry optimization:

.. code:: bash

   chemsmart sub orca -p project -f input.xyz -c 0 -m 1 opt

Optimization with frozen atoms:

.. code:: bash

   chemsmart sub orca -p project -f molecule.xyz -c 0 -m 1 opt -f 1,2,3

Optimization with inverted constraints:

.. code:: bash

   chemsmart sub orca -p project -f molecule.xyz -c 0 -m 1 opt -f 1,2,3 -i

Reading the Optimized Geometry
==============================

After an optimization converges, ORCA takes one more small step and evaluates the energy at that final geometry, without
printing forces. CHEMSMART uses this final geometry when the output is the input of another job. It is the last
structure (``-i -1``, the default), and the last geometry with forces is the one before it. If the two are practically
the same, they count as one structure.

***************************
 Single Point Calculations
***************************

Compute energy and properties at a fixed geometry.

If the input is the output of an optimization or a transition-state search, its number of frequencies, including
imaginary ones, is checked first; use ``sp --no-checks-on-frequencies`` to skip this (see :ref:`frequency-check`).

.. code:: bash

   chemsmart sub [OPTIONS] orca [ORCA_OPTIONS] sp

Basic Usage
===========

Standard single point calculation:

.. code:: bash

   chemsmart sub orca -p project -f input.xyz -c 0 -m 1 sp
