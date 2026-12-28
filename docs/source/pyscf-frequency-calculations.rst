################################
 Frequency Calculations (PySCF)
################################

This page covers Hessian and harmonic frequency calculations using PySCF.

Frequencies are controlled by ``freq`` in the ``gas`` section of the project YAML. They can be taken as part of an
optimization, or as a separate job on a geometry you already have.

**********************************
 Frequencies with an Optimization
**********************************

With ``freq: True`` in the ``gas`` section, an ``opt`` job runs the Hessian immediately after the geometry converges, in
the same process:

.. code:: yaml

   gas:
     functional: b3lyp
     basis: def2-svp
     freq: True
     density_fit: True
     defgrid: defgrid2
     scf_tol: 1.0e-9
     opt_solver: geometric

One command then gives both the optimized structure and its frequencies:

.. code:: bash

   chemsmart sub pyscf -p test -f molecule.xyz -c 0 -m 1 opt

This is the cheaper route, since the converged wavefunction is still in memory when the Hessian starts. Turn ``freq``
off when you only want the geometry, for example while screening conformers.

********************
 Standalone Hessian
********************

Compute the Hessian and harmonic frequencies on a geometry that is already optimized.

.. code:: bash

   chemsmart sub [OPTIONS] pyscf [PYSCF_OPTIONS] hess

The ``hess`` job reads the same ``gas`` section as ``opt``.

Basic Usage
===========

Frequency calculation on a structure you already trust:

.. code:: bash

   chemsmart sub pyscf -p test -f optimized.xyz -c 0 -m 1 hess

Frequencies at a tighter grid than the project specifies:

.. code:: bash

   chemsmart sub pyscf -p test -f optimized.xyz -c 0 -m 1 --defgrid defgrid3 hess

Frequencies are reported in cm⁻¹, with imaginary modes kept as negative values, so a minimum has none and a transition
state has exactly one. The results file also stores the Hessian, the normal modes, the reduced masses, and the force
constants.

.. warning::

   ``hess`` uses the geometry it is given and does not optimize it first. A Hessian evaluated away from a stationary
   point is not a meaningful vibrational analysis. Run ``hess`` on a converged structure.

*****************************
 Using an Optimized Geometry
*****************************

To take frequencies on an existing optimization, point ``hess`` at its result.

Optimize first:

.. code:: bash

   chemsmart sub pyscf -p test -f molecule.xyz -c 0 -m 1 opt

Then run the frequency job on that output:

.. code:: bash

   chemsmart sub pyscf -p test -f molecule_opt_gas_phase.out hess

The result supplies the geometry, charge, and multiplicity. The level of theory comes from the ``gas`` section of the
project YAML, and an option given on the command line, such as ``-x``, replaces that setting. Use the same project and
options as the optimization: CHEMSMART logs a warning if the level differs from the result, because the optimized
geometry is then not a stationary point at the new level, or if the result is not a converged optimization.

The ``.h5`` file can be given instead of the ``.out``. CHEMSMART reads the geometry from the ``.h5`` either way, so
giving the ``.out`` requires the two files to stay in the same directory. See :doc:`pyscf-results`.

Pass the result of a ``hess`` job, or of an ``opt`` with ``freq: True``, to the ``thermochemistry`` command for
enthalpies, entropies, and Gibbs free energies:

.. code:: bash

   chemsmart run thermochemistry -T 298.15 -f molecule_opt_gas_phase.out

See :doc:`thermochemistry-analysis`.
