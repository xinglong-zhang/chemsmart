######################
 Structure Generation
######################

The ``iterate`` command builds molecular libraries by attaching substituents to selected sites on one or more skeleton
molecules. It enumerates the requested substitution patterns, optimizes each attached structure with RDKit ETKDGv3 or
Joint Lagrange Geometry Optimization (JLGO), and writes the successful structures as XYZ files.

For the complete command-line option reference, see :doc:`Iterate CLI Options <iterate-cli-options>`.

*************
 Quick Start
*************

Generate an annotated YAML template, edit its molecule paths and attachment sites, and then run it:

.. code:: bash

   # Generate iterate_template.yaml
   chemsmart run iterate yaml -g

   # Generate structures with the default ETKDG algorithm
   chemsmart run iterate yaml -f iterate_template.yaml -o results

   # Write per-structure XYZ entries into a ZIP archive using four worker processes
   chemsmart run --num-cores 4 iterate yaml -f iterate_template.yaml \
       --output-mode zip -o ./library

The command has an input-format layer (currently ``yaml`` or ``direct``) and an optional algorithm subcommand (``etkdg``
or ``jlgo``):

.. code:: text

   chemsmart run iterate yaml -f CONFIG.yaml [YAML_OPTIONS] \
       [ALGORITHM [ALGORITHM_OPTIONS]]

   chemsmart run iterate direct [DIRECT_INPUT_OPTIONS] [INPUT_OPTIONS] \
       [ALGORITHM [ALGORITHM_OPTIONS]]

If the algorithm subcommand is omitted, YAML input uses the algorithm in the YAML ``algorithm`` block. If neither is
provided, ETKDG is used. Direct input has no YAML algorithm block, so it uses ETKDG unless an algorithm subcommand is
provided.

********************
 Configuration File
********************

The ``-f`` file is a YAML manifest containing molecule paths and attachment rules. Relative molecule paths are resolved
relative to the YAML file, not the directory from which the command is run. For supported molecule file formats, see
:doc:`Molecule Input Formats <molecule-input-formats>`.

The following example allows ``Me`` and ``OH`` to be placed at either of two sites on one skeleton:

.. code:: yaml

   skeletons:
     - file_path: "benzene.xyz"
       label: "benzene"
       skeleton_indices: "1-6"
       slots:
         - group: 1
           link_indices: "1,3"

   substituents:
     - file_path: "methane.xyz"
       label: "Me"
       link_index: 1
       groups: [1]
     - file_path: "water.xyz"
       label: "OH"
       link_index: 1
       groups: [1]

   algorithm:
     name: jlgo

Each of the two sites has three choices: keep the original branch, attach ``Me``, or attach ``OH``. The all-original
choice is excluded, so this example generates ``3² - 1 = 8`` combinations: four single substitutions and four double
substitutions.

Direct input
============

The ``direct`` input layer accepts the skeleton/substituent manifest through command-line options instead of a YAML
file. It converts the ordered options to the same standard Iterate configuration used by YAML input.

.. code:: bash

   noglob chemsmart run iterate direct \
      -skf ./a.gjf -skg [[1,2,3],[4,5,6]] \
      -skf ./b.gjf -skg [1,2,3,4,5,6] \
      -subf ./Me.gjf -subi 1 -subg [1,2] \
      -subf ./OH.gjf -subi 1 -subg [3] \
      -cm global \
      etkdg --num-conformers 20

``-skg [1,2,3]`` is the flat ``link_index`` shorthand and consumes one implicit group. ``-skg [[1,2],[3,4]]`` defines
explicit slots; the direct input adapter assigns their group numbers automatically. ``-subg`` lists the global groups a
substituent can fill, so ``-subg [1,3]`` makes that substituent available to groups 1 and 3.

Group numbers are assigned globally in skeleton input order. Flat ``-skg`` values consume one group; each nested slot
consumes one group. Optional ``-skl`` and ``-subl`` labels are not inferred from file stems. When omitted, or when the
placeholder ``none`` is used, Iterate keeps the existing defaults: ``skeleton1``, ``skeleton2`` ... and
``substituent1``, ``substituent2`` ...

Shell quoting matters only before Click receives the arguments. Bash usually passes square-bracket list values directly.
zsh expands square brackets as globs, so quote list arguments or prefix the command with ``noglob``. Click still
receives the literal list string, for example ``[[1,2,3],[4,5,6]]``.

To bound the number of substituted sites in each generated combination, use the CLI-only
``-mins/--min-substituted-sites``, ``-maxs/--max-substituted-sites`` or ``-es/--exact-substituted-sites`` options:

.. code:: bash

   chemsmart run iterate yaml -f config.yaml -mins 2
   chemsmart run iterate yaml -f config.yaml -maxs 2
   chemsmart run iterate yaml -f config.yaml -mins 2 -maxs 3
   chemsmart run iterate yaml -f config.yaml -es 2

When omitted, ``-mins`` defaults to ``1`` and ``-maxs`` is ``unlimited`` (passing ``-maxs 0`` is also treated as
unlimited). ``-es k`` selects combinations with exactly ``k`` substituted sites and cannot be combined with ``-mins`` or
``-maxs`` (including ``-maxs 0``). Passing ``-mins`` greater than a finite ``-maxs`` (``> 0``) is rejected as a CLI
usage error. These values belong to the command line only; none of them is supported in the YAML manifest or the YAML
template.

Skeleton entries
================

Each entry under ``skeletons`` accepts:

``file_path``
   Path to the skeleton molecule. This field is required.

``label``
   Identifier used in combination labels and ZIP archive entry filenames. Labels are optional, but explicit, unique
   labels are recommended. A label must contain only characters accepted for safe filenames.

``link_index`` or ``slots``
   The skeleton attachment sites. Every skeleton must define exactly one of these forms. Atom indices are 1-based.

``skeleton_indices``
   Optional 1-based indices identifying the skeleton core during branch preprocessing. They help distinguish core atoms
   from branches to remove at the selected attachment sites; they do not mean that all other atoms are unconditionally
   discarded. Every attachment atom must be included.

Substituent entries
===================

Each entry under ``substituents`` accepts:

``file_path``
   Path to the substituent molecule. This field is required.

``label``
   Identifier used in combination labels and ZIP archive entry filenames. The same filename-safety and uniqueness rules
   as skeleton labels apply.

``link_index``
   The single 1-based atom that bonds to the skeleton. A substituent needs one attachment atom to participate in
   generation.

``groups``
   One or more group numbers that the substituent may fill. This field is required for YAML input. A substituent can be
   made available to several groups, for example ``groups: [1, 2]``.

Index formats
=============

``link_index``, ``link_indices`` and ``skeleton_indices`` accept the following forms:

-  an integer: ``1``;
-  a list of integers: ``[1, 5]``;
-  a comma-separated string: ``"1,5"``;
-  a range string: ``"1-5,8"``.

All indices are 1-based. Duplicate attachment sites within one field are rejected during configuration validation. Each
generated combination assigns at most one substituent to each skeleton position.

*********************************
 Attachment Groups and Expansion
*********************************

Groups determine which substituents are candidates for which skeleton sites. Group numbers are global across the entire
YAML file, contiguous, and start at 1:

-  a skeleton using ``link_index`` occupies one implicit group;
-  a skeleton using ``slots`` occupies one group per slot.

For example, if the first skeleton uses ``link_index`` and the second has two slots, their group numbers are 1 and then
2--3 respectively. Every substituent's ``groups`` values must refer to groups defined by the skeletons.

``link_index`` shorthand
========================

``link_index`` is convenient for a single-site screen or for defining one implicit group of skeleton sites:

.. code:: yaml

   skeletons:
     - file_path: "core.xyz"
       label: "core"
       link_index: "1,3"

   substituents:
     - file_path: "methyl.xyz"
       label: "Me"
       link_index: 1
       groups: [1]
     - file_path: "hydroxyl.xyz"
       label: "OH"
       link_index: 1
       groups: [1]

All link atoms in one ``link_index`` field belong to the same automatically assigned implicit group and participate in
one combination expansion. The example above therefore gives each site three choices: keep the original branch, attach
``Me`` or attach ``OH``. The all-original choice is excluded, so two sites generate ``3² - 1 = 8`` structures, including
single- and double-substituted structures.

Single-value ``link_index`` is the one-site special case of the same rule. Use explicit ``slots`` when different groups
of sites need different substituent pools or different ``independent``/``global`` cross-combination behavior.

Explicit slots
==============

A slot contains one group number and one or more skeleton positions:

.. code:: yaml

   skeletons:
     - file_path: "core.xyz"
       label: "core"
       slots:
         - group: 1
           link_indices: "1,3"
         - group: 2
           link_indices: "8"

All positions within one slot are expanded together. In the first slot above, positions 1 and 3 therefore participate in
the same Cartesian product. The second slot can use a different set of substituents through group 2.

Combination modes
=================

``-cm/--combination-mode`` controls whether *different explicit slots* are cross-combined. Each position always has an
implicit "keep the original branch" choice, and the all-original result is excluded.

Suppose slot ``R1`` has candidates ``A`` and ``B``, and slot ``R2`` has candidate ``C``:

``independent`` (default)
   Expand each slot separately and take the union. This gives three structures: ``R1=A``, ``R1=B`` and ``R2=C``. If a
   single slot contains several positions, those positions are still expanded together.

``global``
   Combine all slots in one Cartesian product. This gives five structures: the three single substitutions plus
   ``R1=A/R2=C`` and ``R1=B/R2=C``.

For skeletons using ``link_index`` instead of explicit ``slots``, all listed link atoms form one implicit group and one
virtual slot. ``independent`` and ``global`` therefore produce the same combination set for that skeleton, and both
modes allow multi-site substitutions within the implicit group.

``-mins/--min-substituted-sites``, ``-maxs/--max-substituted-sites`` and ``-es/--exact-substituted-sites`` count the
non-empty assignments in each generated combination. In ``independent`` mode the bounds apply within the current
independently expanded slot/group. In ``global`` mode they apply across all slots/groups participating in the current
skeleton's combination, so with ``-maxs 2`` or ``-es 2`` the two assignments may come from one group or from two
different groups. The bounds are evaluated separately for each skeleton in the YAML file. If a skeleton or slot has
fewer available attachment sites than ``-mins``, it is skipped with a warning while remaining skeletons/slots continue;
if no combinations remain overall, Iterate logs a warning and writes a normal 0-combination report.

.. code:: bash

   chemsmart run iterate yaml -f config.yaml -maxs 2 jlgo
   chemsmart run iterate yaml -f config.yaml -es 2 jlgo

.. important::

   ``--combination-mode`` controls whether different explicit slots are cross-combined. It does not split a multi-value
   ``link_index`` into several groups; a skeleton with ``link_index`` still occupies one implicit group.

.. note::

   ``min_substituted_sites``, ``max_substituted_sites`` and ``exact_substituted_sites`` are intentionally not YAML
   fields. If any of them appears at the top level, in ``algorithm``, in a skeleton entry or in a substituent entry, the
   existing unknown-key validation rejects the configuration.

*********************
 Algorithm Selection
*********************

ETKDG (default)
===============

The ``etkdg`` algorithm uses RDKit ETKDGv3 distance-geometry embedding. In the default local mode, the processed
skeleton atoms are fixed while the attached substituent atoms are embedded. Global mode re-embeds the complete combined
molecule. ETKDG is used when neither the YAML file nor the CLI selects an algorithm explicitly.

Algorithm options can be declared in YAML:

.. code:: yaml

   algorithm:
     name: etkdg
     options:
       use_global_optimization: false
       num_conformers: 10
       random_seed: 42

They can also be supplied through an algorithm subcommand:

.. code:: bash

   chemsmart run iterate yaml -f config.yaml etkdg \
       --num-conformers 10 --random-seed 42

Explicit CLI algorithm options take precedence over YAML options. See :doc:`Iterate CLI Options <iterate-cli-options>`
for all names, defaults and validation rules.

JLGO
====

Joint Lagrange Geometry Optimization (``jlgo``) places all substituents in a combination through a joint 6K-dimensional
optimization, where K is the number of attached substituents. It keeps each linking atom on its bond sphere while
minimizing steric clashes. Single- and multi-substituent structures use the same joint optimization path.

Because ETKDG is the built-in default, select JLGO explicitly on the CLI:

.. code:: bash

   chemsmart run iterate yaml -f config.yaml jlgo

JLGO can also be selected in the YAML file:

.. code:: yaml

   algorithm:
     name: jlgo
     options:
       use_adaptive_sampling: true
       max_starts: 8

*************************
 Execution and Debugging
*************************

The top-level ``-n/--num-cores`` option sets both the available core count and the maximum number of Iterate worker
processes. When omitted, the selected server's configured core count is used. ``-t/--timeout`` sets the timeout in
seconds for each combination, not for the entire run.

Like other CHEMSMART Jobs, Iterate runs through the generic ``Job.run()`` pathway. Detailed progress and final
combination statistics are written to the run report rather than presented by an Iterate-specific terminal progress
interface.

For development diagnostics, enable the existing top-level debug flag:

.. code:: bash

   chemsmart run --debug iterate yaml -f config.yaml

Debug mode exposes detailed Iterate worker logs and RDKit warnings. Failure details are recorded in the run report in
normal mode.

********************
 Outputs and Report
********************

Structure output
================

By default (``--output-mode merged``), successful structures are written to one multi-structure XYZ file named
``<configuration_stem>_iterate.xyz``. Each structure's XYZ comment line contains its combination label, for example
``benzene_1Me_3OH``.

With ``--output-mode zip``, successful structures are written into one deflated ZIP archive named
``<configuration_stem>_iterate.zip`` containing ``<combination_label>.xyz`` entries in combination order.

In either mode, the output path or stem can be overridden with ``-o/--outputfile``. Extensionless paths automatically
receive ``.xyz`` in ``merged`` mode or ``.zip`` in ``zip`` mode; passing an extension that conflicts with the selected
output mode is rejected as a CLI usage error.

The generated atom ordering consists of the processed skeleton followed by the attached substituent blocks. XYZ stores
elements, coordinates and the combination label; it does not encode molecular charge or multiplicity.

If zero structures are generated (for example when all combinations fail or site bounds prune every combination),
``iterate`` does not create an empty ``.xyz`` or ``.zip`` file. When rerunning over an existing output or report file
(including a clean 0-combination rerun that replaces a previous structure output), pre-existing files are automatically
moved into a timestamped backup folder ``bk.<timestamp>/`` next to the run report before new outputs are committed. In a
partially successful completed run, successful structures are kept and the report records an error termination.

Run report
==========

After YAML parsing and validation succeeds and the runner starts, ``iterate`` attempts to write a Gaussian-log-style
plain-text report named ``<config_stem>_iterate.out``. For example, ``123.yaml`` produces ``123_iterate.out``. The
report is placed beside the ``.xyz`` or ``.zip`` output file, or in the current directory when no output directory
component is specified.

The report records the configuration fingerprint, input entries, resolved algorithm options, combination counts,
per-combination results, input/execution/timeout/write failures, output path and final statistics. It ends with one of:

.. code:: text

   Normal termination of CHEMSMART Iterate at <time>.
   Error termination of CHEMSMART Iterate at <time>.

Configuration and usage errors (exit code 2) occur before the runner starts and do not produce a run report. Reports for
an unexpected internal error or SIGINT are best effort, and report writing can itself fail.

*******************************
 Report Status and Error Codes
*******************************

A run terminates normally only when every requested combination and output write succeeds. A partially successful run is
an error termination, but its successfully delivered structures are retained.

The report records an internal status of ``0`` for normal termination, ``1`` for runtime error termination, or ``130``
for an interrupted run. When a run finishes with a non-zero status, ``IterateJob`` raises ``IterateExecutionError`` so
``chemsmart run iterate`` exits non-zero after writing the report. CLI usage or YAML configuration errors still fail
before molecule generation with Click exit code ``2`` and do not create an Iterate run report.

The report can list several error codes when several failure types occur:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   -  -  Error code
      -  Meaning
   -  -  ``ITR-INPUT-001``
      -  Input molecule load error before combination execution.
   -  -  ``ITR-EXEC-001``
      -  Combination preprocessing or algorithm execution failure.
   -  -  ``ITR-TIMEOUT-001``
      -  Combination execution timeout.
   -  -  ``ITR-WRITE-001``
      -  Structure output write failure.
   -  -  ``ITR-INTERNAL-001``
      -  Unexpected internal error.
   -  -  ``ITR-INTERRUPTED-001``
      -  Run interrupted by the user.

**********
 Examples
**********

.. code:: bash

   # Merged output with the default ETKDG algorithm
   chemsmart run iterate yaml -f config.yaml -o results

   # Cross-combine explicit slots and write per-structure XYZ entries into a ZIP archive
   chemsmart run --num-cores 4 iterate yaml -f config.yaml -cm global \
       --output-mode zip -o ./library

   # ETKDG local embedding with a fixed random seed
   chemsmart run iterate yaml -f config.yaml etkdg --random-seed 42

   # ETKDG global embedding
   chemsmart run iterate yaml -f config.yaml etkdg --global

   # Select JLGO instead of the default ETKDG algorithm
   chemsmart run iterate yaml -f config.yaml jlgo

For all common and algorithm-specific options, see :doc:`Iterate CLI Options <iterate-cli-options>`.
