#####################
 Iterate CLI Options
#####################

This page documents the CLI options available for the ``iterate`` command.

*************************
 Basic Command Structure
*************************

The ``iterate`` command is organized into two independent layers:

#. **Input format layer** — how the skeletons/substituents are provided. This is selected with a subcommand of
   ``iterate`` (currently ``yaml`` or ``direct``).
#. **Algorithm layer** — how substituent positions are optimized. This is selected with an *optional* algorithm
   subcommand of the input command (``etkdg``, ``jlgo``).

.. code:: bash

   chemsmart run [--num-cores N] iterate yaml -f <CONFIG_FILE> [INPUT_OPTIONS] \
      [ALGORITHM [ALGORITHM_OPTIONS]]

   chemsmart run [--num-cores N] iterate direct [DIRECT_INPUT_OPTIONS] [INPUT_OPTIONS] \
    [ALGORITHM [ALGORITHM_OPTIONS]]

If no algorithm subcommand is given, YAML input uses the algorithm declared in the YAML ``algorithm`` block, falling
back to the built-in default (``etkdg``). Direct input has no configuration file algorithm block, so it falls back
directly to ``etkdg``.

Worker parallelism is controlled by the top-level ``-n/--num-cores`` option. The same value determines the number of
scheduler cores and Iterate worker processes:

.. code:: bash

   chemsmart run --num-cores 4 iterate yaml -f config.yaml
   chemsmart run --num-cores 4 iterate direct -skf core.xyz -skg [1] -subf Me.xyz -subi 1 -subg [1]
   chemsmart sub --num-cores 4 iterate yaml -f config.yaml

When omitted, the selected server's configured core count is used.

********************************
 Role of the Configuration File
********************************

The configuration file (specified by ``-f``) acts as a **manifest** or **catalog** rather than a standard structure
input. Instead of containing raw molecular data, it lists the **file paths** for skeleton and substituent molecules,
along with the **link indices** that define their connection points. Optionally, it may also declare the optimization
``algorithm`` and its options.

You can generate a template configuration file using the ``-g`` flag:

.. code:: bash

   chemsmart run iterate yaml -g my_template.yaml

For a detailed explanation of each section within the configuration file, please refer to the :doc:`Structure Generation
<iterate-structure-generation>` page.

***********************
 Common (yaml) Options
***********************

These options belong to the ``yaml`` command and are **algorithm-agnostic**.

.. list-table::
   :header-rows: 1
   :widths: 35 15 50

   -  -  Option
      -  Type
      -  Description

   -  -  ``-f, --filename``
      -  string
      -  Path to the YAML configuration file (required unless generating a template with ``-g``)

   -  -  ``-t, --timeout``
      -  int
      -  Timeout in seconds for each combination (default: 120)

   -  -  ``-S, --skip-completed`` / ``-R, --no-skip-completed``
      -  flag
      -  Skip an Iterate job when its report has a normal termination marker, a matching configuration fingerprint and
         output mode, and the declared output file exists (default: ``--skip-completed``). Use ``-R`` to force a rerun.

   -  -  ``-cm, --combination-mode``
      -  choice
      -  Combination strategy for explicit skeleton slots: ``independent`` (default) or ``global``. Skeletons using
         ``link_index`` have one implicit group, so both modes produce the same combinations for that skeleton.

   -  -  ``-mins, --min-substituted-sites``

      -  int

      -  Minimum number of substituted skeleton attachment sites required in one generated combination (integer >= 1).
         When omitted, defaults to ``1``. This is a CLI-only runtime option and is not accepted in the YAML
         configuration file.

   -  -  ``-maxs, --max-substituted-sites``

      -  int

      -  Maximum number of substituted skeleton attachment sites allowed in one generated combination (integer >= 0).
         When omitted, or when set to ``0``, the limit is ``unlimited``. Only positive integers enable the limit. This
         is a CLI-only runtime option and is not accepted in the YAML configuration file.

   -  -  ``-es, --exact-substituted-sites``

      -  int

      -  Exact number of substituted skeleton attachment sites required in one generated combination (integer >= 1).
         Equivalent to setting both ``-mins k`` and ``-maxs k``, and cannot be combined with ``-mins`` or ``-maxs``
         (including ``-maxs 0``). This is a CLI-only runtime option and is not accepted in the YAML configuration file.

   -  -  ``-g, --generate-template``
      -  string
      -  Generate a template configuration file (in YAML format) and exit. Defaults to ``iterate_template.yaml`` if not
         specified.

**********************
 Direct Input Options
**********************

Direct input accepts ordered, repeated skeleton and substituent entries through command-line options and converts them
to the same standard Iterate configuration used by YAML input. It does not accept ``--generate-template`` because
template generation belongs to the YAML tooling path. It accepts the same execution, output and algorithm options as
YAML input, including ``-t/--timeout``, ``-cm/--combination-mode``, ``-mins/--min-substituted-sites``,
``-maxs/--max-substituted-sites``, ``-es/--exact-substituted-sites``, ``--output-mode``, ``-o/--outputfile`` and the
``etkdg``/``jlgo`` algorithm subcommands.

Each substituent optionally accepts ``remove_branch_start`` (default ``null``) and ``skip_cleanup`` (default ``false``)
in YAML. The branch start is a 1-based atom number in the original input structure, directly bonded to its link atom.
Cutting that bond removes the component containing the start; nonadjacent atoms and bonds that cannot separate a ring
raise an error. Explicit removal runs even when the link atom already has an available bonding position.

``skip_cleanup: true`` keeps every substituent atom and its original numbering. It cannot be combined with a non-null
``remove_branch_start``. Skeleton preprocessing and structure generation still run normally. When both fields are
omitted, existing automatic cleanup applies: a branch is removed only at a saturated link atom, ordered by branch size,
then the atomic number of the directly bonded branch start, then its atom index. Skeleton-core and ring protection
apply.

Direct input provides ``--substituent-remove-branch-start`` and ``--substituent-skip-cleanup``. Each option can be
omitted entirely; if supplied, repeat it once per substituent in the same order as ``--substituent-file``. Use ``none``
as a placeholder for the default, and explicit ``true`` or ``false`` for skip cleanup. For example, with two
substituents:

.. code:: bash

   --substituent-remove-branch-start 5 --substituent-remove-branch-start none \
   --substituent-skip-cleanup false --substituent-skip-cleanup true

.. list-table::
   :header-rows: 1
   :widths: 35 15 50

   -  -  Option
      -  Type
      -  Description

   -  -  ``-skf, --skeleton-file``
      -  repeatable string
      -  Skeleton molecule file. The number of ``-skf`` and ``-skg`` values must match.

   -  -  ``-skg, --skeleton-groups``
      -  repeatable Python list literal
      -  Skeleton attachment sites. ``[1,2,3]`` is a ``link_index`` shorthand; ``[[1,2],[3,4]]`` defines explicit slots.

   -  -  ``-ski, --skeleton-indices``
      -  repeatable Python list literal or ``none``
      -  Optional skeleton core indices. If used, provide one value per skeleton; ``none`` keeps the entry unset.

   -  -  ``-skl, --skeleton-label``
      -  repeatable string or ``none``
      -  Optional skeleton label. If omitted, or if ``none`` is used for an entry, the existing runner default
         ``skeleton1``, ``skeleton2`` ... is used.

   -  -  ``-subf, --substituent-file``
      -  repeatable string
      -  Substituent molecule file. The number of ``-subf``, ``-subi`` and ``-subg`` values must match.

   -  -  ``-subi, --substituent-index``
      -  repeatable int
      -  The single 1-based substituent atom that bonds to the skeleton.

   -  -  ``-subg, --substituent-groups``
      -  repeatable Python list literal
      -  Non-empty flat list of global skeleton groups the substituent may fill, for example ``[1,3]``.

   -  -  ``-subl, --substituent-label``
      -  repeatable string or ``none``
      -  Optional substituent label. If omitted, or if ``none`` is used for an entry, the existing runner default
         ``substituent1``, ``substituent2`` ... is used.

Flat and Nested ``-skg``
========================

``-skg [1,2,3]`` means one shorthand ``link_index`` group. It is equivalent to a YAML skeleton entry with ``link_index:
[1, 2, 3]`` and occupies one implicit global group.

``-skg [[1,2],[3,4]]`` means explicit slots. It is equivalent to a YAML skeleton entry with two ``slots`` entries. The
direct input adapter assigns the slot ``group`` values automatically.

``-skg [[1,2]]`` intentionally remains one explicit slot; it is not flattened to ``link_index``. Use the flat list form
when you want the shorthand.

Group Numbering and ``-subg``
=============================

Skeleton groups are assigned globally, contiguously, and in input order. A flat ``-skg [2,4]`` consumes one implicit
group; each nested slot consumes one group. For example:

.. code:: bash

   chemsmart run iterate direct \
       -skf a.gjf -skg [[1,3],[5,7]] \
       -skf b.gjf -skg [2,4] \
       -skf c.gjf -skg [[6],[8]] \
       -subf Me.gjf -subi 1 -subg [1,3] \
       -subf OH.gjf -subi 1 -subg [4,5]

The groups are assigned as ``a`` slot 1 -> group 1, ``a`` slot 2 -> group 2, ``b`` shorthand -> group 3, ``c`` slot 1 ->
group 4 and ``c`` slot 2 -> group 5. ``-subg`` values must refer to these existing group numbers. A substituent may
belong to several groups, such as ``-subg [1,3]``.

Shell Quoting
=============

The list syntax is parsed by Click after the shell has passed the argument through. Bash commonly accepts values like
``[[1,2],[3,4]]`` directly. zsh treats square brackets as glob patterns, so quote the list arguments or prefix the
command with ``noglob``:

.. code:: bash

   noglob chemsmart run iterate direct \
       -skf ./a.gjf -skg [[1,2,3],[4,5,6]] \
       -skf ./b.gjf -skg [1,2,3,4,5,6] \
       -subf ./Me.gjf -subi 1 -subg [1,2] \
       -subf ./OH.gjf -subi 1 -subg [3] \
       -cm global \
       etkdg --num-conformers 20

Quoting or ``noglob`` only affects shell expansion; Click still receives the literal list strings such as
``[[1,2,3],[4,5,6]]``.

*************************
 Substituted Site Bounds
*************************

``-mins/--min-substituted-sites``, ``-maxs/--max-substituted-sites`` and ``-es/--exact-substituted-sites`` control the
number of non-empty skeleton-site assignments in each generated combination:

.. code:: bash

   chemsmart run iterate yaml -f config.yaml -mins 2
   chemsmart run iterate yaml -f config.yaml -maxs 2
   chemsmart run iterate yaml -f config.yaml -mins 2 -maxs 3
   chemsmart run iterate yaml -f config.yaml -mins 2 -maxs 0
   chemsmart run iterate yaml -f config.yaml -es 2
   chemsmart run iterate yaml -f config.yaml -es 2 jlgo

Defaults and validation rules:

-  ``-mins/--min-substituted-sites`` defaults to ``1`` when omitted and accepts integers ``>= 1``. ``0``, negative
   values, floats and non-numeric values are rejected as CLI usage errors.

-  ``-maxs/--max-substituted-sites`` defaults to ``unlimited`` when omitted; passing ``-maxs 0`` is also treated as
   ``unlimited``. Negative values, floats and non-numeric values are rejected as CLI usage errors.

-  ``-es/--exact-substituted-sites`` accepts integers ``>= 1`` and resolves canonically to ``-mins k -maxs k``.

-  Combining ``-es`` with ``-mins`` or ``-maxs`` (including ``-es 3 -maxs 0``) is rejected as a CLI usage error.

-  Passing ``-mins`` greater than a finite ``-maxs`` (``-maxs > 0``) is rejected as a CLI usage error. Combining ``-mins
   2 -maxs 0`` is valid (minimum 2, unlimited maximum).

-  ``min_substituted_sites``, ``max_substituted_sites`` and ``exact_substituted_sites`` are CLI-only runtime options;
   adding any of them to the top-level YAML file, the ``algorithm`` block, a skeleton entry or a substituent entry is
   rejected by configuration validation.

In ``independent`` mode the bounds apply to the current independently expanded slot/group. In ``global`` mode they apply
to the total assignments in the current skeleton combination across all participating slots/groups. The bounds are
applied per skeleton and do not accumulate across different skeleton entries. If a skeleton or slot has fewer available
attachment sites than the minimum, Iterate logs a warning and skips it while continuing remaining skeletons/slots; if 0
combinations remain overall, Iterate logs a warning and writes a normal 0-combination report.

For a skeleton using ``link_index`` rather than explicit ``slots``, all listed link atoms belong to one automatically
assigned implicit group and participate in the same combination expansion.

****************
 Output Options
****************

.. list-table::
   :header-rows: 1
   :widths: 35 15 50

   -  -  Option
      -  Type
      -  Description

   -  -  ``--output-mode``
      -  choice
      -  Output container format: ``merged`` (default; single multi-structure ``.xyz`` file) or ``zip`` (deflated
         ``.zip`` archive containing one ``<combination_label>.xyz`` entry per generated structure).

   -  -  ``-o, --outputfile``

      -  string

      -  Output file path or stem (default: ``<configuration_stem>_iterate.xyz`` in ``merged`` mode or
         ``<configuration_stem>_iterate.zip`` in ``zip`` mode). Extensionless paths receive the active mode's suffix
         automatically; conflicting ``.xyz``/``.zip`` extensions are rejected as CLI usage errors.

.. note::

   The legacy options ``-m/--method``, ``-s/--sphere-direction-samples-number`` and
   ``-a/--axial-rotations-sample-number`` have been **removed**. Algorithm parameters now live exclusively on the
   algorithm subcommands (see below).

***********************
 Algorithm Subcommands
***********************

Algorithm parameters are isolated per algorithm; each algorithm exposes only its own options.

``etkdg`` (RDKit ETKDGv3, default)
==================================

Generates the attached-substituent geometry with RDKit's ETKDGv3 distance geometry. In the default **local** mode the
skeleton atoms are held fixed and the attached substituent atoms are embedded; ``--global`` re-embeds every atom.

.. list-table::
   :header-rows: 1
   :widths: 40 12 48

   -  -  Option
      -  Type
      -  Description

   -  -  ``--global`` / ``--local``
      -  flag
      -  Embedding mode. ``--local`` (default) keeps the skeleton fixed; ``--global`` re-embeds the whole molecule.

   -  -  ``--num-conformers``
      -  int
      -  Number of ETKDG conformers to try per attachment; the lowest-energy one is kept (default: 10)

   -  -  ``--random-seed``
      -  int
      -  Base RDKit random seed; ``-1`` for a non-reproducible seed (default: 42)

   -  -  ``--max-iterations``
      -  int
      -  Maximum ETKDG embedding iterations, ``0`` uses the RDKit default (default: 2000)

   -  -  ``--random-coords`` / ``--no-random-coords``
      -  flag
      -  Start embedding from random coordinates (default: ``--random-coords``)

   -  -  ``--enforce-chirality`` / ``--no-enforce-chirality``
      -  flag
      -  Enforce the input chirality during embedding (default: ``--no-enforce-chirality``)

   -  -  ``--force-field``
      -  choice
      -  Optional force-field post-optimization: ``none`` (default), ``uff``, ``mmff94`` or ``mmff94s``

.. note::

   Every ETKDG option is available both as a CLI flag (above) and as a corresponding key in the YAML ``algorithm`` block
   (the YAML keys are ``use_global_optimization``, ``num_conformers``, ``random_seed``, ``max_iterations``,
   ``use_random_coordinates``, ``enforce_chirality`` and ``force_field``).

``jlgo`` (Joint Lagrange Geometry Optimization)
===============================================

Attaches one or more substituents in a single joint (6K-dimensional) optimization; the same path handles single- and
multi-substituent combinations.

.. list-table::
   :header-rows: 1
   :widths: 40 12 48

   -  -  Option
      -  Type
      -  Description

   -  -  ``--quality-mode``
      -  choice
      -  Structural quality policy: ``strict`` (default), ``warn`` or ``off``

   -  -  ``--adaptive-sampling`` / ``--no-adaptive-sampling``
      -  flag
      -  Run a fixed coarse sampling stage first (default: ``--adaptive-sampling``).

   -  -  ``--link-sphere-samples``
      -  int
      -  Full-stage number of linking-atom bond-sphere position samples (default: 48)

   -  -  ``--orientation-sphere-samples``
      -  int
      -  Full-stage number of substituent principal-axis direction samples (default: 24)

   -  -  ``--axial-samples``
      -  int
      -  Number of axial rotations per orientation direction (default: 4)

   -  -  ``--candidate-pool-size``
      -  int
      -  Per-substituent candidate pool size kept after region exclusion (default: 20)

   -  -  ``--preselect``
      -  int
      -  Top joint combinations fed into greedy start selection (default: 48)

   -  -  ``--beam-width``
      -  int
      -  Beam width retained per layer during feasible-domain pruning (default: 4096)

   -  -  ``--max-starts``
      -  int
      -  Maximum number of 6K-dimensional joint starts handed to SLSQP (default: 8)

   -  -  ``--slsqp-maxiter``
      -  int
      -  Maximum SLSQP iterations per start (default: 200)

.. note::

   With adaptive sampling enabled (the default), a fixed coarse stage runs first and the six full-stage sampling/pruning
   options (``--link-sphere-samples``, ``--orientation-sphere-samples``, ``--axial-samples``, ``--candidate-pool-size``,
   ``--preselect``, ``--beam-width``) only take effect when the coarse stage does not yield an acceptable optimized
   structure; ``--max-starts`` and ``--slsqp-maxiter`` always apply. Use ``--no-adaptive-sampling`` to always apply the
   full sampling parameters. Increasing the sampling numbers increases the time required for molecule generation.

********************************
 Algorithm Selection & Priority
********************************

The effective algorithm is resolved from three sources, in increasing order of priority:

#. **Built-in default** — ``etkdg`` with its default options.
#. **YAML ``algorithm`` block** — overrides the default name and/or options.
#. **CLI algorithm subcommand** — the subcommand name overrides the YAML algorithm name; explicitly-passed options
   override the matching YAML options.

Additional rules:

-  CLI options that are **not** explicitly passed do **not** override YAML values (Click defaults never clobber the YAML
   configuration).
-  If the CLI selects a **different** algorithm than the YAML block, the YAML options (which belong to the other
   algorithm) are **discarded**, not mixed into the newly selected algorithm.

YAML ``algorithm`` block (ETKDG example):

.. code:: yaml

   algorithm:
     name: etkdg
     options:
       use_global_optimization: false   # true re-embeds every atom
       num_conformers: 10
       random_seed: 42
       max_iterations: 2000
       force_field: none                # or uff / mmff94 / mmff94s

   skeletons:
     ...

   substituents:
     ...

**********
 Examples
**********

.. code:: bash

   # Use the YAML algorithm block (or the default if none is declared)
   chemsmart run iterate yaml -f config.yaml

   # ETKDG, local mode (skeleton fixed) is the default
   chemsmart run iterate yaml -f config.yaml etkdg

   # ETKDG, global mode (re-embed the whole molecule)
   chemsmart run iterate yaml -f config.yaml etkdg --global

   # ETKDG with more conformers and a fixed seed
   chemsmart run iterate yaml -f config.yaml etkdg \
       --num-conformers 50 --random-seed 1

   # Select JLGO instead of the default ETKDG algorithm
   chemsmart run iterate yaml -f config.yaml jlgo

   # Override JLGO sampling parameters from the CLI
   chemsmart run iterate yaml -f config.yaml jlgo \
       --no-adaptive-sampling \
       --link-sphere-samples 48 \
       --axial-samples 4

   # Generate a template YAML configuration file
   chemsmart run iterate yaml -g my_config.yaml

   # Equivalent direct input without a YAML file
   noglob chemsmart run iterate direct \
       -skf ./a.gjf -skg [[1,2,3],[4,5,6]] \
       -skf ./b.gjf -skg [1,2,3,4,5,6] \
       -subf ./Me.gjf -subi 1 -subg [1,2] \
       -subf ./OH.gjf -subi 1 -subg [3] \
       -cm global \
       etkdg --num-conformers 20
