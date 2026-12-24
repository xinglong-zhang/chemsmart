#############################
 Basic Visualization (PyMOL)
#############################

This page covers molecular visualization capabilities using PyMOL for creating high-quality graphics and interactive
session files.

.. note::

   Quote option values that contain brackets, parentheses or ``*``, as in the examples below. See
   :ref:`quoting-special-characters`.

********************
 Visualization Jobs
********************

Create static PyMOL visualizations and interactive PSE session files.

.. code:: bash

   chemsmart run [OPTIONS] mol [MOL_OPTIONS] visualize [SUBCMD_OPTIONS]

Visualization Options
=====================

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   -  -  Option
      -  Type
      -  Description

   -  -  ``-f, --file``
      -  string
      -  PyMOL style script (default: zhang_group_pymol_style.py)

   -  -  ``-s, --style``
      -  string
      -  Render style (see :ref:`visualization-styles`)

   -  -  ``-t, --trace/--no-trace``
      -  bool
      -  Ray trace rendering (default: enabled)

   -  -  ``-v, --vdw``
      -  bool
      -  Add Van der Waals surface (default: disabled)

   -  -  ``-q, --quiet/--no-quiet``
      -  bool
      -  Quiet mode (default: disabled)

   -  -  ``--command-line-only/--no-command-line-only``
      -  bool
      -  Run without GUI (default: enabled)

   -  -  ``-c, --coordinates``
      -  string
      -  Coordinates for labeling (1-indexed)

   -  -  ``--hide-hydrogens``
      -  bool
      -  Hide all PyMOL representations of hydrogen atoms (default: disabled)

Basic Usage
===========

Standard visualization:

.. code:: bash

   chemsmart run mol -f molecule.xyz visualize

Quiet mode:

.. code:: bash

   chemsmart run mol -f calculation.log visualize -q

With coordinate labeling:

.. code:: bash

   chemsmart run mol -f structure.xyz visualize -c "[[1,2,3]]"

Custom style:

.. code:: bash

   chemsmart run mol -f molecule.log visualize -f custom_style.py

Batch visualization from a directory (by file type):

.. code:: bash

   chemsmart run mol -d /path/to/outputs -t log visualize

This creates a single PyMOL session visualizing the last structure of every ``.log`` file in the directory.

Batch visualization from a directory (by program):

.. code:: bash

   chemsmart run mol -d /path/to/outputs -p gaussian visualize

This creates a single PyMOL session visualizing the last structure of all Gaussian output files in the directory.

************
 Movie Jobs
************

Generate rotating movie animations.

.. code:: bash

   chemsmart run [OPTIONS] mol [MOL_OPTIONS] movie [SUBCMD_OPTIONS]

Movie jobs inherit all visualization options.

Basic Usage
===========

.. code:: bash

   chemsmart run mol -f molecule.xyz movie

**********************
 Hybrid Visualization
**********************

Use ``-H`` to highlight selected atoms on a molecular surface or against a transparent ball-and-stick background.

Shared Options
==============

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   -  -  Option
      -  Type
      -  Description

   -  -  ``-H, --hybrid``
      -  choice
      -  ``surface`` (default when ``-H`` is used alone) or ``transparent``

   -  -  ``-G, --groups``
      -  string
      -  One-based atom indices or ranges, e.g. ``-G '1-4,7'``. Repeat ``-G`` for multiple groups.

   -  -  ``-SR, --stick-radius``
      -  float
      -  Stick radius for the highlighted hybrid region. Background sticks use this value minus 0.05. When both ``-SR``
         and ``-SS`` are given, bonds take the colors of the atoms they connect.

   -  -  ``-SS, --sphere-scale``
      -  float
      -  Sphere scale for the highlighted hybrid region. Background spheres use this value minus 0.05. When both ``-SR``
         and ``-SS`` are given, bonds take the colors of the atoms they connect.

   -  -  ``--palette-file``
      -  path
      -  JSON file of named element-color palettes used with ``-P/--palette``.

   -  -  ``-P, --palette``
      -  string
      -  Palette name for the matching ``-G/--groups`` group. Repeat once per group. Requires ``--palette-file``.

   -  -  ``-C, --colors``
      -  string
      -  CBA color scheme for each group (repeatable). Mutually exclusive with ``-P/--palette``.

   -  -  ``-NC, --new-color-carbon``
      -  string
      -  Carbon atom color (RGB list). On ``transparent``, this recolors background carbon atoms.

   -  -  ``-NN, --new-color-nitrogen``
      -  string
      -  Nitrogen atom color (RGB list). On ``transparent``, this recolors background nitrogen atoms.

   -  -  ``-NO, --new-color-oxygen``
      -  string
      -  Oxygen atom color (RGB list). On ``transparent``, this recolors background oxygen atoms.

   -  -  ``-NS, --new-color-sulfur``
      -  string
      -  Sulfur atom color (RGB list). On ``transparent``, this recolors background sulfur atoms.

   -  -  ``-NP, --new-color-phosphorus``
      -  string
      -  Phosphorus atom color (RGB list). On ``transparent``, this recolors background phosphorus atoms.

Surface
=======

Use ``-H`` or ``-H surface`` to color each group and display a molecular surface. The session is saved as
``<label>_surface_hybrid_visualization.pse``.

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   -  -  Option
      -  Type
      -  Description

   -  -  ``-SC, --surface-color``
      -  string
      -  Surface color (default: grey)

   -  -  ``-ST, --surface-transparency``
      -  string
      -  Surface transparency (default: 0.7)

   -  -  ``-SA, --surface-atoms``

      -  string

      -  One-based atom indices for a separate surface object. Comma or whitespace separators are accepted. The selected
         atoms are copied from the input molecule and shown as a surface. The original molecule keeps its ball-and-stick
         view. ``-SC`` and ``-ST`` apply to this object. Defaults to a whole-molecule surface. Every visualized
         structure must contain the selected indices.

.. code:: bash

   chemsmart run mol -f molecule.xyz visualize -H -G "417-418,422-424" -G "336,397-412"

.. image:: _static/B_in_R.png
   :width: 60%
   :align: center
   :alt: Highlighted atom groups within a translucent molecular surface.

To customize group colors or the background, use the surface options together with ``-G``.

.. code:: bash

   chemsmart run mol -f molecule.log visualize -H surface -G "1,2,3" -G "4,5,6" -C cbay -C cbak
   chemsmart run mol -f structure.xyz visualize -H surface -G "1,2,3" -ST 0.8 -NC "[0.8, 0.8, 0.9]"

``-SA/--surface-atoms`` copies the selected atoms into a separate surface object. The figure below shows atoms ``27-55``
as a translucent ligand surface while the original molecule remains in ball-and-stick.

.. code:: bash

   chemsmart run mol -f fe_terpy.xyz visualize --hide-hydrogens -H surface \\
     -SA "27-55" \\
     -G "1-2" -G "3-19" -G "20-26" \\
     --palette-file palettes.json \\
     -P metal-halide -P teal -P orange \\
     -NC '[0.42, 0.46, 0.52]' \\
     -NN '[0.20, 0.32, 0.78]' \\
     --stick-radius 0.135 --sphere-scale 0.20

.. image:: _static/fe_terpy_surface_hybrid_visualization.png
   :width: 80%
   :align: center
   :alt: Fe terpyridine complex with a translucent surface on the selected ligand atoms.

Transparent
===========

Use ``-H transparent`` with at least one ``-G`` group. The selected atoms and all bonds touching them stay opaque. The
remaining atoms and bonds fade while retaining the template colors unless ``-C``, ``-P``, or ``--new-color-*`` is given.
``-C`` and ``-P`` recolor the highlighted groups. The session is saved as
``<label>_transparent_hybrid_visualization.pse``.

Both transparency values range from 0 (opaque) to 1 (invisible).

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   -  -  Option
      -  Type
      -  Description

   -  -  ``-AT, --atom-transparency``
      -  float
      -  Background sphere transparency (default: 0.4)

   -  -  ``-BT, --bond-transparency``
      -  float
      -  Background bond transparency (default: 0.8)

.. code:: bash

   chemsmart run mol -f case7_opt_c1.log visualize -H transparent -G "1-4,69,71,94,97,103,109" -AT 0.4 -BT 0.8
   chemsmart run mol -f molecule.xyz visualize -H transparent -G "1-4" -C cbay
   chemsmart run mol -f molecule.xyz visualize -H transparent -G "1-4" -NC "[0.8, 0.8, 0.9]"

.. image:: _static/pymol_hybrid_transparent.png
   :width: 80%
   :align: center
   :alt: Ball-and-stick view of a molecular complex with yellow dashed contacts near the phosphorus center.

In PyMOL, edit the highlighted atoms via ``ts_core`` and the background via ``ts_bg``.

Custom Element-Color Palettes
=============================

``--palette-file`` loads a JSON object whose ``schemes`` mapping names each palette. Each palette maps element symbols
to 0-1 RGB colors. A palette may omit elements; omitted elements keep their current color. ``-P`` selects one palette
per ``-G`` group, in the same order. Palette colors apply only to matching elements inside that group.

``-C/--colors`` and ``-P/--palette`` cannot be used together. Existing ``-C`` CBA presets are unchanged.

.. code:: json

   {
     "schemes": {
       "metal-halide": {
         "Br": [0.65098, 0.321569, 0.168627],
         "Fe": [0.8, 0.360784, 0.141176]
       },
       "slate": {
         "Br": [0.65098, 0.321569, 0.168627],
         "C": [0.419608, 0.458824, 0.521569],
         "Cl": [0.34902, 0.698039, 0.45098],
         "F": [0.34902, 0.698039, 0.45098],
         "Fe": [0.8, 0.360784, 0.141176],
         "H": [0.929412, 0.929412, 0.941176],
         "N": [0.2, 0.321569, 0.780392],
         "Ni": [0.180392, 0.6, 0.301961],
         "O": [1.0, 0.0, 0.0],
         "P": [0.929412, 0.54902, 0.129412],
         "S": [1.0, 1.0, 0.0]
       },
       "teal": {
         "Br": [0.65098, 0.321569, 0.168627],
         "C": [0.019608, 0.501961, 0.580392],
         "Cl": [0.34902, 0.698039, 0.45098],
         "F": [0.34902, 0.698039, 0.45098],
         "Fe": [0.8, 0.360784, 0.141176],
         "H": [0.929412, 0.929412, 0.941176],
         "N": [0.2, 0.321569, 0.780392],
         "Ni": [0.180392, 0.6, 0.301961],
         "O": [1.0, 0.0, 0.0],
         "P": [0.929412, 0.54902, 0.129412],
         "S": [1.0, 1.0, 0.0]
       },
       "violet": {
         "Br": [0.65098, 0.321569, 0.168627],
         "C": [0.419608, 0.239216, 0.6],
         "Cl": [0.34902, 0.698039, 0.45098],
         "F": [0.34902, 0.698039, 0.45098],
         "Fe": [0.8, 0.360784, 0.141176],
         "H": [0.929412, 0.929412, 0.941176],
         "N": [0.2, 0.321569, 0.780392],
         "Ni": [0.180392, 0.6, 0.301961],
         "O": [1.0, 0.0, 0.0],
         "P": [0.929412, 0.54902, 0.129412],
         "S": [1.0, 1.0, 0.0]
       },
       "orange": {
         "Br": [0.65098, 0.321569, 0.168627],
         "C": [0.819608, 0.341176, 0.109804],
         "Cl": [0.34902, 0.698039, 0.45098],
         "F": [0.34902, 0.698039, 0.45098],
         "Fe": [0.8, 0.360784, 0.141176],
         "H": [0.929412, 0.929412, 0.941176],
         "N": [0.2, 0.321569, 0.780392],
         "Ni": [0.180392, 0.6, 0.301961],
         "O": [1.0, 0.0, 0.0],
         "P": [0.929412, 0.54902, 0.129412],
         "S": [1.0, 1.0, 0.0]
       },
       "light-context": {
         "C": [0.807843, 0.807843, 0.807843],
         "Cl": [0.807843, 0.807843, 0.807843],
         "H": [0.807843, 0.807843, 0.807843],
         "N": [0.807843, 0.807843, 0.807843],
         "P": [0.807843, 0.807843, 0.807843]
       }
     }
   }

The figures below use that palette file with ``-H surface``, ``--stick-radius 0.085``, and ``--hide-hydrogens``. Each
``-G`` group is paired with one ``-P`` palette, in the same order.

.. code:: bash

   chemsmart run mol -f fe_terpy.xyz visualize -H surface \\
     -G "27-55" -G "3-26" -G "1-2" \\
     --palette-file palettes.json -P slate -P teal -P orange \\
     --stick-radius 0.085 --hide-hydrogens

.. image:: _static/pymol_palette_fe_terpy.png
   :width: 80%
   :align: center
   :alt: Fe terpyridine complex with slate ligand, teal substrate, and orange metal and bromide.

.. code:: bash

   chemsmart run mol -f fe_dppf.xyz visualize -H surface \\
     -G "2-65" -G "68-91" -G "1,66,67" \\
     --palette-file palettes.json -P slate -P teal -P orange \\
     --stick-radius 0.085 --hide-hydrogens

.. image:: _static/pymol_palette_fe_dppf.png
   :width: 80%
   :align: center
   :alt: Fe dppf complex with slate phosphine ligand, teal substrate, and orange iron and bromide.

.. code:: bash

   chemsmart run mol -f ni_br.xyz visualize -H surface \\
     -G "1-47" -G "48-75" -G "76-85" \\
     --palette-file palettes.json -P slate -P teal -P violet \\
     --stick-radius 0.085 --hide-hydrogens

.. image:: _static/pymol_palette_ni_br.png
   :width: 80%
   :align: center
   :alt: Ni complex with slate phosphine ligand, teal substrate, and violet aryl fragment.

.. code:: bash

   chemsmart run mol -f ni_li.xyz visualize -H surface \\
     -G "1-47" -G "48-74" -G "75-83" \\
     --palette-file palettes.json -P slate -P teal -P violet \\
     --stick-radius 0.085 --hide-hydrogens

.. image:: _static/pymol_palette_ni_li.png
   :width: 80%
   :align: center
   :alt: Ni complex with slate phosphine ligand, teal substrate, and violet difluoroaryl fragment.

.. _visualization-styles:

**********************
 Visualization Styles
**********************

Use ``-s/--style`` on the ``visualize`` subcommand to select a render style. Base styles use
``zhang_group_pymol_style.py``; scientific styles use ``zhang_group_scientific_styles.py`` and are routed through
:class:`~chemsmart.jobs.mol.visualize.PyMOLScientificStyleVisualizationJob`.

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   -  -  ``-s`` value
      -  Template
      -  Description

   -  -  ``pymol``
      -  ``zhang_group_pymol_style.py``
      -  Default PyMOL ball-and-stick visualization

   -  -  ``cylview``
      -  ``zhang_group_pymol_style.py``
      -  Cylindrical stick representation

   -  -  ``glossy``
      -  ``zhang_group_scientific_styles.py``
      -  Glossy semi-metallic rendering with transparent PNG export

   -  -  ``comic``
      -  ``zhang_group_scientific_styles.py``
      -  Comic ball-and-stick rendering with black outlines and element labels

   -  -  ``soft-cartoon``
      -  ``zhang_group_scientific_styles.py``
      -  Soft pastel ball-and-stick with radius-ratio coordination spheres and illustrated outlines

   -  -  ``editorial-minimal``
      -  ``zhang_group_scientific_styles.py``
      -  Matte minimal ball-and-stick style for main-text mechanistic figures

   -  -  ``soft-ceramic``
      -  ``zhang_group_scientific_styles.py``
      -  Soft ceramic / studio ball-and-stick style for coordination complexes

   -  -  ``neon-coordination-core``
      -  ``zhang_group_scientific_styles.py``
      -  Neon coordination-core emphasis using radius-ratio shells and a transparent background

   -  -  ``matte-clay``
      -  ``zhang_group_scientific_styles.py``
      -  Matte clay ball-and-stick using radius-ratio coordination spheres and core hydrogens

   -  -  ``xray-wire``
      -  ``zhang_group_scientific_styles.py``
      -  Monochrome wireframe style for SI structure verification

   -  -  ``steric-surface``
      -  ``zhang_group_scientific_styles.py``
      -  Transparent molecular surface for steric / space-filling views

   -  -  ``quasi-chemdraw-bold``
      -  ``zhang_group_scientific_styles.py``
      -  Bold ChemDraw-like style using radius-ratio cores and flat illustrative shading

Basic Usage
===========

Standard PyMOL style:

.. code:: bash

   chemsmart run mol -f molecule.xyz visualize
   chemsmart run mol -f molecule.xyz visualize -s pymol
   chemsmart run mol -f molecule.xyz visualize -s cylview

Scientific styles:

.. code:: bash

   chemsmart run mol -f complex.xyz visualize -s glossy
   chemsmart run mol -f complex.xyz visualize -s comic
   chemsmart run mol -f complex.xyz visualize -s soft-cartoon
   chemsmart run mol -f complex.xyz visualize -s editorial-minimal

Highlight metal–ligand bonds with ``-c``. In comic style, each pair is drawn as a ball-and-stick bond; numeric distance
labels are hidden so element labels remain visible. Other scientific styles keep the usual dashed distance measurements.

.. code:: bash

   chemsmart run mol -f complex.xyz visualize -s comic \\
       -c "[[1,2],[1,5],[1,36],[1,3],[1,15],[1,8]]"

.. note::

   ``-H/--hybrid`` and derived ``-s`` styles are mutually exclusive. Scientific styles resolve the metal center and
   coordinating atoms via the radius-ratio ``select_coordination`` algorithm. Ray-traced PNG export uses a transparent
   background for compositing.

Examples
========

Glossy
------

.. figure:: _static/pymol_styles/style_glossy.png
   :alt: Glossy semi-metallic visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s glossy``

Comic
-----

.. figure:: _static/pymol_styles/style_comic.png
   :alt: Comic visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s comic -c "[[1,2],[1,5],[1,36],[1,3],[1,15],[1,8]]"``

Soft cartoon
------------

.. figure:: _static/pymol_styles/style_soft_cartoon.png
   :alt: Soft cartoon visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s soft-cartoon``

Editorial minimal
-----------------

.. figure:: _static/pymol_styles/style_editorial_minimal.png
   :alt: Editorial minimal visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s editorial-minimal``

Soft ceramic
------------

.. figure:: _static/pymol_styles/style_soft_ceramic.png
   :alt: Soft ceramic visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s soft-ceramic``

Neon coordination core
----------------------

.. figure:: _static/pymol_styles/style_neon_coordination_core.png
   :alt: Neon coordination core visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s neon-coordination-core``

Matte clay
----------

.. figure:: _static/pymol_styles/style_matte_clay.png
   :alt: Matte clay visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s matte-clay``

X-ray wire
----------

.. figure:: _static/pymol_styles/style_xray_wire.png
   :alt: X-ray wire visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s xray-wire``

Steric surface
--------------

.. figure:: _static/pymol_styles/style_steric_surface.png
   :alt: Steric surface visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s steric-surface``

Quasi-ChemDraw bold
-------------------

.. figure:: _static/pymol_styles/style_quasi_chemdraw_bold.png
   :alt: Quasi-ChemDraw bold visualization example
   :align: center
   :width: 70%

   ``chemsmart run mol -f complex.xyz visualize -s quasi-chemdraw-bold``

************
 Align Jobs
************

Align multiple molecular structures for comparison (Alignment reference is the first structure).

.. code:: bash

   chemsmart run [OPTIONS] mol align [SUBCMD_OPTIONS]

Basic Usage
===========

Align multiple files:

.. code:: bash

   chemsmart run mol -f mol1.xyz -f mol2.gjf -f mol3.log -i 1 align

Align all files of the same type:

.. code:: bash

   chemsmart run mol -d . -t xyz -l xyz_alignment align

.. note::

   When using ``-i n``, ensure every input file contains the nth structure. Here ``-t/--filetype`` is extension-based:
   it filters filenames such as ``.xyz`` or ``.log`` and does not infer a Gaussian or ORCA program identity.

Align multiple structures in one file:

.. code:: bash

   chemsmart run mol -f conformers.xyz -i 1,3-6,-1 align

.. note::

   If there is no additional index, align all structures in the file by default.
