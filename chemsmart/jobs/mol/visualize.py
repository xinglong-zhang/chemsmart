"""
PyMOL molecular visualization job implementations.

This module defines basic PyMOL visualization jobs used to generate
static molecular images with configurable styling, labeling, and
rendering options. Jobs in this module rely on the shared PyMOLJob
infrastructure for file management and execution via job runners.
"""

import logging

from chemsmart.jobs.mol.job import PyMOLJob
from chemsmart.jobs.mol.runner import normalize_pymol_style

logger = logging.getLogger(__name__)


class PyMOLVisualizationJob(PyMOLJob):
    """
    PyMOL job for basic molecular visualization.

    Provides standard molecular visualization capabilities using PyMOL
    for creating static molecular images with customizable styling,
    labeling, and rendering options for publication-quality figures.

    Attributes:
        TYPE (str): Job type identifier ('pymol_visualization').
        molecule: Molecule object to visualize.
        label (str): Job identifier used for file naming and outputs.
        jobrunner (JobRunner): Execution backend for running the job.
        skip_completed (bool): If True, completed jobs are not rerun.
    """

    TYPE = "pymol_visualization"

    def __init__(
        self,
        molecule,
        label,
        jobrunner=None,
        **kwargs,
    ):
        """
        Initialize a PyMOL visualization job.

        Sets up a basic molecular visualization job with standard
        PyMOL rendering capabilities for creating static molecular
        images with professional styling.

        Args:
            molecule: Molecule object to visualize.
            label: Job identifier string.
            jobrunner: Job execution runner (default: None).
            **kwargs: Additional arguments passed to parent PyMOLJob.
        """
        style = kwargs.get("style")
        if style is not None:
            kwargs["style"] = normalize_pymol_style(style)

        super().__init__(
            molecule=molecule,
            label=label,
            jobrunner=jobrunner,
            **kwargs,
        )

        # Distinguish cylview-flat outputs from plain cylview / pymol PSE names.
        if self.label is not None and self.style == "cylview_flat":
            self.label += f"_{self.style}_visualization"


class PyMOLHybridVisualizationJob(PyMOLVisualizationJob):
    """
    PyMOL job for hybrid molecular visualization.

    Extends :class:`PyMOLVisualizationJob` to provide advanced hybrid
    visualization capabilities. This mode selectively highlights user-defined
    atom groups with distinct color schemes while rendering the remainder of
    the molecule in a subdued (faded) background style. Additional options
    enable customization of surface appearance and atom-type recoloring,
    allowing the generation of publication-quality hybrid representations.

    Features:
    - Accepts an arbitrary number of highlight groups.
    - Assign independent colors to each group (optional).
    - Render background atoms using a faded color palette.
    - Optionally customize surface appearance and transparency.
    - Override default atomic colors (C, N,
    O, S, P) with user-specified RGB values.

    Command-line integration (matching CLI behavior) should provide:
    - `groups`: a list of group specifications (repeatable `--group`).
    - `colors`: optional list of colors, one per group (repeatable `--color`).
    """

    TYPE = "pymol_hybrid_visualization"

    def __init__(
        self,
        groups=None,
        colors=None,
        stick_radius=None,
        surface_color=None,
        surface_transparency=None,
        new_color_carbon=None,
        new_color_nitrogen=None,
        new_color_oxygen=None,
        new_color_phosphorus=None,
        new_color_sulfur=None,
        hybrid_mode="surface",
        atom_transparency=0.4,
        bond_transparency=0.8,
        **kwargs,
    ):
        """
        Initialize a hybrid visualization job that supports an arbitrary number
        of highlight groups.

        Args:
            groups (Iterable): Sequence of group
            specifications (parsed from CLI).
            colors (Iterable, optional): Sequence
            of colors corresponding to groups.
            hybrid_mode (str): Surface or transparent ball-and-stick mode.
            atom_transparency (float): Transparency of background spheres.
            bond_transparency (float): Transparency of background bonds.
            stick_radius (float, optional): Stick radius for rendering.
            surface_color (str or tuple, optional): Surface color override.
            surface_transparency (float, optional):
            Surface transparency override.
            new_color_* (tuple, optional): RGB triplets for element recoloring.
            **kwargs: Additional arguments passed to parent PyMOLJob.
        """
        super().__init__(**kwargs)

        self.hybrid_mode = hybrid_mode
        self.atom_transparency = atom_transparency
        self.bond_transparency = bond_transparency
        if self.label is not None:
            self.label += f"_{self.hybrid_mode}_hybrid_visualization"

        # Normalize to lists
        self.groups = list(groups) if groups is not None else []
        logger.debug(f"Obtained groups: {groups}")
        self.colors = list(colors) if colors is not None else []
        logger.debug(f"Obtained colors: {colors}")

        # Expose number of groups for convenience
        self.group_count = len(self.groups)

        self.stick_radius = stick_radius
        self.surface_color = surface_color
        self.surface_transparency = surface_transparency
        self.new_color_carbon = new_color_carbon
        self.new_color_nitrogen = new_color_nitrogen
        self.new_color_oxygen = new_color_oxygen
        self.new_color_phosphorus = new_color_phosphorus
        self.new_color_sulfur = new_color_sulfur


class PyMOLScientificStyleVisualizationJob(PyMOLVisualizationJob):
    """
    PyMOL job for derived ``zhang_group_scientific_styles.py`` visualization.

    Applies bundled styles selected via ``-s`` on the ``visualize`` subcommand,
    including ``glossy``, ``comic``, ``soft-cartoon``, ``editorial-minimal``,
    and related derivatives.
    """

    TYPE = "pymol_scientific_style_visualization"

    def __init__(self, **kwargs):
        """
        Initialize a derived scientific style visualization job.

        Args:
            **kwargs: Must include ``style`` and other PyMOLJob arguments.
        """
        style = kwargs.get("style")
        if style is not None:
            kwargs["style"] = normalize_pymol_style(style)

        super().__init__(**kwargs)

        if self.label is not None and self.style is not None:
            self.label += f"_{self.style}_visualization"
