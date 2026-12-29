"""
PyMOL molecular visualization job implementations.

This module defines basic PyMOL visualization jobs used to generate
static molecular images with configurable styling, labeling, and
rendering options. Jobs in this module rely on the shared PyMOLJob
infrastructure for file management and execution via job runners.
"""

import json
import logging
import shutil
from pathlib import Path

from chemsmart.jobs.mol.job import PyMOLJob
from chemsmart.jobs.mol.runner import (
    PyMOLVisualizationJobRunner,
    normalize_pymol_style,
)
from chemsmart.utils.periodictable import PeriodicTable
from chemsmart.utils.utils import get_list_from_string_range, is_number

logger = logging.getLogger(__name__)
_PERIODIC_TABLE = PeriodicTable()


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


class PyMOLPopulationVisualizationJob(PyMOLVisualizationJob):
    """One editable Mulliken session with optional PNG and CSV outputs."""

    TYPE = "pymol_population"

    def __init__(
        self,
        molecule,
        label,
        population,
        display="table",
        png=False,
        csv=False,
        **kwargs,
    ):
        from chemsmart.jobs.mol.population import population_rows

        if isinstance(molecule, list):
            if len(molecule) != 1:
                raise ValueError("Select one final Gaussian geometry.")
            molecule = molecule[0]
        self.population = population
        if display not in ("table", "labels", "spheres"):
            raise ValueError(f"Unknown atomic display mode: {display}")
        self.display = display
        self.png = png
        self.csv = csv
        self.rows = population_rows(molecule, population)
        suffix = "" if display == "table" else f"_{display}"
        super().__init__(molecule, f"{label}_{population}{suffix}", **kwargs)

    @property
    def requested_outputs(self):
        session = Path(self.outputfile)
        outputs = [session]
        if self.png:
            outputs.append(session.with_suffix(".png"))
        if self.csv:
            outputs.append(session.with_suffix(".csv"))
        return outputs

    def _job_is_complete(self):
        return all(path.is_file() for path in self.requested_outputs)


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
        sphere_scale=None,
        surface_color=None,
        surface_transparency=None,
        surface_atoms=None,
        new_color_carbon=None,
        new_color_nitrogen=None,
        new_color_oxygen=None,
        new_color_phosphorus=None,
        new_color_sulfur=None,
        hybrid_mode="surface",
        atom_transparency=0.4,
        bond_transparency=0.8,
        group_palettes=None,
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
            stick_radius (float, optional): Stick radius for the highlighted
            region.
            sphere_scale (float, optional): Sphere scale for the highlighted
            region.
            group_palettes (Iterable, optional): Per-group element RGB maps.
            surface_color (str or tuple, optional): Surface color override.
            surface_transparency (float, optional):
            Surface transparency override.
            surface_atoms (str, optional): Atom indices copied into a
            separate surface object. Defaults to a whole-molecule surface.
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
        self.group_palettes = (
            list(group_palettes) if group_palettes is not None else []
        )

        # Expose number of groups for convenience
        self.group_count = len(self.groups)

        self.stick_radius = stick_radius
        self.sphere_scale = sphere_scale
        self.surface_color = surface_color
        self.surface_transparency = surface_transparency
        self.surface_atoms = surface_atoms
        self._validate_hybrid_sizes()
        self._validate_groups()
        self._validate_surface_atoms()
        self._validate_group_palettes()
        self.new_color_carbon = new_color_carbon
        self.new_color_nitrogen = new_color_nitrogen
        self.new_color_oxygen = new_color_oxygen
        self.new_color_phosphorus = new_color_phosphorus
        self.new_color_sulfur = new_color_sulfur

    def _validate_hybrid_sizes(self):
        for name, value in (
            ("stick_radius", self.stick_radius),
            ("sphere_scale", self.sphere_scale),
        ):
            if (
                value is not None
                and value
                <= PyMOLVisualizationJobRunner.HYBRID_BACKGROUND_SIZE_OFFSET
            ):
                raise ValueError(
                    f"{name} must be greater than "
                    f"{PyMOLVisualizationJobRunner.HYBRID_BACKGROUND_SIZE_OFFSET}."
                )

    def _molecules_for_index_check(self):
        if isinstance(self.molecule, list):
            return self.molecule
        return [self.molecule]

    def _validate_groups(self):
        for group in self.groups:
            for molecule in self._molecules_for_index_check():
                max_index = (
                    molecule.num_atoms if molecule is not None else None
                )
                get_list_from_string_range(group, max_index=max_index)

    def _validate_surface_atoms(self):
        if self.surface_atoms is None:
            return
        for molecule in self._molecules_for_index_check():
            max_index = molecule.num_atoms if molecule is not None else None
            get_list_from_string_range(self.surface_atoms, max_index=max_index)

    def _validate_group_palettes(self):
        if self.colors and self.group_palettes:
            raise ValueError(
                "colors and group_palettes cannot be used together."
            )
        if not self.group_palettes:
            return
        if len(self.group_palettes) != len(self.groups):
            raise ValueError("Provide exactly one palette per group.")
        self.group_palettes = [
            self._load_palette_scheme(f"group{i}", palette)
            for i, palette in enumerate(self.group_palettes, start=1)
        ]

    @classmethod
    def builtin_palette_file(cls):
        """Return the packaged JSON file of built-in hybrid palettes."""
        return (
            Path(__file__).resolve().parent
            / "templates"
            / "hybrid_palettes.json"
        )

    @classmethod
    def write_user_palette_template(cls):
        """Copy the built-in palettes to the current working directory."""
        dest = Path.cwd() / "template_hybrid_palettes.json"
        shutil.copy(cls.builtin_palette_file(), dest)
        logger.info(f"Wrote template palette file {dest}.")
        return dest

    @classmethod
    def load_palette_schemes(cls, palette_file):
        """Load and validate named element-color schemes from *palette_file*.

        The JSON file must contain a ``schemes`` object mapping palette names
        to dictionaries of element symbols and 0-1 RGB colors. Partial
        palettes are allowed.

        Returns:
            dict[str, dict[str, list[float]]]: Scheme name to element RGB maps.

        Raises:
            ValueError: If the file is missing, unreadable, or fails schema
                or color validation.
        """
        path = Path(palette_file)
        if not path.is_file():
            raise ValueError(f"Palette file not found: {palette_file}")

        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            message = f"Invalid JSON in palette file {palette_file}: {exc}."
            try:
                template_file = cls.write_user_palette_template()
            except OSError:
                template_file = None
            if template_file is not None:
                message += f" Wrote template JSON file {template_file}."
            raise ValueError(message) from exc
        except OSError as exc:
            raise ValueError(
                f"Could not read palette file {palette_file}: {exc}"
            ) from exc

        if not isinstance(payload, dict) or "schemes" not in payload:
            raise ValueError(
                "Palette file schema is invalid: expected a JSON object "
                "with a 'schemes' mapping."
            )

        schemes = payload["schemes"]
        if not isinstance(schemes, dict):
            raise ValueError(
                "Palette file schema is invalid: 'schemes' must be an object "
                "of named palettes."
            )

        loaded = {}
        for name, scheme in schemes.items():
            if not isinstance(name, str) or not name:
                raise ValueError(
                    "Palette file schema is invalid: palette names must be "
                    "non-empty strings."
                )
            loaded[name] = cls._load_palette_scheme(name, scheme)
        return loaded

    @classmethod
    def load_hybrid_palette_schemes(cls, palette_file=None):
        """Return preset palettes, updated by *palette_file* when given.

        Schemes in *palette_file* override presets with the same name and add
        names that the presets do not define.
        """
        schemes = cls.load_palette_schemes(cls.builtin_palette_file())
        if palette_file is not None:
            schemes.update(cls.load_palette_schemes(palette_file))
        return schemes

    @staticmethod
    def resolve_group_palettes(
        palette_names, schemes, group_count, allow_extra=False
    ):
        """Return one resolved palette per atom group.

        Args:
            palette_names: Palette names in ``-G/--groups`` order.
            schemes: Mapping returned by :meth:`load_hybrid_palette_schemes`.
            group_count: Number of atom groups.
            allow_extra: If True, extra names after the first
                ``group_count`` entries are ignored.

        Returns:
            list[dict[str, list[float]]]: Palettes aligned with the groups.
        """
        if allow_extra:
            if len(palette_names) < group_count:
                raise ValueError(
                    "Provide at least one --palette-file scheme per "
                    "-G/--groups group."
                )
            palette_names = palette_names[:group_count]
        elif len(palette_names) != group_count:
            raise ValueError(
                "Provide exactly one -P/--palette name per -G/--groups group."
            )

        resolved = []
        for name in palette_names:
            if name not in schemes:
                raise ValueError(f"Unknown palette name '{name}'.")
            resolved.append(schemes[name])
        return resolved

    @classmethod
    def _load_palette_scheme(cls, name, scheme):
        """Validate one named palette and its 0-1 RGB colors."""
        if not isinstance(scheme, dict):
            raise ValueError(
                f"Palette file schema is invalid: palette '{name}' must be "
                "an object of element colors."
            )

        loaded = {}
        for symbol, color in scheme.items():
            element = cls._validated_element_symbol(symbol, name)
            loaded[element] = cls._validated_rgb_color(color, element, name)
        return loaded

    @classmethod
    def _validated_element_symbol(cls, symbol, palette_name):
        """Return *symbol* when it is a canonical element symbol."""
        if not isinstance(symbol, str) or not symbol:
            raise ValueError(
                f"Invalid element symbol {symbol!r} in palette "
                f"'{palette_name}'."
            )
        if symbol not in _PERIODIC_TABLE.PERIODIC_TABLE:
            raise ValueError(
                f"Invalid element symbol '{symbol}' in palette "
                f"'{palette_name}'."
            )
        if _PERIODIC_TABLE.to_atomic_number(symbol) < 1:
            raise ValueError(
                f"Invalid element symbol '{symbol}' in palette "
                f"'{palette_name}'."
            )
        return symbol

    @staticmethod
    def _validated_rgb_color(color, element, palette_name):
        """Return a 0-1 RGB triplet for a palette color."""
        if (
            not isinstance(color, list)
            or len(color) != 3
            or not all(is_number(component) for component in color)
            or not all(0 <= component <= 1 for component in color)
        ):
            raise ValueError(
                f"Invalid color value {color!r} for element {element} in "
                f"palette '{palette_name}'. Use a 0-1 RGB list, "
                "e.g. [0.42, 0.46, 0.52]."
            )
        return [float(component) for component in color]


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
