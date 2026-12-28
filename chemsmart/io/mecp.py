"""CHEMSMART MECP file conventions and backend-independent reports.

State A/B means state 1/2 for both engines. Energies are in Hartree,
Cartesian coordinates in Angstrom, gradients in Hartree/Bohr, and
projected frequencies in cm^-1. Native engine files retain their formats.
"""

import os
from dataclasses import dataclass, field

import numpy as np

from chemsmart.utils.constants import (
    MECP_FREQUENCY_HEADER,
    MECP_FREQUENCY_TERMINATION_MARKER,
)
from chemsmart.utils.mixins import FileMixin

CONVERGENCE_CRITERIA = {
    "energy_diff": ("energy_diff_tol", "Hartree"),
    "pgrad_max": ("force_max_tol", "Hartree/Bohr"),
    "pgrad_rms": ("force_rms_tol", "Hartree/Bohr"),
    "disp_max": ("disp_max_tol", "Bohr"),
    "disp_rms": ("disp_rms_tol", "Bohr"),
}

PROJECTED_FREQUENCY_HEADER = "Projected MECP frequencies (cm^-1):"

#: Mass-weighted projected-Hessian eigenvalues below minus this value, in
#: Hartree/(Bohr^2 amu), count as significant negative seam curvature.
SEAM_CURVATURE_TOLERANCE = 1.0e-6
SEAM_CURVATURE_CRITERION = (
    f"mass_weighted_eigenvalue < -{SEAM_CURVATURE_TOLERANCE:.0e} "
    "Hartree/(Bohr^2 amu)"
)


@dataclass(frozen=True)
class MECPResult:
    """Selected MECP result; energies in Hartree and positions in Angstrom.

    ``is_minimum`` is None when no minimum check was completed. Projected
    frequencies are distinct from backend-native frequency tables.
    """

    energy_a: float | None
    energy_b: float | None
    energy_difference: float | None
    positions_angstrom: tuple | None
    symbols: tuple | None
    is_minimum: bool | None
    projected_frequencies: tuple | None
    source: str
    quality_status: str | None = None
    minimum_check_method: str | None = None


@dataclass(frozen=True, eq=False)
class ProjectedFrequencyAnalysis:
    """Projected vibrational analysis at one geometry on the crossing seam.

    Frequencies are signed wavenumbers in cm^-1; a negative value denotes
    an imaginary mode. ``n_projected`` counts the mass-weighted directions
    removed before diagonalisation. ``eigenvalues`` are the matching
    mass-weighted curvatures in Hartree/(Bohr^2 amu), when available.
    ``source``, ``surface`` and ``electronic_energy`` describe frequencies
    taken from a backend's native output rather than computed here.
    """

    frequencies: np.ndarray
    n_projected: int
    modes: np.ndarray | None = None
    eigenvalues: np.ndarray | None = None
    source: str | None = None
    surface: str | None = None
    electronic_energy: float | None = None

    @property
    def n_imaginary(self):
        """Number of modes with a negative (imaginary) frequency."""
        return int(np.sum(np.asarray(self.frequencies) < 0.0))


@dataclass(frozen=True, eq=False)
class SeamAnalysis:
    """Seam-minimum analysis at one MECP geometry, fixed once computed.

    Energies are in Hartree and positions in Angstrom. ``n_negative``
    counts significant negative curvatures under ``minimum_criterion``,
    which names how that count was made, because sources differ.
    ``hessian_eigenvalues`` and ``n_projected`` describe the Cartesian
    seam Hessian and are absent for native-backend frequencies.
    """

    energy_a: float
    energy_b: float
    positions_angstrom: np.ndarray
    atomic_masses: np.ndarray
    multiplicity_a: int
    multiplicity_b: int
    n_negative: int
    minimum_criterion: str
    hessian_eigenvalues: np.ndarray | None = None
    n_projected: int | None = None
    lagrange_multiplier: float | None = None
    frequency_analysis: ProjectedFrequencyAnalysis | None = None
    state_output_files: dict = field(default_factory=dict)
    # Point-group detection is not available on Molecule, so default to
    # the conservative C1 symmetry number.
    rotational_symmetry_number: int = 1

    @property
    def energy_diff(self):
        """E_A - E_B in Hartree."""
        return self.energy_a - self.energy_b

    @property
    def mecp_energy(self):
        """Mean of the two state energies in Hartree."""
        return 0.5 * (self.energy_a + self.energy_b)

    @property
    def is_minimum(self):
        return self.n_negative == 0

    def write_seam_check_log(self, filename, label, h, step_prefix, method):
        """Write the seam-minimum verification results to a log file."""
        if self.hessian_eigenvalues is None:
            raise ValueError(
                "A seam-check log requires the projected seam Hessian."
            )
        with open(filename, "w", encoding="utf-8") as f:
            f.write("CHEMSMART MECP seam-minimum verification\n")
            f.write(f"hessian_method={method}\n")
            f.write(
                f"label={label} "
                + (f"hess_step={h:.2e} Bohr " if method == "numerical" else "")
                + f"check_step_start={step_prefix}\n"
            )
            f.write(
                f"energy_diff={self.energy_diff:+.6e} Hartree "
                f"n_projected={self.n_projected} "
                f"lagrange_multiplier={self.lagrange_multiplier:+.8e}\n"
            )
            verdict = (
                "MECP MINIMUM" if self.is_minimum else "SADDLE POINT ON SEAM"
            )
            f.write(
                "n_significant_negative_mass_weighted_eigenvalues="
                f"{self.n_negative}  {verdict}\n"
            )
            f.write(f"Minimum test: {self.minimum_criterion}.\n")
            f.write("\nEigenvalues of H_eff (Hartree/Bohr^2):\n")
            for i, ev in enumerate(self.hessian_eigenvalues):
                flag = "  ** NEGATIVE **" if ev < 0.0 else ""
                f.write(f"  mode {i + 1:4d}: {ev:+.6e}{flag}\n")

    def write_frequency_log(self, filename, label, symbols, h, method):
        """Write projected MECP frequencies and Cartesian normal modes."""
        vibrations = self.frequency_analysis
        if vibrations is None:
            raise ValueError(
                "A frequency log requires a projected frequency analysis."
            )
        positions = np.asarray(self.positions_angstrom, dtype=float)
        masses = np.asarray(self.atomic_masses, dtype=float)
        frequencies = np.asarray(vibrations.frequencies, dtype=float)

        with open(filename, "w", encoding="utf-8") as output:
            output.write(f"{MECP_FREQUENCY_HEADER}\n")
            output.write(f"label={label}\n")
            output.write(f"hessian_method={method}\n")
            if method == "numerical":
                output.write(f"hess_step={h:.6e} Bohr\n")
            output.write(f"energy_A={self.energy_a:+.12f} Hartree\n")
            output.write(f"energy_B={self.energy_b:+.12f} Hartree\n")
            output.write(f"mecp_energy={self.mecp_energy:+.12f} Hartree\n")
            output.write(
                f"energy_difference={self.energy_diff:+.6e} Hartree\n"
            )
            if self.lagrange_multiplier is not None:
                output.write(
                    f"lagrange_multiplier={self.lagrange_multiplier:+.8e}\n"
                )
            for key, value in (
                ("frequency_source", vibrations.source),
                ("frequency_surface", vibrations.surface),
                ("electronic_energy", vibrations.electronic_energy),
            ):
                if value is not None:
                    output.write(f"{key}={value}\n")
            output.write(f"n_atoms={len(symbols)}\n")
            output.write(f"n_projected={vibrations.n_projected}\n")
            output.write(f"n_modes={len(frequencies)}\n")
            output.write(
                f"n_imaginary={vibrations.n_imaginary}\n"
                f"n_significant_imaginary={self.n_negative}\n"
                f"minimum_criterion={self.minimum_criterion}\n\n"
            )
            output.write(
                f"multiplicity_A={self.multiplicity_a}\n"
                f"multiplicity_B={self.multiplicity_b}\n"
                "rotational_symmetry_number="
                f"{self.rotational_symmetry_number}\n\n"
            )

            output.write("Geometry (Angstrom) and masses (amu):\n")
            for symbol, position, mass in zip(symbols, positions, masses):
                output.write(
                    f"{symbol:>3s} {position[0]:+16.8f} "
                    f"{position[1]:+16.8f} {position[2]:+16.8f} "
                    f"{mass:12.8f}\n"
                )

            output.write(f"\n{PROJECTED_FREQUENCY_HEADER}\n")
            for index, frequency in enumerate(frequencies, 1):
                output.write(f"mode {index:4d}: {frequency:+14.6f}\n")

            modes = [] if vibrations.modes is None else vibrations.modes
            if vibrations.modes is not None:
                output.write(
                    "\nCartesian normal modes "
                    "(mass-unweighted, unit-normalized):\n"
                )
            for mode_index, mode in enumerate(modes, 1):
                frequency = frequencies[mode_index - 1]
                output.write(
                    f"mode {mode_index:4d} frequency={frequency:+.6f} cm^-1\n"
                )
                mode_vectors = np.asarray(mode).reshape(len(symbols), 3)
                for atom_index, (symbol, vector) in enumerate(
                    zip(symbols, mode_vectors), 1
                ):
                    output.write(
                        f"{atom_index:5d} {symbol:>3s} "
                        f"{vector[0]:+14.8f} {vector[1]:+14.8f} "
                        f"{vector[2]:+14.8f}\n"
                    )
                output.write("\n")

            output.write(f"\n{MECP_FREQUENCY_TERMINATION_MARKER}\n")


@dataclass(frozen=True)
class MECPFiles:
    """One naming convention for CHEMSMART files and engine sub-jobs."""

    folder: str
    label: str

    def path(self, suffix):
        return os.path.join(self.folder, f"{self.label}_{suffix}")

    @property
    def optimization_folder(self):
        return self.path("optimization")

    @property
    def final_report(self):
        return self.path("final_report.log")

    @property
    def frequencies(self):
        return self.path("mecp_freq.log")

    @property
    def follow_folder(self):
        return self.path("seam_follow")

    def hessian_folder(self, method):
        return self.path(f"{method}_frequency")

    def seam_check(self, method):
        return os.path.join(
            self.hessian_folder(method), f"{self.label}_seam_check.log"
        )

    def state_label(self, step, state, checkpoint_tag=None):
        """Sub-job label for one state; integer steps become ``step<N>``."""
        if not isinstance(step, str):
            prefix = f"{checkpoint_tag}_" if checkpoint_tag else ""
            step = f"{prefix}step{step}"
        return f"{self.label}_{step}_{state}"

    def reference_outputs(self, reference_step, method, extension):
        return {
            state: os.path.join(
                self.hessian_folder(method),
                self.state_label(reference_step, state) + extension,
            )
            for state in ("A", "B")
        }


def state_energy_lines(energy_a, energy_b, energy_difference=None):
    """Canonical two-state energy fields, including explicit units."""
    both_known = energy_a is not None and energy_b is not None
    if energy_difference is None and both_known:
        energy_difference = energy_a - energy_b
    values = {
        "energy_A": energy_a,
        "energy_B": energy_b,
        "energy_difference": energy_difference,
        "mecp_energy": 0.5 * (energy_a + energy_b) if both_known else None,
    }
    lines = []
    for name, value in values.items():
        if value is None:
            lines.append(f"{name}=NA")
        elif name == "energy_difference":
            lines.append(f"{name}={value:+.6e} Hartree")
        else:
            lines.append(f"{name}={value:+.12f} Hartree")
    return lines


class MECPReportFile(FileMixin):
    """A CHEMSMART MECP log carrying ``key=value`` metadata lines.

    Contents are read on every access rather than cached, because jobs
    delete and rewrite these files during a run.
    """

    def __init__(self, filename):
        self.filename = filename

    @property
    def exists(self):
        return os.path.isfile(self.filename)

    def _read_lines(self):
        if not self.exists:
            return []
        with open(self.filename, encoding="utf-8") as stream:
            return stream.readlines()

    @staticmethod
    def _parse_fields(lines):
        return dict(
            line.strip().split("=", 1) for line in lines if "=" in line
        )

    @property
    def fields(self):
        """Key=value metadata; later fields override earlier ones.

        Empty when the file does not exist.
        """
        return self._parse_fields(self._read_lines())


class MECPFinalReport(MECPReportFile):
    """The backend-independent final MECP report: one schema, read and write.

    The writer and reader share the section markers below, so the format
    is defined in one place.
    """

    TITLE = "CHEMSMART final MECP result"
    GEOMETRY_HEADER = "Final geometry (Angstrom):"
    FREQUENCY_HEADER = PROJECTED_FREQUENCY_HEADER
    COMPLETED_STATUS = "COMPLETED"

    @property
    def result(self):
        """Selected completed MECP result, or None if absent or incomplete."""
        lines = self._read_lines()
        fields = self._parse_fields(lines)
        if fields.get("status") != self.COMPLETED_STATUS:
            return None

        def number(key):
            value = fields.get(key, "NA").split()[0]
            return None if value == "NA" else float(value)

        positions = []
        symbols = []
        frequencies = []
        section = None
        for line in lines:
            if line.strip() == self.GEOMETRY_HEADER:
                section = "geometry"
            elif line.strip() == self.FREQUENCY_HEADER:
                section = "frequencies"
            elif line.startswith("status="):
                section = None
            elif section == "geometry" and len(line.split()) == 4:
                parts = line.split()
                symbols.append(parts[0])
                positions.append(tuple(float(x) for x in parts[1:]))
            elif section == "frequencies" and line.strip().startswith("mode "):
                frequencies.append(float(line.split()[-1]))
        minimum = {"PASS": True, "FAIL": False}.get(fields.get("seam_minimum"))
        if fields.get("analysis_source") == "orca_native":
            minimum = {"True": True, "False": False}.get(
                fields.get("native_is_minimum")
            )
        return MECPResult(
            energy_a=number("energy_A"),
            energy_b=number("energy_B"),
            energy_difference=number("energy_difference"),
            positions_angstrom=tuple(positions) if positions else None,
            symbols=tuple(symbols) if positions else None,
            is_minimum=minimum,
            projected_frequencies=tuple(frequencies) if frequencies else None,
            source=fields.get("analysis_source", "shared_report"),
            quality_status=fields.get("quality_status"),
            minimum_check_method=(
                (
                    "orca_native_frequency"
                    if fields.get("analysis_source") == "orca_native"
                    else "projected_hessian"
                )
                if minimum is not None
                else None
            ),
        )

    def write(
        self,
        *,
        label,
        backend,
        hessian_method,
        symbols,
        positions,
        energy_a,
        energy_b,
        initial_steps,
        metrics,
        thresholds,
        analysis=None,
        frequency_only=False,
        macro_steps=0,
        selected_branch=None,
        branch_optimization_steps=None,
        state_outputs=None,
        mode=None,
        analysis_source=None,
        quality_status=None,
        native_is_minimum=None,
    ):
        """Write the report for optimization and frequency-only jobs.

        ``analysis`` is the seam analysis of the reported geometry, or None
        when no minimum check ran. Missing native convergence metrics are
        recorded as NA.
        """
        checked = analysis is not None
        minimum = analysis.is_minimum if checked else None
        seam_status = (
            ("PASS" if minimum else "FAIL") if checked else "NOT_CHECKED"
        )
        optimization = "SKIPPED" if frequency_only else "CONVERGED"
        with open(self.filename, "w", encoding="utf-8") as output:
            output.write(f"{self.TITLE}\n")
            output.write(
                f"label={label}\nbackend={backend}\n"
                f"hessian_method={hessian_method}\n"
                f"optimization={optimization}\n"
                f"initial_optimization_steps={initial_steps}\n"
                f"seam_follow_macro_steps={macro_steps}\n"
                f"seam_follow_selected_branch={selected_branch or 'none'}\n"
            )
            if mode is not None:
                output.write(f"mode={mode}\n")
            if analysis_source is not None:
                output.write(f"analysis_source={analysis_source}\n")
            if quality_status is not None:
                output.write(f"quality_status={quality_status}\n")
            if native_is_minimum is not None:
                output.write(f"native_is_minimum={native_is_minimum}\n")
            for state, path in (state_outputs or {}).items():
                relative = os.path.relpath(path, self.filepath_directory)
                output.write(f"state_output_{state}={relative}\n")
            if macro_steps:
                branch_steps = (
                    "NA"
                    if branch_optimization_steps is None
                    else branch_optimization_steps
                )
                output.write(
                    f"final_branch_optimization_steps={branch_steps}\n"
                )
            output.write(
                "\n".join(state_energy_lines(energy_a, energy_b)) + "\n"
            )
            output.write("\nFinal convergence criteria:\n")
            for name, threshold in thresholds.items():
                value = metrics.get(name)
                unit = CONVERGENCE_CRITERIA[name][1]
                if value is None:
                    output.write(
                        f"{name}: value=NA threshold={threshold:.6e} "
                        f"{unit} status=NA\n"
                    )
                    continue
                value = abs(value) if name == "energy_diff" else value
                output.write(
                    f"{name}: value={value:.6e} "
                    f"threshold={threshold:.6e} {unit} "
                    f"status={'PASS' if value <= threshold else 'FAIL'}\n"
                )
            output.write(f"\nseam_minimum={seam_status}\n")
            if checked:
                output.write(
                    f"is_minimum={minimum}\n"
                    f"significant_imaginary_modes={analysis.n_negative}\n"
                    f"frequency_file={label}_mecp_freq.log\n"
                )
            output.write(f"\n{self.GEOMETRY_HEADER}\n")
            for symbol, position in zip(symbols, np.asarray(positions)):
                output.write(
                    f"{symbol:>3s} {position[0]:+16.8f} "
                    f"{position[1]:+16.8f} {position[2]:+16.8f}\n"
                )
            if checked and analysis.frequency_analysis is not None:
                output.write(f"\n{self.FREQUENCY_HEADER}\n")
                for index, frequency in enumerate(
                    analysis.frequency_analysis.frequencies, 1
                ):
                    output.write(f"mode {index:4d}: {frequency:+14.6f}\n")
            output.write(f"status={self.COMPLETED_STATUS}\n")
        return self
