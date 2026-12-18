"""Independent checks for shared MECP curvature and thermochemistry algorithms.

These synthetic benchmarks validate implementation, not electronic-structure
accuracy or the physical accuracy of crossing-seam thermal corrections.
"""

import dataclasses
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.constants import Avogadro, Boltzmann, c, h, physical_constants

from chemsmart.analysis.thermochemistry import thermochemistry_from_file
from chemsmart.io.mecp import MECPFiles, MECPFinalReport
from chemsmart.jobs.gaussian.mecp import GaussianMECPJob
from chemsmart.jobs.gaussian.settings import GaussianMECPJobSettings
from tests.helpers import (
    compute_projected_frequencies,
    make_bare,
    make_frequency_analysis,
    make_known_spectrum_model,
    make_seam_analysis,
)


@pytest.mark.parametrize(
    "a,b,crossing_scale,alpha",
    [
        (1.0, 4.0, 2.0, 0.5),
        (-1.0, 4.0, 2.0, 0.5),
        (-1.0, 0.5, 2.0, 0.5),
        (1.0, 4.0, 2.0, 0.0),
    ],
)
def test_curved_seam_matches_exact_energy(a, b, crossing_scale, alpha):
    # EA = a*x + b*y**2/2; EB = EA - c*(x-alpha*y**2).
    # On x=alpha*y**2 the exact curvature is b+2*a*alpha.
    grad_a = np.array([a, 0.0])
    grad_b = np.array([a - crossing_scale, 0.0])
    hessian_a = np.diag([0.0, b])
    hessian_b = np.diag([0.0, b + 2 * crossing_scale * alpha])
    actual, multiplier = GaussianMECPJob.lagrangian_hessian(
        hessian_a, hessian_b, grad_a, grad_b
    )
    assert multiplier == pytest.approx(a / crossing_scale)
    assert actual[1, 1] == pytest.approx(b + 2 * a * alpha)


@pytest.mark.parametrize("linear", [False, True])
def test_mass_weighted_projection_has_known_spectrum(linear):
    positions, masses, hessian, diff_grad, expected, excluded = (
        make_known_spectrum_model(linear)
    )
    frequencies, modes, eigenvalues, n_projected = (
        compute_projected_frequencies(positions, masses, hessian, diff_grad)
    )
    np.testing.assert_allclose(
        eigenvalues, expected, rtol=1.0e-10, atol=1.0e-12
    )
    assert n_projected == excluded
    assert len(frequencies) == (3 if linear else 2)
    hartree = physical_constants["Hartree energy"][0]
    bohr = physical_constants["Bohr radius"][0]
    amu = physical_constants["atomic mass constant"][0]
    reference = np.sqrt(expected * hartree / (bohr**2 * amu)) / (
        2 * np.pi * c * 100
    )
    # ASE and scipy may use different editions of fundamental constants.
    np.testing.assert_allclose(frequencies, reference, rtol=2.0e-6)
    np.testing.assert_allclose(np.linalg.norm(modes, axis=1), 1.0)
    np.testing.assert_allclose(modes @ diff_grad.ravel(), 0.0, atol=1.0e-10)


def test_frequency_spectrum_is_translation_and_rotation_invariant():
    positions, masses, hessian, diff_grad, _, _ = make_known_spectrum_model()
    original = compute_projected_frequencies(
        positions, masses, hessian, diff_grad
    )
    rotation, _ = np.linalg.qr(
        np.array([[1.0, 2.0, 3.0], [3.0, 1.0, 2.0], [2.0, 3.0, 1.0]])
    )
    if np.linalg.det(rotation) < 0:
        rotation[:, 0] *= -1
    transform = np.kron(np.eye(3), rotation)
    changed = compute_projected_frequencies(
        positions @ rotation.T + np.array([2.0, -3.0, 4.0]),
        masses,
        transform @ hessian @ transform.T,
        diff_grad @ rotation.T,
    )
    assert original[3] == changed[3]
    np.testing.assert_allclose(original[0], changed[0], rtol=1.0e-10)


def test_state_exchange_preserves_lagrangian_hessian_and_frequencies():
    positions, masses, target, diff_grad, _, _ = make_known_spectrum_model()
    multiplier = -0.5
    grad_a = multiplier * diff_grad
    grad_b = grad_a - diff_grad
    perturbation = np.diag(np.linspace(0.01, 0.09, 9))
    hessian_a = target - multiplier * perturbation
    hessian_b = target + (1 - multiplier) * perturbation
    first, lam = GaussianMECPJob.lagrangian_hessian(
        hessian_a, hessian_b, grad_a, grad_b
    )
    second, swapped = GaussianMECPJob.lagrangian_hessian(
        hessian_b, hessian_a, grad_b, grad_a
    )
    assert swapped == pytest.approx(1 - lam)
    np.testing.assert_allclose(first, target, atol=1.0e-12)
    np.testing.assert_allclose(second, first, atol=1.0e-12)
    np.testing.assert_allclose(
        compute_projected_frequencies(positions, masses, first, diff_grad)[0],
        compute_projected_frequencies(positions, masses, second, -diff_grad)[
            0
        ],
        rtol=1.0e-10,
    )


@pytest.mark.parametrize("linear", [False, True])
def test_mecp_file_thermal_contributions_match_independent_formulas(
    tmp_path, linear
):
    positions, masses, hessian, diff_grad, _, _ = make_known_spectrum_model(
        linear
    )
    frequencies, modes, eigenvalues, excluded = compute_projected_frequencies(
        positions, masses, hessian, diff_grad
    )
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(hessian_method="numerical"),
        folder=str(tmp_path),
        label="reference",
        molecule=SimpleNamespace(symbols=["H", "C", "O"]),
    )
    result = make_seam_analysis(
        make_frequency_analysis(
            frequencies, n_projected=excluded, modes=modes
        ),
        positions_angstrom=positions,
        atomic_masses=masses,
        lagrange_multiplier=0.5,
    )
    job._write_mecp_frequency_log(result, 1.0e-3)
    analysis = thermochemistry_from_file(
        str(tmp_path / "reference_mecp_freq.log"), temperature=298.15
    )
    # Use rounded file frequencies, as the real reader does.
    stored = np.asarray(analysis.file_object.vibrational_frequencies)
    assert len(analysis.cleaned_frequencies) == len(frequencies)
    theta = h * c * 100 * stored / Boltzmann
    gas_constant = Avogadro * Boltzmann
    x = theta / 298.15
    zpe = gas_constant * np.sum(theta / 2)
    internal = gas_constant * np.sum(theta * (0.5 + 1 / np.expm1(x)))
    entropy = gas_constant * np.sum(x / np.expm1(x) - np.log(-np.expm1(-x)))
    assert analysis.zero_point_energy == pytest.approx(zpe, rel=2.0e-6)
    assert analysis.vibrational_internal_energy == pytest.approx(
        internal, rel=2.0e-6
    )
    assert analysis.vibrational_entropy == pytest.approx(entropy, rel=2.0e-6)


@pytest.mark.parametrize(
    "difference,mode,message",
    [
        ([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], "zero norm"),
        ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], "linearly dependent"),
    ],
)
def test_seam_progress_rejects_degenerate_constraints(
    difference, mode, message
):
    from chemsmart.jobs.mecp import MECPSeamMixin

    with pytest.raises(RuntimeError, match=message):
        MECPSeamMixin._constrained_seam_displacement(
            energy_diff=0.1,
            grad_a=np.asarray(difference).reshape(1, 3),
            grad_b=np.zeros((1, 3)),
            progress_error=0.0,
            progress_mode=np.asarray(mode),
            step_size=0.1,
        )


def test_seam_mode_displacement_rejects_incompatible_geometry():
    from chemsmart.jobs.mecp import MECPSeamMixin

    with pytest.raises(ValueError, match="does not match"):
        MECPSeamMixin._displace_along_mode(np.zeros((2, 3)), np.ones(3), 0.1)


def test_new_execution_invalidates_previous_final_report(make_driver_job):
    from pathlib import Path

    job = make_driver_job()
    Path(job.final_report_file).write_text(
        "status=COMPLETED\n", encoding="utf-8"
    )
    job._last_seam_result = make_seam_analysis()
    job._begin_execution()
    assert not Path(job.final_report_file).exists()
    assert job._last_seam_result is None
    with pytest.raises(RuntimeError, match="Difference gradient is too small"):
        job._mecp_displacement(0.0, np.zeros((1, 3)), np.zeros((1, 3)), 0.1)
    with pytest.raises(ValueError, match="convergence thresholds"):
        job.log_results(1, -1.0, -1.0, energy_gap_tolerance=0.1)


@pytest.mark.parametrize(
    "result",
    [
        make_seam_analysis(),
        make_seam_analysis(make_frequency_analysis([-20.0])),
        make_seam_analysis(
            make_frequency_analysis([-20.0], modes=np.zeros((0, 3)))
        ),
    ],
)
def test_seam_follow_requires_complete_projected_modes(
    make_driver_job, result
):
    job = make_driver_job()
    with pytest.raises(
        RuntimeError, match="requires projected frequency modes"
    ):
        job._follow_seam_imaginary_mode(result)


def test_constrained_seam_relaxation_converges_and_reports_exhaustion(
    make_driver_job,
):
    job = make_driver_job(max_steps=1)
    job._run_state = lambda *args, **kwargs: (
        (-1.0, np.array([[1.0, 0.0, 0.0]]))
        if args[2] == "A"
        else (-1.0, np.array([[-1.0, 0.0, 0.0]]))
    )
    coordinates = np.zeros((1, 3))
    mode = np.array([0.0, 1.0, 0.0])
    from io import StringIO

    from ase import units

    relaxed = job._optimize_on_seam_progress_plane(
        coordinates, coordinates, mode, StringIO(), 1
    )
    np.testing.assert_allclose(relaxed, coordinates)
    np.testing.assert_allclose(
        job.molecule.positions, coordinates * units.Bohr
    )
    job._is_converged = lambda **kwargs: False
    with pytest.raises(RuntimeError, match="did not converge"):
        job._optimize_on_seam_progress_plane(
            coordinates, coordinates, mode, StringIO(), 1
        )


def test_seam_follow_stops_when_negative_mode_persists(
    make_driver_job, monkeypatch
):
    from pathlib import Path

    job = make_driver_job(seam_mode_max_steps=2)
    result = make_seam_analysis(
        make_frequency_analysis(
            [-20.0],
            eigenvalues=np.array([-0.01]),
            modes=np.array([[1.0, 0.0, 0.0]]),
        ),
        n_negative=1,
    )
    calls = []

    def branch_factory(*args):
        branch = SimpleNamespace(
            molecule=SimpleNamespace(positions=np.zeros((1, 3))),
            _last_seam_result=None,
        )
        branch._optimize_on_seam_progress_plane = lambda **kwargs: kwargs[
            "positions_bohr"
        ]

        def verify(**kwargs):
            calls.append(kwargs["macro_step"])
            return result

        branch.verify_seam_minimum = verify
        return branch

    monkeypatch.setattr(job, "_new_seam_follow_branch", branch_factory)
    with pytest.raises(
        RuntimeError, match="Neither projected-mode displacement"
    ):
        job._follow_seam_imaginary_mode(result)
    assert calls == [1, 2, 1, 2]
    records = list(Path(job.mecp_files.follow_folder).glob("*_record.log"))
    assert len(records) == 2
    assert all(
        "tracked_mode=1" in path.read_text(encoding="utf-8")
        for path in records
    )


def test_seam_tracking_orients_an_opposite_signed_mode():
    from chemsmart.jobs.mecp import MECPSeamMixin

    result = make_frequency_analysis(
        [-30.0],
        modes=np.array([[-1.0, 0.0, 0.0]]),
        eigenvalues=np.array([-0.1]),
    )
    index, mode, overlap = MECPSeamMixin._overlap_tracked_negative_mode(
        result, np.array([1.0, 0.0, 0.0])
    )
    assert index == 0
    np.testing.assert_allclose(mode, [1.0, 0.0, 0.0])
    assert overlap == pytest.approx(1.0)


def test_final_report_without_optional_metadata_is_readable(tmp_path):
    from chemsmart.io.mecp import MECPFinalReport

    path = tmp_path / "report.log"
    report = MECPFinalReport(str(path))
    report.write(
        label="crossing",
        backend="gaussian",
        hessian_method="numerical",
        symbols=["H"],
        positions=np.zeros((1, 3)),
        energy_a=-1.0,
        energy_b=-1.0,
        initial_steps=1,
        metrics={},
        thresholds={},
    )
    text = path.read_text(encoding="utf-8")
    assert "status=COMPLETED" in text
    assert "mode=" not in text
    result = report.result
    assert result.energy_a == -1.0


def test_missing_report_has_no_fields_or_result(tmp_path):
    report = MECPFinalReport(str(tmp_path / "absent.log"))
    assert not report.exists
    assert report.fields == {}
    assert report.result is None


def test_report_reflects_rewritten_file(tmp_path):
    # Jobs delete and rewrite reports during a run; reads must not be cached.
    path = tmp_path / "report.log"
    report = MECPFinalReport(str(path))
    path.write_text("status=RUNNING\n", encoding="utf-8")
    assert report.fields["status"] == "RUNNING"
    assert report.result is None
    path.write_text(
        "energy_A=-1.0 Hartree\nstatus=COMPLETED\n", encoding="utf-8"
    )
    assert report.fields["status"] == "COMPLETED"
    assert report.result.energy_a == -1.0


@pytest.mark.parametrize(
    "step, checkpoint_tag, expected",
    [
        (3, None, "crossing_step3_A"),
        (3, "check", "crossing_check_step3_A"),
        ("hessian_reference", "check", "crossing_hessian_reference_A"),
    ],
)
def test_mecp_files_state_label(step, checkpoint_tag, expected):
    files = MECPFiles("folder", "crossing")
    assert files.state_label(step, "A", checkpoint_tag) == expected


def test_seam_analysis_derives_energies_and_minimum():
    analysis = make_seam_analysis(energy_a=-1.0, energy_b=-1.5)
    assert analysis.energy_diff == pytest.approx(0.5)
    assert analysis.mecp_energy == pytest.approx(-1.25)
    assert analysis.is_minimum
    assert not dataclasses.replace(analysis, n_negative=2).is_minimum
    with pytest.raises(dataclasses.FrozenInstanceError):
        analysis.n_negative = 1


def test_seam_analysis_writers_require_their_analysis(tmp_path):
    analysis = make_seam_analysis()
    with pytest.raises(ValueError, match="projected seam Hessian"):
        analysis.write_seam_check_log(
            str(tmp_path / "check.log"), "x", 1.0e-3, 1, "numerical"
        )
    with pytest.raises(ValueError, match="projected frequency analysis"):
        analysis.write_frequency_log(
            str(tmp_path / "freq.log"), "x", ["H"], 1.0e-3, "numerical"
        )
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize(
    "kwargs, message",
    [
        (
            {"initial_steps": 1, "initial_energy_a": -1.0},
            "Both initial state energies",
        ),
        ({"initial_energy_b": -1.0}, "require initial_steps"),
        ({"frequency_only": True}, "require initial_steps"),
        (
            {
                "initial_steps": 1,
                "initial_energy_a": -1.0,
                "initial_energy_b": -1.0,
                "energy_gap_tolerance": 1e-4,
            },
            "settings' convergence thresholds",
        ),
    ],
)
def test_shared_report_rejects_incomplete_or_conflicting_context(
    kwargs, message
):
    job = make_bare(GaussianMECPJob)
    with pytest.raises(ValueError, match=message):
        job.log_results(**kwargs)
