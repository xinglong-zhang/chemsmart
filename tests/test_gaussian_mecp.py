"""Tests for Gaussian MECP optimization, analysis, and output export."""

import dataclasses
import os
import re
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import click
import numpy as np
import pytest

from chemsmart.analysis.thermochemistry import (
    MECPProjectedFrequencyOutput,
    MECPThermochemistry,
    Thermochemistry,
    thermochemistry_from_file,
)
from chemsmart.cli.gaussian.link import link
from chemsmart.cli.gaussian.mecp import mecp
from chemsmart.cli.gaussian.mecp_options import add_mecp_method_suffix
from chemsmart.io.gaussian.output import Gaussian16Output
from chemsmart.io.mecp import SEAM_CURVATURE_CRITERION
from chemsmart.io.molecules.structure import Molecule
from chemsmart.jobs.gaussian.mecp import GaussianMECPJob
from chemsmart.jobs.gaussian.runner import GaussianJobRunner
from chemsmart.jobs.gaussian.settings import (
    GaussianJobSettings,
    GaussianLinkJobSettings,
    GaussianMECPJobSettings,
)
from chemsmart.jobs.gaussian.writer import GaussianInputWriter
from chemsmart.jobs.job import Job
from chemsmart.jobs.mecp import SeamFollowBranch
from chemsmart.jobs.thermochemistry.job import ThermochemistryJob
from chemsmart.utils.cli import CtxObjArguments, _add_subcommand_info_to_ctx
from chemsmart.utils.mixins import FileMixin
from chemsmart.utils.utils import remove_word_from_parenthesized_option
from tests.helpers import (
    make_bare,
    make_frequency_analysis,
    make_known_spectrum_model,
    make_seam_analysis,
)


@pytest.mark.parametrize(
    "label,expected",
    [
        ("sample", "sample_mecp"),
        ("sample_harvey_mecp", "sample_harvey_mecp"),
    ],
)
def test_export_preserves_original_log_and_readable_geometry(
    tmp_path, label, expected
):
    job = make_bare(GaussianMECPJob, folder=str(tmp_path), label=label)
    source = (
        Path(__file__).parent
        / "data/GaussianTests/outputs/bromochloromethane_full_gen.log"
    )
    job._export_final_gaussian_logs({"A": str(source), "B": str(source)})
    for name in (f"{expected}.log", f"{expected}_B.log"):
        exported = tmp_path / name
        assert exported.read_bytes() == source.read_bytes()
        np.testing.assert_allclose(
            Molecule.from_filepath(str(exported)).positions,
            Molecule.from_filepath(str(source)).positions,
        )


def test_missing_state_does_not_publish_partial_export(tmp_path):
    job = make_bare(GaussianMECPJob, folder=str(tmp_path), label="sample")
    source = tmp_path / "source.log"
    source.write_text("state A", encoding="utf-8")
    with pytest.raises(RuntimeError, match="Missing final state B"):
        job._export_final_gaussian_logs(
            {"A": str(source), "B": str(tmp_path / "missing.log")}
        )
    assert not Path(job.final_gaussian_logs["A"]).exists()


def test_remove_arbitrary_word_from_parenthesized_option():
    match = re.fullmatch(r"(\w+)=\(([^)]*)\)", "opt=(calcfc,modredundant)")

    assert (
        remove_word_from_parenthesized_option(match, "calcfc")
        == "opt=(modredundant)"
    )
    assert remove_word_from_parenthesized_option(match, "MODREDUNDANT") == (
        "opt=(calcfc)"
    )


def test_first_mecp_step_removes_unavailable_guess_read():
    remove_read = GaussianMECPJob._route_without_guess_read

    assert remove_read("scf=xqc guess=read nosymm") == "scf=xqc nosymm"
    assert remove_read("guess=(mix,read) nosymm") == "guess=(mix) nosymm"
    assert remove_read("guess=(read) nosymm") == "nosymm"
    assert remove_read("scf=xqc nosymm") == "scf=xqc nosymm"


@pytest.mark.parametrize("keyword", ["nosymm", "NoSymm", "nosymmetry"])
def test_mecp_accepts_disabled_symmetry_keywords(keyword):
    ensure_nosymm = GaussianMECPJob._with_required_nosymm

    route = f"{keyword} scf=xqc"
    assert ensure_nosymm(route) == route


@pytest.mark.parametrize("keyword", ["symm", "symmetry", "symmetry=loose"])
def test_mecp_rejects_enabled_symmetry_keywords(keyword):
    ensure_nosymm = GaussianMECPJob._with_required_nosymm

    with pytest.raises(ValueError, match="requires nosymm"):
        ensure_nosymm(keyword)


def test_mecp_adds_nosymm_when_symmetry_is_unspecified():
    assert GaussianMECPJob._with_required_nosymm("scf=xqc") == (
        "scf=xqc nosymm"
    )


def test_gaussian_spin_squared_parser_returns_final_values():
    output = make_bare(Gaussian16Output)
    output.__dict__["contents"] = [
        "S**2 before annihilation     2.1040, after     2.0060",
        "S**2 before annihilation     2.0550, after     2.0015",
    ]

    assert output.spin_squared_before_annihilation == pytest.approx(2.0550)
    assert output.spin_squared_after_annihilation == pytest.approx(2.0015)

    output.__dict__["contents"] = ["no spin contamination data"]
    output.__dict__.pop("_final_spin_squared_values", None)
    assert output.spin_squared_before_annihilation is None
    assert output.spin_squared_after_annihilation is None


def test_gaussian_header_reuses_rolling_checkpoint():
    job = SimpleNamespace(
        label="mecp_step2_A",
        chkfile="steps/mecp_A.chk",
        oldchkfile="steps/mecp_A.chk",
        settings=SimpleNamespace(chk=True),
        jobrunner=SimpleNamespace(num_cores=4, mem_gb=8),
    )
    output = StringIO()

    GaussianInputWriter(job)._write_gaussian_header(output)

    assert output.getvalue().splitlines()[0] == "%chk=mecp_A.chk"
    assert "%oldchk" not in output.getvalue().lower()


def test_seam_checkpoint_cleanup_preserves_final_mecp_checkpoints(
    monkeypatch,
):
    job = make_bare(
        GaussianMECPJob,
        _state_checkpoint_files={
            (None, "A"): "mecp_A.chk",
            (None, "B"): "mecp_B.chk",
            ("check", "A"): "mecp_check_A.chk",
            ("check", "B"): "mecp_check_B.chk",
        },
    )
    removed = []
    monkeypatch.setattr("os.path.isfile", lambda path: True)
    monkeypatch.setattr("os.remove", removed.append)

    job._remove_checkpoint_set("check")

    assert removed == ["mecp_check_A.chk", "mecp_check_B.chk"]
    assert job._state_checkpoint_files == {
        (None, "A"): "mecp_A.chk",
        (None, "B"): "mecp_B.chk",
    }


def test_mecp_scratch_jobs_are_grouped_in_steps_folder():
    runner = make_bare(GaussianJobRunner, _scratch_dir="/scratch/project")
    job = Job(molecule=None, label="mecp_step2_A", jobrunner=runner)
    job.PROGRAM = "gaussian"
    job.scratch_parent_folder = "mecp_steps"

    scratch_directory = runner._scratch_job_directory(job)

    assert scratch_directory == os.path.join(
        "/scratch/project", "mecp_steps", "gaussian_mecp_step2_A"
    )


def test_inverse_bfgs_update_satisfies_secant_condition():
    inv_hessian = np.diag([0.7, 1.1, 1.6])
    delta_x = np.array([0.12, -0.04, 0.08])
    delta_g = np.array([0.20, -0.03, 0.10])

    updated = GaussianMECPJob._update_inverse_hessian(
        inv_hessian, delta_x, delta_g
    )

    np.testing.assert_allclose(updated @ delta_g, delta_x, atol=1.0e-12)
    np.testing.assert_allclose(updated, updated.T, atol=1.0e-14)
    assert np.all(np.linalg.eigvalsh(updated) > 0.0)


def test_inverse_bfgs_update_accepts_negative_curvature_like_easymecp():
    inv_hessian = np.eye(3)
    delta_x = np.array([1.0, 0.0, 0.0])
    delta_g = np.array([-1.0, 0.0, 0.0])

    updated = GaussianMECPJob._update_inverse_hessian(
        inv_hessian, delta_x, delta_g
    )

    np.testing.assert_allclose(updated @ delta_g, delta_x)
    assert np.linalg.eigvalsh(updated).min() < 0.0


def test_inverse_bfgs_update_skips_singular_secant_pair():
    inv_hessian = np.eye(3)
    delta_x = np.zeros(3)
    delta_g = np.ones(3)

    updated = GaussianMECPJob._update_inverse_hessian(
        inv_hessian, delta_x, delta_g
    )

    np.testing.assert_array_equal(updated, inv_hessian)


def test_removed_harvey_bfgs_setting_is_rejected():
    with pytest.raises(ValueError, match="Unknown MECP step_size_method"):
        GaussianMECPJobSettings(step_size_method="harvey_bfgs")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_steps": 0},
        {"hess_step_size": 0.0},
        {"step_size_min": 2.0, "step_size_max": 1.0},
        {"multiplicity_a": 0},
        {"multiplicity_a": 1, "multiplicity_b": 1},
    ],
)
def test_invalid_mecp_settings_are_rejected(kwargs):
    with pytest.raises(ValueError):
        GaussianMECPJobSettings(**kwargs)


def test_reduced_hessian_preserves_negative_seam_curvature():
    hessian = np.diag([-2.0, 0.0, 3.0])
    projected = [np.array([0.0, 1.0, 0.0])]

    reduced = GaussianMECPJob._reduced_hessian(hessian, projected)
    eigenvalues = np.linalg.eigvalsh(reduced)

    np.testing.assert_allclose(eigenvalues, [-2.0, 3.0], atol=1.0e-12)


def test_projected_mecp_frequencies_have_3n_minus_7_modes():
    job = make_bare(
        GaussianMECPJob,
        molecule=SimpleNamespace(
            symbols=["H", "H", "H"],
            most_abundant_masses=np.ones(3),
        ),
    )
    positions = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    diff_grad = np.array([[1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])

    frequencies, modes, eigenvalues, n_projected = (
        job._projected_frequencies_and_modes(np.eye(9), positions, diff_grad)
    )

    assert n_projected == 7
    assert frequencies.shape == (2,)
    assert modes.shape == (2, 9)
    assert eigenvalues.shape == (2,)
    assert np.all(frequencies > 0.0)
    np.testing.assert_allclose(np.linalg.norm(modes, axis=1), 1.0)


def test_mass_weighted_frequency_preserves_imaginary_mode_sign():
    positive = GaussianMECPJob._frequency_from_mass_weighted_eigenvalue(1.0)
    negative = GaussianMECPJob._frequency_from_mass_weighted_eigenvalue(-1.0)

    assert positive > 0.0
    assert negative == pytest.approx(-positive)


@pytest.mark.parametrize("jobtype", ["mecp", "opt"])
def test_linear_thermochemistry_preserves_mecp_mode_count(jobtype):
    analysis = make_bare(
        Thermochemistry,
        file_object=SimpleNamespace(
            jobtype=jobtype,
            freq=True,
            vibrational_frequencies=[100.0, 200.0, 300.0],
        ),
        molecule=SimpleNamespace(num_atoms=3),
        rotational_mode="physical",
        effective_rotational_constants_in_Hz=np.array([1.0e10]),
        check_imaginary_frequencies=True,
    )

    expected = [100.0, 200.0, 300.0]
    if jobtype == "opt":
        expected.append(100.0)
    assert analysis.cleaned_frequencies == expected


@pytest.mark.parametrize("jobtype", ["mecp", "opt"])
def test_mecp_may_have_one_frequency_fewer(jobtype, caplog):
    """3N-7 modes are complete at a crossing point, but not at a minimum."""
    analysis = make_bare(
        Thermochemistry,
        filename="water.log",
        file_object=SimpleNamespace(
            jobtype=jobtype,
            freq=True,
            vibrational_frequencies=[1600.0, 3700.0],
            num_frozen_atoms=0,
        ),
        molecule=SimpleNamespace(num_atoms=3, translation_vectors=None),
        check_imaginary_frequencies=True,
    )

    analysis.check_number_of_frequencies()
    warned = "has 2 frequencies for 3 atoms" in caplog.text
    assert warned is (jobtype == "opt")


def test_mecp_frequency_log_is_accepted_by_thermochemistry(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(hessian_method="numerical"),
        folder=str(tmp_path),
        label="crossing",
        molecule=SimpleNamespace(symbols=["H", "H"]),
    )
    result = make_seam_analysis(
        make_frequency_analysis(
            [1234.5],
            n_projected=6,
            modes=np.array([[0.5, 0.0, 0.0, -0.5, 0.0, 0.0]]),
        ),
        positions_angstrom=np.array([[0.0, 0.0, 0.0], [0.7, 0.0, 0.0]]),
        atomic_masses=np.array([1.007825, 1.007825]),
        energy_b=-0.99998,
        lagrange_multiplier=0.5,
    )

    job._write_mecp_frequency_log(result, 1.0e-3)
    frequency_file = tmp_path / "crossing_mecp_freq.log"
    frequency_output = MECPProjectedFrequencyOutput(str(frequency_file))
    thermochemistry = thermochemistry_from_file(
        str(frequency_file),
        temperature=298.15,
        electronic_degeneracy=4,
    )
    thermochemistry_job = ThermochemistryJob.from_filename(
        str(frequency_file),
        jobrunner=object(),
    )

    assert isinstance(frequency_output, FileMixin)
    assert frequency_output.normal_termination
    assert frequency_output.freq
    assert frequency_output.symbols == ["H", "H"]
    assert frequency_output.vibrational_frequencies == pytest.approx([1234.5])
    assert isinstance(thermochemistry, MECPThermochemistry)
    assert isinstance(thermochemistry, Thermochemistry)
    assert "_load_molecule" not in MECPThermochemistry.__dict__
    assert thermochemistry.jobtype == "mecp"
    assert thermochemistry.vibrational_frequencies == pytest.approx([1234.5])
    assert thermochemistry.file_object.energies == pytest.approx([-0.99999])
    assert thermochemistry.multiplicity == 4
    assert thermochemistry.rotational_symmetry_number == 1
    assert thermochemistry_job.molecule.symbols == ["H", "H"]
    assert thermochemistry_job.label == "crossing_mecp_freq"

    result = dataclasses.replace(
        result,
        frequency_analysis=dataclasses.replace(
            result.frequency_analysis, frequencies=np.array([-1.0])
        ),
    )
    job._write_mecp_frequency_log(result, 1.0e-3)
    contents = frequency_file.read_text(encoding="utf-8")
    assert "n_imaginary=1\n" in contents
    assert "n_significant_imaginary=0\n" in contents
    assert f"minimum_criterion={SEAM_CURVATURE_CRITERION}\n" in contents
    assert contents.rstrip().endswith(
        MECPProjectedFrequencyOutput.TERMINATION_MARKER
    )


def test_mecp_frequency_status_is_determined_from_file_content(tmp_path):
    frequency_file = tmp_path / "incomplete_mecp_freq.log"
    frequency_file.write_text(
        f"{MECPProjectedFrequencyOutput.HEADER}\n",
        encoding="utf-8",
    )

    output = MECPProjectedFrequencyOutput(str(frequency_file))

    assert not output.normal_termination
    assert not output.freq
    with pytest.raises(ValueError, match="did not terminate normally"):
        thermochemistry_from_file(str(frequency_file), temperature=298.15)

    frequency_file.write_text(
        f"{MECPProjectedFrequencyOutput.HEADER}\n"
        f"{MECPProjectedFrequencyOutput.FREQUENCIES_HEADER}\n"
        f"{MECPProjectedFrequencyOutput.TERMINATION_MARKER}\n",
        encoding="utf-8",
    )
    output = MECPProjectedFrequencyOutput(str(frequency_file))

    assert output.normal_termination
    assert output.freq


def test_lagrangian_hessian_weight_is_not_forced_to_average():
    grad_a = np.array([2.0, 0.0])
    grad_b = np.array([-1.0, 0.0])
    hessian_a = np.diag([1.0, 2.0])
    hessian_b = np.diag([4.0, 8.0])
    hessian, multiplier = GaussianMECPJob.lagrangian_hessian(
        hessian_a, hessian_b, grad_a, grad_b
    )

    assert multiplier == pytest.approx(2.0 / 3.0)
    np.testing.assert_allclose(
        hessian, (1.0 / 3.0) * hessian_a + (2.0 / 3.0) * hessian_b
    )


def test_optimizer_state_round_trip(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        label="restartable",
        molecule=SimpleNamespace(
            symbols=["H", "H"], positions=np.zeros((2, 3))
        ),
        settings=SimpleNamespace(step_size_method="harvey"),
    )
    positions = np.arange(6, dtype=float).reshape(2, 3)
    inverse_hessian = np.eye(6)

    job._save_optimizer_state(
        next_step=12,
        positions_bohr=positions,
        current_step_size=0.1,
        prev_merit=None,
        prev_positions=None,
        prev_proj_grad=None,
        inv_hessian=inverse_hessian,
        prev_eff_grad=np.ones(6),
        prev_positions_bfgs=positions - 0.1,
    )
    restored = job._load_optimizer_state()

    assert restored["next_step"] == 12
    assert restored["prev_merit"] is None
    assert restored["prev_positions"] is None
    np.testing.assert_array_equal(restored["positions_bohr"], positions)
    np.testing.assert_array_equal(restored["inv_hessian"], inverse_hessian)


def test_optimizer_state_rejects_method_change(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        label="restartable",
        molecule=SimpleNamespace(symbols=["H"], positions=np.zeros((1, 3))),
        settings=SimpleNamespace(step_size_method="harvey"),
    )
    job._save_optimizer_state(
        next_step=2,
        positions_bohr=np.zeros((1, 3)),
        current_step_size=0.1,
        prev_merit=None,
        prev_positions=None,
        prev_proj_grad=None,
        inv_hessian=np.eye(3),
        prev_eff_grad=np.zeros(3),
        prev_positions_bfgs=np.zeros((1, 3)),
    )
    job.settings.step_size_method = "bb"

    with pytest.raises(RuntimeError, match="optimizer method differs"):
        job._load_optimizer_state()


def test_job_is_complete_requires_post_verification_marker(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(),
        folder=str(tmp_path),
        label="verified",
    )
    report = Path(job.optimization_report_file)
    report.parent.mkdir()
    report.write_text("Optimization converged at step 8.\n", encoding="utf-8")

    assert job._job_is_complete() is False

    report.write_text("Converged at step 8.\n", encoding="utf-8")
    assert job._job_is_complete() is True


def test_mecp_output_paths_follow_functional_layout(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(hessian_method="numerical"),
        folder=str(tmp_path),
        label="crossing",
    )

    assert (
        Path(job.final_report_file) == tmp_path / "crossing_final_report.log"
    )
    assert Path(job.optimization_report_file) == (
        tmp_path / "crossing_optimization" / "crossing_report.log"
    )
    assert Path(job.trajectory_file) == (
        tmp_path / "crossing_optimization" / "crossing_traj.xyz"
    )
    assert (
        Path(job.frequency_type_folder)
        == tmp_path / "crossing_numerical_frequency"
    )


def test_state_subjobs_are_routed_by_calculation_phase(tmp_path, monkeypatch):
    import chemsmart.jobs.gaussian.mecp as mecp_module

    calls = []

    class Molecule:
        symbols = ["H"]

        def __init__(self):
            self.positions = np.zeros((1, 3))

        def copy(self):
            return Molecule()

    class FakeSubjob:
        def __init__(self, **kwargs):
            self.label = kwargs["label"]
            self.scratch_parent_folder = kwargs["scratch_parent_folder"]
            self.chkfile = str(tmp_path / "missing.chk")

        def set_folder(self, folder):
            self.folder = folder

        def run(self):
            calls.append(
                (self.label, Path(self.folder), self.scratch_parent_folder)
            )

        def _output(self):
            return SimpleNamespace(
                energies=[-1.0],
                forces=[np.zeros((1, 3))],
                spin_squared_after_annihilation=None,
            )

    monkeypatch.setattr(mecp_module, "GaussianGeneralJob", FakeSubjob)
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        label="crossing",
        jobrunner=object(),
        molecule=Molecule(),
        settings=GaussianMECPJobSettings(
            hessian_method="numerical",
            charge_a=0,
            charge_b=0,
            multiplicity_a=1,
            multiplicity_b=3,
            title_a="A",
            title_b="B",
            use_link=False,
        ),
    )
    job._reset_execution_state()
    job.steps_folder = job.optimization_folder
    job._state_checkpoint_files = {}
    job._state_settings = lambda **kwargs: SimpleNamespace(
        additional_route_parameters=None
    )

    job._run_state(np.zeros((1, 3)), 1, "A")
    job._run_state(np.zeros((1, 3)), "macro07_hessian_a1_x_plus", "B", "check")

    assert calls == [
        (
            "crossing_step1_A",
            Path(job.optimization_folder),
            "crossing_optimization",
        ),
        (
            "crossing_macro07_hessian_a1_x_plus_B",
            Path(job.frequency_type_folder),
            "crossing_numerical_frequency",
        ),
    ]
    assert Path(job.optimization_folder).is_dir()
    assert Path(job.frequency_type_folder).is_dir()


def test_completed_mecp_requires_requested_frequency_outputs(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(mecp_numfreq=True),
        folder=str(tmp_path),
        label="crossing",
    )
    Path(job.optimization_folder).mkdir()
    Path(job.optimization_report_file).write_text(
        "Converged at step 3.\n", encoding="utf-8"
    )
    assert not job._job_is_complete()
    Path(job.frequency_type_folder).mkdir()
    (Path(job.frequency_type_folder) / "crossing_seam_check.log").write_text(
        "checked\n", encoding="utf-8"
    )
    assert not job._job_is_complete()
    (tmp_path / "crossing_mecp_freq.log").write_text(
        "frequencies\n", encoding="utf-8"
    )
    assert job._job_is_complete()


def test_seam_check_uses_same_tolerance_with_and_without_frequencies(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        _folder=str(tmp_path),
        label="crossing",
        settings=GaussianMECPJobSettings(),
        molecule=SimpleNamespace(
            symbols=["H"] * 3,
            positions=np.zeros((3, 3)),
            most_abundant_masses=np.ones(3),
        ),
        _run_state=lambda *args, **kwargs: (0.0, np.ones((3, 3))),
        _compute_numerical_hessian=lambda *args, **kwargs: (None, None),
        lagrangian_hessian=lambda *args: (np.eye(9), 0.5),
        _build_projection_vectors=lambda *args: [],
        _projected_frequencies_and_modes=lambda *args: (
            np.array([-10.0]),
            np.zeros((1, 9)),
            np.array([-4e-6]),
            7,
        ),
        _write_seam_check_log=lambda *args: None,
        _write_mecp_frequency_log=lambda *args: None,
        _remove_checkpoint_set=lambda *args: None,
    )
    for write_frequencies in (False, True):
        result = job.verify_seam_minimum(write_frequencies=write_frequencies)
        assert result.n_negative == 1
        assert not result.is_minimum
        assert (result.frequency_analysis is not None) == write_frequencies


@pytest.mark.parametrize("swap_states", [False, True])
def test_harvey_optimizer_converges_on_analytic_crossing(swap_states):
    job = make_bare(GaussianMECPJob, settings=GaussianMECPJobSettings())
    positions = np.array([[0.7, 1.0, 0.0]])
    prev_positions = None
    prev_gradient = None
    inverse_hessian = None

    for _ in range(100):
        x, y, _ = positions[0]
        energy_a = 0.5 * ((x - 1.0) ** 2 + y**2)
        energy_b = 0.5 * ((x + 1.0) ** 2 + y**2)
        gradient_a = np.array([[x - 1.0, y, 0.0]])
        gradient_b = np.array([[x + 1.0, y, 0.0]])
        if swap_states:
            energy_a, energy_b = energy_b, energy_a
            gradient_a, gradient_b = gradient_b, gradient_a

        (
            displacement,
            effective_gradient,
            _,
            inverse_hessian,
            _,
            _,
            _,
            optimizer_gradient,
        ) = job._bfgs_displacement(
            energy_a,
            energy_b,
            gradient_a,
            gradient_b,
            prev_positions,
            positions,
            prev_gradient,
            inverse_hessian,
        )
        if job._is_converged(
            energy_a - energy_b, effective_gradient, displacement
        ):
            break
        prev_positions = positions.copy()
        prev_gradient = optimizer_gradient.ravel().copy()
        positions = positions + displacement
    else:
        pytest.fail("Harvey optimizer did not converge on analytic surfaces")

    np.testing.assert_allclose(positions, np.zeros((1, 3)), atol=1.0e-5)


@pytest.mark.parametrize(
    ("previous_merit", "current_merit", "expected"),
    [
        (100.0, 80.0, 0.12),
        (100.0, 95.0, 0.10),
        (100.0, 101.0, 0.10),
        (100.0, 103.0, 0.05),
    ],
)
def test_grow_shrink_uses_relative_dead_band(
    previous_merit, current_merit, expected
):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(step_size_shrink=0.5),
    )

    step = job._adapt_step_size(0.1, previous_merit, current_merit)

    assert step == pytest.approx(expected)


def test_bb_step_limits_abrupt_growth():
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(step_size_shrink=0.5),
    )

    step = job._bb_step_size(
        0.1,
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[1.0, 0.0, 0.0]]),
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[0.1, 0.0, 0.0]]),
    )

    assert step == pytest.approx(0.2)


def test_bb_step_damps_unreliable_curvature():
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(step_size_shrink=0.5),
    )

    step = job._bb_step_size(
        0.1,
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[1.0, 0.0, 0.0]]),
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[-1.0, 0.0, 0.0]]),
    )

    assert step == pytest.approx(0.05)


def test_bb_step_uses_only_seam_tangent_displacement():
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(step_size_shrink=0.5),
    )

    step = job._bb_step_size(
        0.4,
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[10.0, 1.0, 0.0]]),
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[0.0, 2.0, 0.0]]),
        np.array([[1.0, 0.0, 0.0]]),
    )

    assert step == pytest.approx(0.5)


@pytest.mark.parametrize(
    ("label", "method", "expected"),
    [
        ("sample", "bb", "sample_bb_mecp"),
        ("sample_mecp", "grow_shrink", "sample_grow_shrink_mecp"),
        ("sample_harvey_mecp", "harvey", "sample_harvey_mecp"),
    ],
)
def test_add_mecp_method_suffix(label, method, expected):
    assert add_mecp_method_suffix(label, method) == expected


def test_mecp_settings_presets_and_explicit_overrides():
    tight = GaussianMECPJobSettings(convergence_preset="tight")
    overridden = GaussianMECPJobSettings(
        convergence_preset="tight",
        energy_diff_tol=9.0e-5,
        trust_radius=0.25,
    )

    assert tight.energy_diff_tol == pytest.approx(1.0e-5)
    assert tight.force_rms_tol == pytest.approx(1.0e-4)
    assert tight.trust_radius == pytest.approx(0.1)
    assert overridden.energy_diff_tol == pytest.approx(9.0e-5)
    assert overridden.trust_radius == pytest.approx(0.25)

    with pytest.raises(ValueError, match="Unknown convergence_preset"):
        GaussianMECPJobSettings(convergence_preset="extreme")


def test_mecp_settings_are_copied_from_generic_settings():
    generic = GaussianJobSettings(
        functional="pbe0",
        basis="def2svp",
        charge=1,
        multiplicity=2,
    )

    converted = GaussianMECPJobSettings.from_settings(generic)
    copied = GaussianMECPJobSettings.from_settings(converted)

    assert converted.functional == "pbe0"
    assert converted.basis == "def2svp"
    assert copied == converted
    assert copied is not converted


@pytest.mark.parametrize("use_link", [False, True])
def test_state_settings_build_force_jobs_with_nosymm(use_link):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(
            use_link=use_link,
            additional_route_parameters="scf=xqc",
            stable="qrhf",
            guess="mix",
        ),
    )

    state_settings = job._build_state_settings(1, 2, "state A")

    expected_type = (
        GaussianLinkJobSettings if use_link else GaussianJobSettings
    )
    assert isinstance(state_settings, expected_type)
    assert state_settings.jobtype == "sp"
    assert state_settings.forces is True
    assert state_settings.freq is False
    assert state_settings.numfreq is False
    assert state_settings.charge == 1
    assert state_settings.multiplicity == 2
    assert "nosymm" in state_settings.additional_route_parameters.lower()
    if use_link:
        assert state_settings.link is True
        assert state_settings.stable == "qrhf"
        assert state_settings.guess == "mix"


def test_optimizer_state_rejects_symbols_and_coordinate_shape(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        label="restartable",
        molecule=SimpleNamespace(
            symbols=["H", "H"], positions=np.zeros((2, 3))
        ),
        settings=SimpleNamespace(step_size_method="bb"),
    )
    state = dict(
        next_step=2,
        positions_bohr=np.zeros((2, 3)),
        current_step_size=0.1,
        prev_merit=1.0,
        prev_positions=np.zeros((2, 3)),
        prev_proj_grad=np.ones((2, 3)),
        inv_hessian=None,
        prev_eff_grad=None,
        prev_positions_bfgs=None,
    )
    job._save_optimizer_state(**state)

    job.molecule.symbols = ["H", "He"]
    with pytest.raises(RuntimeError, match="atom symbols differ"):
        job._load_optimizer_state()

    job.molecule.symbols = ["H", "H"]
    job.molecule.positions = np.zeros((1, 3))
    with pytest.raises(RuntimeError, match="coordinate shape differs"):
        job._load_optimizer_state()


def test_trust_radius_scales_only_atoms_that_exceed_limit():
    job = make_bare(
        GaussianMECPJob, settings=SimpleNamespace(trust_radius=0.5)
    )

    limited = job._apply_trust_radius(
        np.array([[3.0, 4.0, 0.0], [0.1, 0.2, 0.0]])
    )

    np.testing.assert_allclose(limited[0], [0.3, 0.4, 0.0])
    np.testing.assert_allclose(limited[1], [0.1, 0.2, 0.0])


def test_convergence_requires_every_threshold():
    job = make_bare(
        GaussianMECPJob,
        settings=SimpleNamespace(
            energy_diff_tol=0.1,
            force_max_tol=0.2,
            force_rms_tol=0.2,
            disp_max_tol=0.3,
            disp_rms_tol=0.3,
        ),
    )
    gradient = np.array([[0.1, -0.1, 0.0]])
    displacement = np.array([[0.2, 0.0, 0.0]])

    assert job._is_converged(0.05, gradient, displacement)
    assert not job._is_converged(0.11, gradient, displacement)
    assert not job._is_converged(0.05, gradient * 3, displacement)
    assert not job._is_converged(0.05, gradient, displacement * 2)


def test_constrained_seam_step_restores_both_linear_constraints():
    grad_a = np.array([[2.0, 1.0, 3.0]])
    grad_b = np.array([[1.0, 1.0, 3.0]])
    mode = np.array([0.0, 1.0, 0.0])

    displacement, tangent_gradient, correction = (
        GaussianMECPJob._constrained_seam_displacement(
            energy_diff=0.2,
            progress_error=0.3,
            grad_a=grad_a,
            grad_b=grad_b,
            progress_mode=mode,
            step_size=0.1,
        )
    )

    diff_grad = (grad_a - grad_b).ravel()
    np.testing.assert_allclose(np.dot(diff_grad, correction.ravel()), -0.2)
    np.testing.assert_allclose(np.dot(mode, correction.ravel()), -0.3)
    np.testing.assert_allclose(
        np.dot(diff_grad, tangent_gradient.ravel()), 0.0
    )
    np.testing.assert_allclose(np.dot(mode, tangent_gradient.ravel()), 0.0)
    np.testing.assert_allclose(displacement, [[-0.2, -0.3, -0.3]])


def test_negative_mode_tracking_uses_overlap_and_preserves_orientation():
    result = make_frequency_analysis(
        [-30.0, -20.0, 10.0],
        eigenvalues=np.array([-3.0, -2.0, 1.0]),
        modes=np.array(
            [
                [1.0, 0.0, 0.0],
                [0.0, -1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]
        ),
    )

    index, mode, overlap = GaussianMECPJob._overlap_tracked_negative_mode(
        result, np.array([0.1, 0.9, 0.0])
    )

    assert index == 1
    assert overlap > 0.99
    np.testing.assert_allclose(mode, [0.0, 1.0, 0.0])


def test_mode_displacement_reshapes_flat_mode_to_cartesian_geometry():
    positions = np.zeros((2, 3))
    mode = np.arange(6, dtype=float)

    displaced = GaussianMECPJob._displace_along_mode(
        positions, mode, distance=0.1
    )

    assert displaced.shape == (2, 3)
    np.testing.assert_allclose(displaced, 0.1 * mode.reshape(2, 3))


def test_numerical_hessian_uses_central_differences_and_symmetrizes():
    job = make_bare(GaussianMECPJob, molecule=SimpleNamespace(symbols=["H"]))
    calls = []
    hessian_a = np.diag([1.0, 2.0, 3.0])
    hessian_b = np.diag([4.0, 5.0, 6.0])

    def run_state(positions, step, state, checkpoint_tag=None):
        calls.append((step, state, checkpoint_tag))
        matrix = hessian_a if state == "A" else hessian_b
        gradient = (matrix @ np.asarray(positions).ravel()).reshape(1, 3)
        return 0.0, gradient

    job._run_state = run_state
    actual_a, actual_b = job._compute_numerical_hessian(
        np.zeros((1, 3)), h=1.0e-3, step_prefix=10
    )

    np.testing.assert_allclose(actual_a, hessian_a)
    np.testing.assert_allclose(actual_b, hessian_b)
    assert len(calls) == 12
    assert calls[0] == ("hessian_a1_x_plus", "A", "check")
    assert calls[-1] == ("hessian_a1_z_minus", "B", "check")


def test_follow_seam_hessian_uses_macro_coordinate_and_sign_labels():
    job = make_bare(GaussianMECPJob, molecule=SimpleNamespace(symbols=["H"]))
    calls = []

    def run_state(positions, step, state, checkpoint_tag=None):
        calls.append((step, state, checkpoint_tag))
        return 0.0, np.asarray(positions, dtype=float)

    job._run_state = run_state
    job._compute_numerical_hessian(
        np.zeros((1, 3)), h=1.0e-3, step_prefix=1, macro_step=7
    )

    assert calls[0] == ("macro07_hessian_a1_x_plus", "A", "check")
    assert calls[3] == ("macro07_hessian_a1_x_minus", "B", "check")
    assert calls[-1] == ("macro07_hessian_a1_z_minus", "B", "check")


def test_follow_seam_inner_steps_use_macro_labels(make_driver_job):
    job = make_driver_job()
    job.settings.max_steps = 2
    seen = []

    def run_state(positions, step, state):
        seen.append((step, state))
        gradient = (
            np.array([[1.0, 0.0, 0.0]]) if state == "A" else np.zeros((1, 3))
        )
        return 0.0, gradient

    job._run_state = run_state
    job._optimize_on_seam_progress_plane(
        positions_bohr=np.zeros((1, 3)),
        plane_point_bohr=np.zeros((1, 3)),
        progress_mode=np.array([0.0, 1.0, 0.0]),
        trace=StringIO(),
        macro_step=7,
    )

    assert seen == [("macro07_opt_step001", "A"), ("macro07_opt_step001", "B")]


def test_lagrangian_hessian_rejects_identical_gradients():
    gradient = np.ones((1, 3))
    with pytest.raises(RuntimeError, match="Difference gradient is too small"):
        GaussianMECPJob.lagrangian_hessian(
            np.eye(3), np.eye(3), gradient, gradient
        )


def test_seam_check_runner_accepts_minimum_and_rejects_saddle():
    job = make_bare(
        GaussianMECPJob,
        label="crossing",
        settings=SimpleNamespace(mecp_numfreq=True),
        verify_seam_minimum=lambda **kwargs: make_seam_analysis(),
    )
    job._run_seam_minimum_check(np.zeros((1, 3)))

    job.verify_seam_minimum = lambda **kwargs: make_seam_analysis(n_negative=2)
    with pytest.raises(RuntimeError, match="2 negative eigenvalue"):
        job._run_seam_minimum_check(np.zeros((1, 3)))


def test_seam_check_runner_follows_saddle_when_requested():
    job = make_bare(
        GaussianMECPJob,
        label="crossing",
        settings=SimpleNamespace(
            mecp_numfreq=True, follow_seam_imaginary_mode=True
        ),
    )
    saddle = make_seam_analysis(n_negative=1)
    minimum = make_seam_analysis()
    job.verify_seam_minimum = lambda **kwargs: saddle
    seen = []
    job._follow_seam_imaginary_mode = lambda result: (
        seen.append(result),
        minimum,
    )[1]

    assert job._run_seam_minimum_check(np.zeros((1, 3))) is minimum
    assert seen == [saddle]
    assert job._initial_seam_result is saddle
    assert job._last_seam_result is minimum


def test_step_and_seam_logs_include_diagnostics(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        settings=GaussianMECPJobSettings(hessian_method="numerical"),
        folder=str(tmp_path),
        label="crossing",
    )
    report = StringIO()
    job._log_step(
        report,
        3,
        -10.0,
        -10.1,
        np.array([[0.1, -0.2, 0.0]]),
        np.array([[0.01, 0.02, 0.0]]),
        np.array([[0.03, 0.0, 0.0]]),
        0.15,
    )
    assert "step=3" in report.getvalue()
    assert "dE=+1.000000e-01" in report.getvalue()
    assert "step_size=1.5000e-01" in report.getvalue()

    job._write_seam_check_log(
        make_seam_analysis(
            energy_a=-1.0 + 1.0e-5,
            n_projected=7,
            lagrange_multiplier=0.4,
            n_negative=1,
            hessian_eigenvalues=np.array([-0.2, 0.5]),
        ),
        1.0e-3,
        20,
    )
    contents = (
        Path(job.frequency_type_folder) / "crossing_seam_check.log"
    ).read_text(encoding="utf-8")
    assert "SADDLE POINT ON SEAM" in contents
    assert "** NEGATIVE **" in contents
    assert "n_projected=7 " in contents
    assert f"Minimum test: {SEAM_CURVATURE_CRITERION}." in contents


def test_mecp_driver_writes_final_marker_on_convergence(make_driver_job):
    job = make_driver_job()
    del job._export_final_gaussian_logs
    states = []

    def run_state(positions, step, state):
        states.append((step, state))
        Path(
            job.optimization_folder, f"{job.label}_step{step}_{state}.log"
        ).write_text(f"converged state {state}", encoding="utf-8")
        return 0.0, np.zeros((1, 3))

    job._run_state = run_state
    job._mecp_displacement = lambda **kwargs: (
        np.zeros((1, 3)),
        np.zeros((1, 3)),
        np.zeros((1, 3)),
    )
    job._run()

    assert states == [(1, "A"), (1, "B")]
    for state, path in job.final_gaussian_logs.items():
        assert (
            Path(path).read_text(encoding="utf-8")
            == f"converged state {state}"
        )
    assert job.molecule.positions == pytest.approx(np.zeros((1, 3)))
    report = Path(job.optimization_report_file).read_text(encoding="utf-8")
    assert "Optimization converged at step 1." in report
    assert report.endswith("Converged at step 1.\n")
    assert Path(job.trajectory_file).is_file()
    assert Path(job.final_report_file).is_file()
    assert "seam_minimum=NOT_CHECKED" in Path(job.final_report_file).read_text(
        encoding="utf-8"
    )
    assert not Path(job.frequency_type_folder).exists()


@pytest.mark.parametrize("failed_branch", [None, "plus"])
def test_seam_follow_selects_lower_verified_branch(tmp_path, failed_branch):
    class Molecule:
        symbols = ["H"]

        def __init__(self):
            self.positions = np.zeros((1, 3))

        def copy(self):
            result = Molecule()
            result.positions = self.positions.copy()
            return result

    class FakeFollowingJob(GaussianMECPJob):
        def __init__(self, molecule, settings, label, jobrunner, **kwargs):
            self.molecule = molecule
            self.settings = settings
            self.label = label
            self.jobrunner = jobrunner
            self._reset_execution_state()

        def _optimize_on_seam_progress_plane(self, positions_bohr, **kwargs):
            return positions_bohr

        def verify_seam_minimum(self, **kwargs):
            return make_seam_analysis(
                make_frequency_analysis(
                    [100.0],
                    eigenvalues=np.array([1.0e-3]),
                    modes=np.array([[1.0, 0.0, 0.0]]),
                )
            )

        def run(self):
            if failed_branch and self.label.endswith(failed_branch):
                raise RuntimeError("Branch did not converge")
            energy = -2.0 if self.label.endswith("minus") else -1.0
            outputs = {}
            for state in ("A", "B"):
                path = Path(self.folder) / f"{self.label}_{state}.log"
                path.write_text(
                    f"selected geometry {self.label} state {state}",
                    encoding="utf-8",
                )
                outputs[state] = str(path)
            self._last_seam_result = make_seam_analysis(
                state_output_files=outputs,
                energy_a=energy,
                energy_b=energy,
                positions_angstrom=self.molecule.positions.copy(),
            )
            self._final_convergence_metrics = {"energy_diff": 0.0}
            self._final_optimization_steps = 3

    job = FakeFollowingJob(
        molecule=Molecule(),
        settings=GaussianMECPJobSettings(seam_mode_max_steps=1),
        label="crossing",
        jobrunner=object(),
    )
    job.folder = str(tmp_path)
    written = []
    job._write_seam_check_log = lambda result, *args: written.append(
        ("check", result.mecp_energy)
    )
    job._write_mecp_frequency_log = lambda result, *args: written.append(
        ("freq", result.mecp_energy)
    )
    initial = make_seam_analysis(
        make_frequency_analysis([-40.0], modes=np.array([[1.0, 0.0, 0.0]])),
        n_negative=1,
    )

    selected = job._follow_seam_imaginary_mode(initial)
    job._export_final_gaussian_logs(selected.state_output_files)
    for state, path in job.final_gaussian_logs.items():
        assert (
            Path(path).read_text(encoding="utf-8")
            == f"selected geometry crossing_seam_follow_minus state {state}"
        )

    branch = job._selected_seam_follow
    assert selected is branch.analysis
    assert selected.mecp_energy == -2.0
    assert branch.optimization_steps == 3
    assert branch.convergence_metrics == {"energy_diff": 0.0}
    assert branch.convergence_thresholds["energy_diff"] == pytest.approx(
        GaussianMECPJobSettings.CONVERGENCE_PRESETS["tight"]["energy_diff_tol"]
    )
    assert branch.convergence_thresholds["pgrad_max"] == pytest.approx(
        GaussianMECPJobSettings.CONVERGENCE_PRESETS["tight"]["force_max_tol"]
    )
    assert branch.name == "minus"
    assert branch.macro_steps == 1
    assert written == [("check", -2.0), ("freq", -2.0)]
    follow_folder = tmp_path / "crossing_seam_follow"
    summary = (follow_folder / "crossing_seam_follow.log").read_text(
        encoding="utf-8"
    )
    assert "selected_branch=minus" in summary
    assert "selected_macro_steps=1" in summary
    assert not (tmp_path / "crossing_seam_follow.log").exists()
    for suffix in ("plus", "minus"):
        assert (
            follow_folder / f"crossing_seam_follow_{suffix}_record.log"
        ).is_file()


def test_seam_follow_without_imaginary_mode_creates_no_directory(tmp_path):
    job = make_bare(GaussianMECPJob, folder=str(tmp_path), label="crossing")
    result = make_seam_analysis(
        make_frequency_analysis([20.0], modes=np.array([[1.0, 0.0, 0.0]]))
    )

    assert job._follow_seam_imaginary_mode(result) is result
    assert not (tmp_path / "crossing_seam_follow").exists()


def test_intermediate_follow_branch_has_no_final_summary(make_driver_job):
    job = make_driver_job()
    job.is_seam_follow_branch = True
    job._mecp_displacement = lambda **kwargs: (
        np.zeros((1, 3)),
        np.zeros((1, 3)),
        np.zeros((1, 3)),
    )
    job._run_state = lambda positions, step, state: (
        0.0,
        np.zeros((1, 3)),
    )

    job._run()

    assert Path(job.optimization_report_file).is_file()
    assert not Path(job.final_report_file).exists()


def test_mecp_report_distinguishes_initial_saddle_and_final_minimum(
    make_driver_job,
):
    job = make_driver_job()
    job.settings.mecp_numfreq = True
    job._mecp_displacement = lambda **kwargs: (
        np.zeros((1, 3)),
        np.zeros((1, 3)),
        np.zeros((1, 3)),
    )
    job._run_state = lambda positions, step, state: (
        0.0,
        np.zeros((1, 3)),
    )
    initial = make_seam_analysis(
        make_frequency_analysis([-38.7, 250.0]), n_negative=1
    )
    final = make_seam_analysis(
        state_output_files={
            "A": "selected_A.log",
            "B": "selected_B.log",
        },
        energy_a=-505.732011947,
        energy_b=-505.732002706,
    )

    def verify(_positions):
        job._initial_seam_result = initial
        job._selected_seam_follow = SeamFollowBranch(
            name="minus",
            macro_steps=11,
            analysis=final,
            optimization_steps=4,
            convergence_metrics=job._final_convergence_metrics,
            convergence_thresholds=job.settings.convergence_thresholds,
        )
        return final

    job._run_seam_minimum_check = verify
    job._run()

    report = Path(job.optimization_report_file).read_text(encoding="utf-8")
    assert "Initial MECP optimization converged at step 1." in report
    assert "Initial seam status: SADDLE" in report
    assert "Initial lowest projected frequency=-38.700000 cm^-1" in report
    assert "Seam following: completed; selected branch=minus" in report
    assert "Seam-following macro steps=11" in report
    assert "Final significant imaginary modes=0" in report
    assert "Final status: VERIFIED MECP MINIMUM" in report
    assert report.endswith("Converged at step 1.\n")
    final_report = Path(job.final_report_file).read_text(encoding="utf-8")
    assert "initial_optimization_steps=1" in final_report
    assert "seam_follow_macro_steps=11" in final_report
    assert "mecp_energy=-505.732007326500 Hartree" in final_report


def test_default_seam_mode_max_steps_is_thirty():
    settings = GaussianMECPJobSettings()
    assert settings.seam_mode_max_steps == 30


def test_final_report_summarizes_selected_structure(make_driver_job):
    job = make_driver_job()
    job.molecule = SimpleNamespace(
        symbols=["H"], positions=np.array([[0.0, 0.0, 0.0]])
    )
    job._final_convergence_metrics = {
        "energy_diff": 1.0e-6,
        "pgrad_max": 2.0e-4,
        "pgrad_rms": 1.0e-4,
        "disp_max": 3.0e-4,
        "disp_rms": 2.0e-4,
    }
    result = make_seam_analysis(
        make_frequency_analysis([100.0]),
        energy_a=-10.0,
        energy_b=-10.000001,
        positions_angstrom=np.array([[1.0, 2.0, 3.0]]),
    )
    job._selected_seam_follow = SeamFollowBranch(
        name="minus",
        macro_steps=11,
        analysis=result,
        optimization_steps=4,
        convergence_metrics={
            **job._final_convergence_metrics,
            "pgrad_max": 1.0e-4,
        },
        convergence_thresholds={
            "energy_diff": 1.0e-5,
            "pgrad_max": 5.0e-4,
            "pgrad_rms": 1.0e-4,
            "disp_max": 5.0e-4,
            "disp_rms": 3.0e-4,
        },
    )

    job.log_results(15, -11.0, -11.000001, result)

    report = Path(job.final_report_file).read_text(encoding="utf-8")
    assert "initial_optimization_steps=15" in report
    assert "seam_follow_macro_steps=11" in report
    assert "seam_follow_selected_branch=minus" in report
    assert "final_branch_optimization_steps=4" in report
    assert "energy_A=-10.000000000000 Hartree" in report
    assert "pgrad_max: value=1.000000e-04" in report
    assert "pgrad_max: value=1.000000e-04 threshold=5.000000e-04" in report
    assert "seam_minimum=PASS" in report
    assert "H      +1.00000000" in report
    assert "mode    1:    +100.000000" in report


def test_gaussian_and_orca_share_final_report_format(tmp_path):
    from chemsmart.jobs.orca.mecp import ORCAMECPJob
    from chemsmart.jobs.orca.settings import ORCAMECPJobSettings

    positions = np.array([[0.0, 0.0, 0.0], [0.7, 0.0, 0.0]])
    result = make_seam_analysis(
        make_frequency_analysis([1234.5]),
        energy_b=-0.99998,
        positions_angstrom=positions,
        atomic_masses=np.ones(2),
    )
    metrics = {"energy_diff": -2.0e-5}
    reports = []
    for backend, settings in (
        (
            GaussianMECPJob,
            GaussianMECPJobSettings(
                mecp_numfreq=True, hessian_method="analytic"
            ),
        ),
        (
            ORCAMECPJob,
            ORCAMECPJobSettings(
                charge=0,
                multiplicity1=1,
                multiplicity2=3,
                mode="anafreq",
                # Match the Gaussian preset so the reports are comparable.
                energy_diff_tol=5.0e-5,
            ),
        ),
    ):
        job = make_bare(backend)
        job._reset_execution_state()
        job._final_convergence_metrics = dict(metrics)
        job.folder = str(tmp_path / backend.PROGRAM)
        Path(job.folder).mkdir()
        job.label = "crossing"
        job.settings = settings
        job.molecule = SimpleNamespace(symbols=["H", "H"], positions=positions)
        assert job.log_results(5, -2.0, -2.0, result) == job.final_report_file
        report = Path(job.final_report_file).read_text(encoding="utf-8")
        Path(job.final_report_file).unlink()
        assert job.log_results() == job.final_report_file
        assert (
            Path(job.final_report_file).read_text(encoding="utf-8") == report
        )
        with pytest.raises(ValueError, match="convergence thresholds"):
            job.log_results(energy_gap_tolerance=1e-4)
        selected = job.results
        assert selected.symbols == ("H", "H")
        assert selected.positions_angstrom == (
            (0.0, 0.0, 0.0),
            (0.7, 0.0, 0.0),
        )
        assert selected.energy_a == pytest.approx(-1.0)
        assert selected.energy_b == pytest.approx(-0.99998)
        assert selected.is_minimum is True
        assert selected.minimum_check_method == "projected_hessian"
        assert selected.projected_frequencies == (1234.5,)
        assert selected.source == "shared_report"
        fields = job.final_report.fields
        assert fields["backend"] == backend.PROGRAM.lower()
        assert fields["mode"] == "anafreq"
        assert fields["hessian_method"] == "analytic"
        assert fields["energy_A"] == "-1.000000000000 Hartree"
        assert fields["energy_B"] == "-0.999980000000 Hartree"
        assert fields["seam_minimum"] == "PASS"
        assert fields["status"] == "COMPLETED"
        # Missing native gradients are NA, never a fabricated zero/PASS.
        assert (
            "pgrad_max: value=NA threshold=7.000000e-04 Hartree/Bohr status=NA"
            in report
        )
        reports.append(report[report.index("energy_A=") :])
        job._reset_execution_state()
        job._output = lambda: None
        assert job.log_results() is None
    assert reports[0] == reports[1]


@pytest.mark.parametrize(
    "arguments,message",
    [
        ({"initial_steps": 1}, "Both initial state energies"),
        ({"initial_energy_a": -1.0}, "require initial_steps"),
        ({"seam_result": {"energy_a": -1.0}}, "require initial_steps"),
        ({"frequency_only": True}, "require initial_steps"),
    ],
)
def test_mecp_report_rejects_incomplete_driver_data(arguments, message):
    from chemsmart.jobs.orca.mecp import ORCAMECPJob

    for backend in (GaussianMECPJob, ORCAMECPJob):
        job = make_bare(backend)
        with pytest.raises(ValueError, match=message):
            job.log_results(**arguments)


def test_mecp_report_records_failed_seam_verification(make_driver_job):
    job = make_driver_job()
    job.settings.mecp_numfreq = True
    job._mecp_displacement = lambda **kwargs: (
        np.zeros((1, 3)),
        np.zeros((1, 3)),
        np.zeros((1, 3)),
    )
    job._run_state = lambda positions, step, state: (
        0.0,
        np.zeros((1, 3)),
    )

    def fail(_positions):
        raise RuntimeError("No verified seam minimum")

    job._run_seam_minimum_check = fail
    with pytest.raises(RuntimeError, match="No verified seam minimum"):
        job._run()

    report = Path(job.optimization_report_file).read_text(encoding="utf-8")
    assert "Final status: FAILED SEAM VERIFICATION" in report
    assert "Converged at step 1.\n" not in report


def test_mecp_driver_raises_when_max_steps_are_exhausted(make_driver_job):
    job = make_driver_job(max_steps=1)
    job._run_state = lambda positions, step, state: (
        1.0 if state == "A" else 0.0,
        (
            np.array([[1.0, 0.0, 0.0]])
            if state == "A"
            else np.array([[-1.0, 0.0, 0.0]])
        ),
    )

    with pytest.raises(
        RuntimeError, match="did not converge within max_steps"
    ):
        job._run()

    assert Path(job.state_file).is_file()


@pytest.mark.parametrize(
    "task,freq,only,follow",
    [
        ([], False, False, False),
        (["numfreq"], True, False, False),
        (["numfreq", "--only"], True, True, False),
        (["followseam"], True, False, True),
        (["--followseam"], False, False, True),
        (["--mecp-numfreq", "--only"], True, True, False),
    ],
)
def test_workflow_submission_round_trip(task, freq, only, follow):
    args = ["-m1", "3", "-m2", "1", *task]
    ctx = mecp.make_context("mecp", args, obj={})
    assert ctx.params["mecp_numfreq"] == freq
    assert ctx.params["only"] == only
    assert ctx.params["follow_seam_imaginary_mode"] == follow
    _add_subcommand_info_to_ctx(ctx)
    rebuilt = CtxObjArguments(ctx.obj["subcommand"]).reconstruct_command_line()
    restored = mecp.make_context("mecp", rebuilt[1:])
    assert restored.params == ctx.params


@pytest.mark.parametrize(
    "args",
    [
        ["--only"],
        ["followseam", "--only"],
        ["numfreq", "followseam"],
        ["typo"],
        ["--unknown"],
    ],
)
def test_invalid_workflow_is_rejected(args):
    with pytest.raises(click.UsageError):
        mecp.make_context("mecp", args)


@pytest.mark.parametrize(
    "task,only,follow",
    [
        ([], False, False),
        (["numfreq"], False, False),
        (["numfreq", "--only"], True, False),
        (
            [
                "followseam",
                "--displacement",
                "0.08",
                "--max-follow-steps",
                "5",
            ],
            False,
            True,
        ),
    ],
)
def test_cli_builds_workflow_settings(
    task,
    only,
    follow,
    single_molecule_xyz_file,
    gaussian_jobrunner_no_scratch,
    make_cli_ctx_obj,
    run_gaussian_and_capture_settings,
):
    result, settings = run_gaussian_and_capture_settings(
        "chemsmart.jobs.gaussian.mecp.GaussianMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            "mecp",
            "-m1",
            "3",
            "-m2",
            "1",
            *task,
        ],
        make_cli_ctx_obj(gaussian_jobrunner_no_scratch),
    )
    assert result.exit_code == 0, result.output
    assert settings.mecp_numfreq_only == only
    assert settings.follow_seam_imaginary_mode == follow
    assert settings.mecp_numfreq == bool(task)
    assert settings.multiplicity_a == 3
    assert settings.multiplicity_b == 1
    if follow:
        assert settings.seam_mode_displacement == 0.08
        assert settings.seam_mode_max_steps == 5


def test_numfreq_only_skips_optimizer_and_restart(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        label="existing",
        settings=GaussianMECPJobSettings(mecp_numfreq_only=True),
        molecule=SimpleNamespace(symbols=["H"], positions=np.zeros((1, 3))),
    )
    initial = job.molecule.positions.copy()
    result = make_seam_analysis(energy_a=0.0, energy_b=0.0, n_negative=1)

    def verify(**kwargs):
        assert kwargs == {"write_frequencies": True}
        Path(job.frequency_type_folder).mkdir()
        Path(job.frequency_type_folder, "existing_seam_check.log").write_text(
            "saddle", encoding="utf-8"
        )
        Path(job.folder, "existing_mecp_freq.log").write_text(
            "frequency", encoding="utf-8"
        )
        return result

    job.verify_seam_minimum = verify
    assert job._run() == result
    np.testing.assert_array_equal(job.molecule.positions, initial)
    assert not Path(job.optimization_folder).exists()
    assert job._job_is_complete()
    Path(job.folder, "existing_mecp_freq.log").unlink()
    assert not job._job_is_complete()


@pytest.mark.parametrize("gap,tangent", [(0.01, 0.0), (0.0, 0.01)])
def test_only_rejects_nonstationary_input_before_hessian(gap, tangent):
    job = make_bare(
        GaussianMECPJob,
        label="invalid",
        settings=GaussianMECPJobSettings(mecp_numfreq_only=True),
        molecule=SimpleNamespace(positions=np.zeros((1, 3))),
        _run_state=lambda positions, step, state, **kwargs: (
            (gap, np.array([[1.0, tangent, 0.0]]))
            if state == "A"
            else (0.0, np.array([[-1.0, tangent, 0.0]]))
        ),
    )

    def forbidden(*args, **kwargs):
        pytest.fail("Hessian must not run on invalid input")

    job._compute_numerical_hessian = forbidden
    with pytest.raises(RuntimeError, match="stationary crossing") as exc:
        job.verify_seam_minimum(write_frequencies=True)
    assert f"|energy gap|={abs(gap):.6e} Eh" in str(exc.value)
    assert f"projected gradient max={tangent:.6e} Eh/Bohr" in str(exc.value)
    assert "Hessians have not been computed" in str(exc.value)


@pytest.mark.parametrize(
    "task,method", [("anafreq", "analytic"), ("numfreq", "numerical")]
)
def test_frequency_method_submission_round_trip(task, method):
    ctx = mecp.make_context("mecp", [task, "--only"], obj={})
    assert ctx.params["hessian_method"] == method
    _add_subcommand_info_to_ctx(ctx)
    rebuilt = CtxObjArguments(ctx.obj["subcommand"]).reconstruct_command_line()
    restored = mecp.make_context("mecp", rebuilt[1:])
    assert restored.params == ctx.params


def test_frequency_method_conflict():
    with pytest.raises(click.UsageError, match="conflicts"):
        mecp.make_context("mecp", ["anafreq", "--hessian-method", "numerical"])


@pytest.mark.parametrize(
    "task,method,follow",
    [
        ("anafreq", "analytic", False),
        ("numfreq", "numerical", False),
        ("followseam", "numerical", True),
    ],
)
def test_link_mecp_task_submission_round_trip(task, method, follow):
    ctx = link.make_context("link", ["-j", "mecp", task], obj={})
    assert ctx.params["mecp_numfreq"] is True
    assert ctx.params["hessian_method"] == method
    assert ctx.params["follow_seam_imaginary_mode"] is follow
    _add_subcommand_info_to_ctx(ctx)
    rebuilt = CtxObjArguments(ctx.obj["subcommand"]).reconstruct_command_line()
    restored = link.make_context("link", rebuilt[1:])
    assert restored.params == ctx.params


@pytest.mark.parametrize(
    "args, message",
    [
        (
            ["-j", "mecp", "anafreq", "--hessian-method", "numerical"],
            "conflicts",
        ),
        (["-j", "opt", "anafreq"], "require link"),
        (["-j", "mecp", "anafreq", "numfreq"], "Choose one"),
        (["-j", "mecp", "invalid"], "Choose one"),
    ],
)
def test_link_mecp_task_rejects_invalid_arguments(args, message):
    with pytest.raises(click.UsageError, match=message):
        link.make_context("link", args)


def test_read_real_gaussian_cartesian_hessian():
    path = (
        Path(__file__).parent
        / "data/GaussianTests/outputs/bromochloromethane_full_gen.log"
    )
    matrix = Gaussian16Output(path).read_cartesian_hessian()
    assert matrix.shape == (15, 15)
    assert matrix[0, 0] == pytest.approx(0.122156)
    assert matrix[1, 0] == pytest.approx(-0.0602661)
    np.testing.assert_array_equal(matrix, matrix.T)


def test_hessian_reader_rejects_truncated_matrix(tmp_path):
    path = tmp_path / "truncated.log"
    path.write_text(
        "NAtoms= 1\nForce constants in Cartesian coordinates:\n 1 2 3\n 1 1.0D+00\n",
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="incomplete"):
        Gaussian16Output(path).read_cartesian_hessian()


@pytest.mark.parametrize("use_link", [False, True])
@pytest.mark.parametrize(
    "custom_route", [None, "#n b3lyp/6-31g opt freq=numer"]
)
def test_analytic_hessian_subjob_route_and_reading(
    tmp_path, make_driver_job, monkeypatch, use_link, custom_route
):
    import chemsmart.jobs.gaussian.mecp as module

    captured = []

    class FakeSubjob:
        def __init__(self, **kwargs):
            self.settings = kwargs["settings"]
            self.label = kwargs["label"]
            self.chkfile = str(tmp_path / "missing.chk")
            self.outputfile = str(tmp_path / "analytic.log")
            captured.append(self)

        def set_folder(self, folder):
            self.folder = folder

        def run(self):
            Path(self.outputfile).write_text(
                "Force constants in Cartesian coordinates:\n 1 2 3\n"
                " 1 1.0D+00\n 2 0.0D+00 2.0D+00\n"
                " 3 0.0D+00 0.0D+00 3.0D+00\n",
                encoding="utf-8",
            )

        def _output(self):
            return SimpleNamespace(
                energies=[-1.0],
                forces=[np.zeros((1, 3))],
                spin_squared_after_annihilation=None,
            )

    monkeypatch.setattr(module, "GaussianGeneralJob", FakeSubjob)
    job = make_driver_job()
    job.molecule.copy = lambda: SimpleNamespace(
        symbols=["H"], positions=np.zeros((1, 3))
    )
    job.jobrunner = SimpleNamespace(
        format_hessian_checkpoint=lambda subjob: np.diag([1.0, 2.0, 3.0])
    )
    job.settings = GaussianMECPJobSettings(
        functional="b3lyp",
        basis="6-31g",
        charge_a=0,
        charge_b=0,
        multiplicity_a=1,
        multiplicity_b=3,
        use_link=use_link,
        hessian_method="analytic",
        route_to_be_written=custom_route,
    )
    reference = tmp_path / "reference.chk"
    reference.write_bytes(b"reference wavefunction")
    job._state_checkpoint_files = {("check", "A"): str(reference)}
    job.steps_folder = job.optimization_folder
    # Run the real Gaussian state evaluator for one analytic Hessian job.
    GaussianMECPJob._run_state(
        job,
        np.zeros((1, 3)),
        "hessian_analytic",
        "A",
        checkpoint_tag="check",
        analytic=True,
    )
    route = captured[0].settings.route_string.lower()
    assert "#p" in route and "freq=analytic" in route and "nosymm" in route
    assert "opt" not in route and "freq=numer" not in route
    assert "guess=read" in route
    assert captured[0].oldchkfile == str(reference)
    np.testing.assert_array_equal(
        job._analytic_hessians["A"], np.diag([1.0, 2.0, 3.0])
    )


@pytest.mark.parametrize("macro_step", [None, 7])
def test_analytic_seam_verification_reuses_projection_without_displacements(
    tmp_path, make_driver_job, monkeypatch, macro_step
):
    from chemsmart.io.molecules.structure import Molecule

    job = make_driver_job()
    job.molecule = Molecule(
        symbols=["H", "H", "O"],
        positions=np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
        ),
    )
    job.settings = GaussianMECPJobSettings(hessian_method="analytic")
    job._state_checkpoint_files = {}
    calls = []

    def state(positions, step, state, checkpoint_tag=None, analytic=False):
        calls.append((step, state, analytic))
        if analytic:
            job._analytic_hessians = getattr(job, "_analytic_hessians", {})
            job._analytic_hessians[state] = np.eye(9)
        gradient = np.arange(9, dtype=float).reshape(3, 3)
        return -1.0, gradient if state == "A" else -gradient

    job._run_state = state

    def no_numerical(*args, **kwargs):
        pytest.fail(
            "Analytic verification must not run coordinate differences"
        )

    job._compute_numerical_hessian = no_numerical
    result = job.verify_seam_minimum(
        write_frequencies=True, macro_step=macro_step
    )
    assert result.is_minimum
    assert len(calls) == 4
    prefix = "" if macro_step is None else "macro07_"
    assert calls[-2:] == [
        (prefix + "hessian_analytic", "A", True),
        (prefix + "hessian_analytic", "B", True),
    ]
    assert Path(job.frequency_type_folder).name.endswith("_analytic_frequency")
    frequency_log = (tmp_path / "driver_mecp_freq.log").read_text(
        encoding="utf-8"
    )
    assert "hessian_method=analytic" in frequency_log
    assert "hess_step=" not in frequency_log


def test_completion_rejects_frequency_from_other_hessian_method(
    tmp_path, make_driver_job
):
    job = make_driver_job()
    job.settings.mecp_numfreq = True
    job.settings.hessian_method = "analytic"
    (tmp_path / "driver_mecp_freq.log").write_text(
        "hessian_method=numerical\n", encoding="utf-8"
    )
    assert not job._job_is_complete()


@pytest.mark.parametrize(
    "option",
    [
        "guess(read)",
        "guess (read)",
        "Guess = (read,mix)",
        "geom(allcheck)",
        "geom (allcheck)",
        "geom=(check,step=(1,2))",
    ],
)
def test_route_normalization_removes_parenthesized_keywords(option):
    route = f"scf=(xqc,maxcycle=100) {option} nosymm"
    assert (
        GaussianLinkJobSettings._without_route_options(
            route, {"guess", "geom"}
        )
        == "scf=(xqc,maxcycle=100) nosymm"
    )


@pytest.mark.parametrize("entry", [["mecp"], ["link", "-j", "mecp"]])
@pytest.mark.parametrize("task", ["anafreq", "numfreq", "followseam"])
@pytest.mark.parametrize(
    "option", ["--max-follow-steps", "--seam-mode-max-steps"]
)
def test_cli_applies_follow_step_limit(
    entry,
    task,
    option,
    single_molecule_xyz_file,
    gaussian_jobrunner_no_scratch,
    make_cli_ctx_obj,
    run_gaussian_and_capture_settings,
):
    result, settings = run_gaussian_and_capture_settings(
        "chemsmart.jobs.gaussian.mecp.GaussianMECPJob",
        [
            "-p",
            "gas_solv",
            "-f",
            single_molecule_xyz_file,
            "-c",
            "0",
            "-m",
            "1",
            *entry,
            task,
            option,
            "7",
        ],
        make_cli_ctx_obj(gaussian_jobrunner_no_scratch),
    )
    assert result.exit_code == 0, result.output
    assert settings.seam_mode_max_steps == 7
    assert settings.mecp_numfreq is True
    assert settings.hessian_method == (
        "analytic" if task == "anafreq" else "numerical"
    )
    assert settings.follow_seam_imaginary_mode is (task == "followseam")


def test_fresh_numfreq_only_uses_real_state_evaluator(
    tmp_path,
    monkeypatch,
    gaussian_jobrunner_no_scratch,
):
    import chemsmart.jobs.gaussian.mecp as module

    calls = []

    class Backend:
        def __init__(self, **kwargs):
            self.label = kwargs["label"]
            self.molecule = kwargs["molecule"]
            self.chkfile = str(tmp_path / (self.label + ".chk"))

        def set_folder(self, folder):
            pass

        def run(self):
            calls.append(self.label)
            Path(self.chkfile).touch()

        def _output(self):
            return SimpleNamespace(
                energies=[0.0],
                forces=[
                    np.array(
                        [[1.0 if self.label.endswith("A") else -1.0, 0.0, 0.0]]
                    )
                ],
                spin_squared_after_annihilation=None,
            )

    monkeypatch.setattr(module, "GaussianGeneralJob", Backend)
    job = GaussianMECPJob(
        molecule=Molecule(symbols=["H"], positions=[[0.0, 0.0, 0.0]]),
        settings=GaussianMECPJobSettings(
            functional="b3lyp",
            basis="6-31g",
            mecp_numfreq_only=True,
            charge_a=0,
            charge_b=0,
            multiplicity_a=1,
            multiplicity_b=3,
        ),
        label="fresh",
        jobrunner=gaussian_jobrunner_no_scratch,
    )
    job.set_folder(str(tmp_path))
    assert job._state_checkpoint_files == {}
    result = job._run()
    assert result.is_minimum
    assert len(calls) > 2
    assert Path(job.final_report_file).is_file()


@pytest.mark.parametrize("backend", ["gaussian", "orca"])
def test_mecp_execution_state_is_initialized_and_reset(backend):
    from chemsmart.jobs.orca.mecp import ORCAMECPJob
    from chemsmart.jobs.orca.settings import ORCAMECPJobSettings

    molecule = Molecule(symbols=["H"], positions=np.zeros((1, 3)))
    if backend == "gaussian":
        job = GaussianMECPJob(
            molecule=molecule,
            settings=GaussianMECPJobSettings(),
            label="state",
        )
    else:
        job = ORCAMECPJob(
            molecule=molecule,
            settings=ORCAMECPJobSettings(
                charge=0, multiplicity1=1, multiplicity2=3
            ),
            label="state",
        )
    expected = {
        "_state_checkpoint_files": {},
        "_last_spin_squared": {"A": None, "B": None},
        "_analytic_hessians": {},
        "_final_report_context": None,
        "_final_convergence_metrics": {},
        "_initial_seam_result": None,
        "_last_seam_result": None,
        "_selected_seam_follow": None,
    }
    for name, value in expected.items():
        assert getattr(job, name) == value
        setattr(job, name, "stale previous run")
    job._reset_execution_state()
    for name, value in expected.items():
        assert getattr(job, name) == value


def test_frequency_only_analyzes_known_stationary_crossing(tmp_path):
    from ase import units

    positions, masses, hessian, diff_grad, expected, _ = (
        make_known_spectrum_model()
    )
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        label="known",
        settings=GaussianMECPJobSettings(
            mecp_numfreq_only=True, multiplicity_a=3, multiplicity_b=1
        ),
        molecule=SimpleNamespace(
            positions=positions * units.Bohr,
            most_abundant_masses=masses,
            symbols=["H", "C", "O"],
        ),
    )
    initial = job.molecule.positions.copy()
    job._state_checkpoint_files = {}
    job._run_state = lambda positions, step, state, **kwargs: (
        0.0,
        0.5 * diff_grad if state == "A" else -0.5 * diff_grad,
    )
    job._compute_numerical_hessian = lambda *args, **kwargs: (hessian, hessian)
    result = job._run()
    np.testing.assert_allclose(result.frequency_analysis.eigenvalues, expected)
    np.testing.assert_array_equal(job.molecule.positions, initial)
    assert job._job_is_complete()
    assert not (tmp_path / "known_optimization").exists()


def test_output_reads_selected_state_outputs(tmp_path, monkeypatch):
    import chemsmart.io.gaussian.output as gaussian_output

    job = make_bare(GaussianMECPJob, folder=str(tmp_path), label="crossing")
    reference_dir = tmp_path / "numerical_frequency"
    reference_dir.mkdir()
    for state in ("A", "B"):
        (reference_dir / f"reference_{state}.log").write_text(
            "Gaussian output", encoding="utf-8"
        )
    report = Path(job.final_report_file)
    report.write_text(
        "state_output_A=numerical_frequency/reference_A.log\n"
        "state_output_B=numerical_frequency/reference_B.log\n"
        "status=COMPLETED\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(
        gaussian_output, "Gaussian16Output", lambda path: Path(path)
    )
    assert job.output["selected"] == {
        "A": reference_dir / "reference_A.log",
        "B": reference_dir / "reference_B.log",
    }
    (reference_dir / "reference_B.log").unlink()
    assert set(job.output["selected"]) == {"A"}
    report.write_text("status=RUNNING\n", encoding="utf-8")
    assert job.output is None


def test_output_keeps_gaussian_step_history(tmp_path, monkeypatch):
    import chemsmart.io.gaussian.output as gaussian_output

    job = make_bare(GaussianMECPJob, folder=str(tmp_path), label="crossing")
    folder = Path(job.optimization_folder)
    folder.mkdir()
    for name in (
        "crossing_step1_A.log",
        "crossing_step1_B.log",
        "crossing_step2_A.log",
    ):
        (folder / name).write_text("output", encoding="utf-8")
    (folder / "crossing_step3_A.log").touch()
    nested = folder / "nested"
    nested.mkdir()
    (nested / "crossing_step4_A.log").write_text("output", encoding="utf-8")
    monkeypatch.setattr(
        gaussian_output, "Gaussian16Output", lambda path: Path(path)
    )
    native = job.output
    assert native["native_output"] is None
    assert not native["selected"]
    assert set(
        native["optimization_steps"]["crossing_optimization/1"][
            "state_outputs"
        ]
    ) == {
        "A",
        "B",
    }
    assert set(
        native["optimization_steps"]["crossing_optimization/2"][
            "state_outputs"
        ]
    ) == {"A"}
    assert "crossing_optimization/3" in native["optimization_steps"]
    assert "crossing_optimization/4" not in native["optimization_steps"]
    assert (
        native["optimization_steps"]["crossing_optimization/1"]["energy_gap"]
        is None
    )


def test_result_without_minimum_check_has_no_check_method(tmp_path):
    from chemsmart.io.mecp import MECPFinalReport

    report = tmp_path / "final_report.log"
    report.write_text(
        "seam_minimum=NOT_CHECKED\nstatus=COMPLETED\n", encoding="utf-8"
    )
    result = MECPFinalReport(str(report)).result
    assert result.is_minimum is None
    assert result.minimum_check_method is None


@pytest.mark.parametrize(
    "output, message",
    [
        (None, "parse energy"),
        (SimpleNamespace(energies=[], forces=[]), "parse energy"),
        (SimpleNamespace(energies=[-1.0], forces=[]), "parse forces"),
        (
            SimpleNamespace(energies=[-1.0], forces=[np.zeros((2, 3))]),
            "force shape",
        ),
    ],
)
def test_gaussian_state_rejects_incomplete_output(
    make_driver_job, monkeypatch, output, message
):
    job = make_driver_job()
    state = SimpleNamespace(
        label="state_A", run=MagicMock(), _output=lambda: output
    )
    monkeypatch.setattr(job, "_state_settings", lambda **kwargs: None)
    monkeypatch.setattr(job, "_state_job", lambda *args: state)
    with pytest.raises(RuntimeError, match=message):
        job._run_state(np.zeros((1, 3)), 1, "A")
    state.run.assert_called_once()


def test_gaussian_restart_uses_saved_geometry_and_checkpoints(
    make_driver_job, monkeypatch
):
    from pathlib import Path

    from ase import units

    job = make_driver_job(max_steps=4, restart=True)
    saved_positions = np.array([[0.4, -0.2, 0.1]])
    job._save_optimizer_state(
        next_step=3,
        positions_bohr=saved_positions,
        current_step_size=0.2,
        prev_merit=None,
        prev_positions=None,
        prev_proj_grad=None,
        inv_hessian=None,
        prev_eff_grad=None,
        prev_positions_bfgs=None,
    )
    folder = Path(job.optimization_folder)
    folder.mkdir(parents=True)
    for state in ("A", "B"):
        (folder / f"{job.label}_{state}.chk").write_text(
            "checkpoint", encoding="utf-8"
        )
    calls = []

    def run_state(positions, step, state):
        calls.append(
            (positions.copy(), step, state, dict(job._state_checkpoint_files))
        )
        return -1.0, np.zeros((1, 3))

    monkeypatch.setattr(job, "_run_state", run_state)
    monkeypatch.setattr(
        job, "_mecp_displacement", lambda **kwargs: (np.zeros((1, 3)),) * 3
    )
    job._run()
    assert [(step, state) for _, step, state, _ in calls] == [
        (3, "A"),
        (3, "B"),
    ]
    np.testing.assert_allclose(calls[0][0], saved_positions)
    np.testing.assert_allclose(
        job.molecule.positions, saved_positions * units.Bohr
    )
    assert set(calls[0][3]) == {(None, "A"), (None, "B")}
    assert "Restarting from saved state at step 3" in Path(
        job.optimization_report_file
    ).read_text(encoding="utf-8")
    assert not Path(job.state_file).exists()


@pytest.mark.parametrize("method", ["bb", "grow_shrink", "harvey"])
def test_gaussian_optimizer_resumes_after_nonconverged_step(
    make_driver_job, monkeypatch, method
):
    from pathlib import Path

    job = make_driver_job(
        max_steps=3, adaptive_step_size=True, step_size_method=method
    )
    calls = []

    def state(positions, step, state):
        calls.append((step, state))
        job._last_spin_squared[state] = 0.75 if state == "A" else None
        return -1.0, np.zeros((1, 3))

    monkeypatch.setattr(job, "_run_state", state)
    monkeypatch.setattr(job, "_is_converged", lambda **kwargs: len(calls) >= 6)
    if method == "harvey":

        def bfgs(**kwargs):
            return (
                np.zeros((1, 3)),
                np.zeros((1, 3)),
                np.zeros((1, 3)),
                np.eye(3),
                "UPDATE",
                0.1,
                0.2,
                np.zeros((1, 3)),
            )

        monkeypatch.setattr(job, "_bfgs_displacement", bfgs)
    else:
        monkeypatch.setattr(
            job, "_mecp_displacement", lambda **kwargs: (np.zeros((1, 3)),) * 3
        )
    job._run()
    assert calls == [
        (step, state) for step in (1, 2, 3) for state in ("A", "B")
    ]
    report = Path(job.optimization_report_file).read_text(encoding="utf-8")
    assert "spin_squared_A=0.750000 spin_squared_B=NA" in report
    assert "Converged at step 3." in report
    assert not Path(job.state_file).exists()


@pytest.mark.parametrize(
    "updated, expected",
    [
        (np.diag([1.0, 1.0, 1.0e-20]), "RESET_ILL_CONDITIONED"),
        (-np.eye(3), "RESET_NON_DESCENT"),
    ],
)
def test_harvey_resets_unusable_inverse_hessian(
    make_driver_job, monkeypatch, updated, expected
):
    job = make_driver_job(step_size_method="harvey")
    monkeypatch.setattr(
        job,
        "_update_inverse_hessian",
        lambda *args, **kwargs: (updated, "UPDATE", 1.0, 1.0),
    )
    displacement, _, _, matrix, status, _, _, effective = (
        job._bfgs_displacement(
            ea=-1.0,
            eb=-1.0,
            grad_a=np.array([[1.0, 0.5, 0.0]]),
            grad_b=np.array([[-1.0, 0.5, 0.0]]),
            prev_positions=np.zeros((1, 3)),
            curr_positions=np.array([[0.0, 0.1, 0.0]]),
            prev_eff_grad=np.zeros(3),
            inv_hessian=np.eye(3),
        )
    )
    assert status == expected
    assert np.linalg.eigvalsh(matrix).min() > 0
    assert np.dot(displacement.ravel(), effective.ravel()) < 0


def test_gaussian_analytic_settings_reject_literal_input(make_driver_job):
    job = make_driver_job()
    settings = GaussianJobSettings(input_string="literal")
    with pytest.raises(ValueError, match="literal input_string"):
        job._analytic_state_settings(settings)


def test_gaussian_missing_completion_and_export_directory(
    make_driver_job, tmp_path
):
    job = make_driver_job()
    assert job.settings_class() is GaussianMECPJobSettings
    assert not job._job_is_complete()
    job.settings.mecp_numfreq_only = True
    assert not job._job_is_complete()
    del job._export_final_gaussian_logs
    source = tmp_path / "original.log"
    source.write_text("original data", encoding="utf-8")
    job._export_final_gaussian_logs({"A": str(source), "B": str(source)})
    assert all(
        Path(path).read_text(encoding="utf-8") == "original data"
        for path in job.final_gaussian_logs.values()
    )


@pytest.mark.parametrize(
    "kwargs,match",
    [
        ({"hessian_method": "bad"}, "hessian_method"),
        (
            {"mecp_numfreq_only": True, "follow_seam_imaginary_mode": True},
            "cannot follow",
        ),
    ],
)
def test_gaussian_invalid_frequency_configuration(kwargs, match):
    with pytest.raises(ValueError, match=match):
        GaussianMECPJobSettings(**kwargs)


def test_gaussian_cartesian_hessian_ignores_nonmatrix_lines(tmp_path):
    path = tmp_path / "hessian.log"
    path.write_text(
        "NAtoms= 1\nForce constants in Cartesian coordinates:\n\nignored text\n 1 2 3\n 9 0.1 0.2 0.3\n 1 invalid\n 1 1D+00\n 2 0 2D+00\n 3 0 0 3D+00\n",
        encoding="utf-8",
    )
    np.testing.assert_allclose(
        Gaussian16Output(str(path)).read_cartesian_hessian(),
        np.diag([1.0, 2.0, 3.0]),
    )
    path.write_text(
        "Force constants in Cartesian coordinates:\n", encoding="utf-8"
    )
    with pytest.raises(RuntimeError, match="atom count"):
        Gaussian16Output(str(path)).read_cartesian_hessian()


def test_mecp_frequency_reader_validates_header_and_multiplicities(tmp_path):
    path = tmp_path / "freq.log"
    path.write_text("wrong header\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Not a CHEMSMART"):
        MECPProjectedFrequencyOutput(str(path))
    path.write_text(
        "CHEMSMART MECP projected frequency analysis\nmultiplicity_A=1\nmultiplicity_B=3\n",
        encoding="utf-8",
    )
    output = MECPProjectedFrequencyOutput(str(path))
    assert (output.multiplicity_a, output.multiplicity_b) == (1, 3)


def test_gaussian_settings_factory_and_link_guard():
    assert isinstance(
        GaussianMECPJobSettings.from_settings(None), GaussianMECPJobSettings
    )


def test_gaussian_header_reads_previous_checkpoint():
    job = SimpleNamespace(chkfile="/work/new.chk", oldchkfile="/work/old.chk")
    writer = make_bare(
        GaussianInputWriter,
        job=job,
        settings=SimpleNamespace(chk=True),
        jobrunner=SimpleNamespace(num_cores=2, mem_gb=4),
    )
    stream = StringIO()
    writer._write_gaussian_header(stream)
    assert "%oldchk=old.chk\n%chk=new.chk" in stream.getvalue()


def test_incomplete_final_result_is_unavailable(tmp_path):
    from chemsmart.io.mecp import MECPFinalReport

    path = tmp_path / "report.log"
    path.write_text("status=RUNNING\n", encoding="utf-8")
    assert MECPFinalReport(str(path)).result is None


def test_gaussian_state_job_dispatches_link_job(make_driver_job, monkeypatch):
    import chemsmart.jobs.gaussian.link as link_module

    job = make_driver_job(use_link=True)
    state = SimpleNamespace(set_folder=MagicMock())
    constructor = MagicMock(return_value=state)
    monkeypatch.setattr(link_module, "GaussianLinkJob", constructor)
    settings = job._state_settings(state="A", step_idx=1, analytic=False)
    returned = job._state_job(np.zeros((1, 3)), 1, "A", None, settings, False)
    assert returned is state
    constructor.assert_called_once()
    assert state.oldchkfile is None


def test_route_removal_handles_separate_equals_value():
    route = GaussianLinkJobSettings._without_route_options(
        "guess= read scf=xqc", {"guess"}
    )
    assert route.strip() == "scf=xqc"


def test_frequency_sections_stop_at_blank_lines(tmp_path):
    path = tmp_path / "sections.log"
    path.write_text(
        "CHEMSMART MECP projected frequency analysis\nGeometry (Angstrom) and masses (amu):\nH 0 0 0 1\n\nignored\nProjected MECP frequencies (cm^-1):\nmode 1: 100.0\n\nignored\n",
        encoding="utf-8",
    )
    output = MECPProjectedFrequencyOutput(str(path))
    assert output.symbols == ["H"]
    np.testing.assert_allclose(output.positions, [[0.0, 0.0, 0.0]])
    assert output.vibrational_frequencies == [100.0]


def test_followseam_report_mode_is_inferred(make_driver_job):
    job = make_driver_job(follow_seam_imaginary_mode=True)
    job.log_results(1, -1.0, -1.0)
    assert job.final_report.fields["mode"] == "followseam"


def test_harvey_rejects_identical_state_gradients(make_driver_job):
    job = make_driver_job()
    with pytest.raises(RuntimeError, match="Difference gradient is too small"):
        job._bfgs_displacement(
            -1.0,
            -1.0,
            np.zeros((1, 3)),
            np.zeros((1, 3)),
            None,
            np.zeros((1, 3)),
            None,
            None,
        )


def test_bfgs_nonfinite_update_preserves_previous_matrix():
    matrix = np.eye(3)
    with np.errstate(invalid="ignore", over="ignore"):
        updated, status, _, _ = GaussianMECPJob._update_inverse_hessian(
            matrix,
            np.array([np.nan, 1.0, 0.0]),
            np.ones(3),
            return_diagnostics=True,
        )
    assert status == "SKIP_NONFINITE"
    np.testing.assert_array_equal(updated, matrix)


def test_gaussian_harvey_rejects_nonfinite_step(make_driver_job, monkeypatch):
    job = make_driver_job(step_size_method="harvey")
    monkeypatch.setattr(
        job,
        "_update_inverse_hessian",
        lambda *args, **kwargs: (np.eye(3), "UPDATE", 1.0, 1.0),
    )
    with np.errstate(over="ignore", invalid="ignore"):
        with pytest.raises(RuntimeError, match="non-finite step"):
            job._bfgs_displacement(
                1e308,
                -1e308,
                np.array([[1.0, 0.0, 0.0]]),
                np.array([[-1.0, 0.0, 0.0]]),
                np.zeros((1, 3)),
                np.ones((1, 3)),
                np.zeros(3),
                np.eye(3),
            )


def test_gaussian_restart_without_saved_orbitals(make_driver_job, monkeypatch):
    job = make_driver_job(max_steps=1, restart=True)
    job._save_optimizer_state(
        next_step=1,
        positions_bohr=np.zeros((1, 3)),
        current_step_size=0.1,
        prev_merit=None,
        prev_positions=None,
        prev_proj_grad=None,
        inv_hessian=None,
        prev_eff_grad=None,
        prev_positions_bfgs=None,
    )
    calls = []

    def state(*args):
        calls.append(dict(job._state_checkpoint_files))
        return -1.0, np.zeros((1, 3))

    monkeypatch.setattr(job, "_run_state", state)
    monkeypatch.setattr(
        job, "_mecp_displacement", lambda **kwargs: (np.zeros((1, 3)),) * 3
    )
    job._run()
    assert calls == [{}, {}]


def test_gaussian_already_minimum_needs_no_follow_branch(
    make_driver_job, monkeypatch
):
    job = make_driver_job(mecp_numfreq=True)
    job._run_state = lambda *args: (-1.0, np.zeros((1, 3)))
    job._mecp_displacement = lambda **kwargs: (np.zeros((1, 3)),) * 3
    result = make_seam_analysis(make_frequency_analysis([100.0]))

    def check(*args):
        job._initial_seam_result = result
        return result

    monkeypatch.setattr(job, "_run_seam_minimum_check", check)
    job._run()
    text = Path(job.optimization_report_file).read_text(encoding="utf-8")
    assert "Initial seam status: MINIMUM" in text
    assert "Final status: VERIFIED MECP MINIMUM" in text
    assert "Seam following: completed" not in text


def test_gaussian_export_requires_both_state_logs(make_driver_job, tmp_path):
    job = make_driver_job()
    del job._export_final_gaussian_logs
    source = tmp_path / "A.log"
    source.write_text("state A", encoding="utf-8")
    with pytest.raises(RuntimeError, match="Missing final state B"):
        job._export_final_gaussian_logs(
            {"A": str(source), "B": str(tmp_path / "missing.log")}
        )
    assert not Path(job.final_gaussian_logs["A"]).exists()


def test_gaussian_history_excludes_nested_state_files(make_driver_job):
    job = make_driver_job()
    folder = Path(job.optimization_folder)
    (folder / "nested").mkdir(parents=True)
    (folder / "nested" / "crossing_step1_A.log").write_text(
        "incomplete", encoding="utf-8"
    )
    (folder / "unrelated.log").write_text("unrelated", encoding="utf-8")
    assert job.output is None


def test_gaussian_history_includes_seam_branch_directory(make_driver_job):
    job = make_driver_job()
    folder = Path(job.mecp_files.follow_folder) / "minus_optimization"
    folder.mkdir(parents=True)
    (folder / "crossing_step2_A.log").write_text(
        "interrupted state", encoding="utf-8"
    )
    output = job.output
    assert len(output["optimization_steps"]) == 1


def test_mecp_frequency_sections_allow_end_of_file(tmp_path):
    path = tmp_path / "geometry.log"
    path.write_text(
        "CHEMSMART MECP projected frequency analysis\nGeometry (Angstrom) and masses (amu):\nH 0 0 0 1\n",
        encoding="utf-8",
    )
    assert MECPProjectedFrequencyOutput(str(path)).symbols == ["H"]
    path.write_text(
        "CHEMSMART MECP projected frequency analysis\nProjected MECP frequencies (cm^-1):\nmode 1: 100.0\n",
        encoding="utf-8",
    )
    assert MECPProjectedFrequencyOutput(str(path)).vibrational_frequencies == [
        100.0
    ]


def test_mecp_thermochemistry_rejects_completed_file_without_frequencies(
    tmp_path,
):
    path = tmp_path / "missing_freq.log"
    path.write_text(
        MECPProjectedFrequencyOutput.HEADER
        + "\n"
        + MECPProjectedFrequencyOutput.TERMINATION_MARKER
        + "\n",
        encoding="utf-8",
    )
    analysis = make_bare(MECPThermochemistry, filename=str(path))
    with pytest.raises(ValueError, match="does not contain projected"):
        _ = analysis.file_object


def test_route_removal_preserves_option_without_attached_value():
    assert (
        GaussianLinkJobSettings._without_route_options(
            "stable scf=xqc", {"stable"}
        ).strip()
        == "scf=xqc"
    )


@pytest.mark.parametrize("checkpoint_exists", [False, True])
def test_analytic_state_requires_existing_reference_checkpoint(
    tmp_path, checkpoint_exists
):
    job = make_bare(
        GaussianMECPJob,
        molecule=Molecule(symbols=["H"], positions=[[0, 0, 0]]),
        folder=str(tmp_path),
        label="crossing",
    )
    missing = tmp_path / "missing.chk"
    job._state_checkpoint_files = (
        {("reference", "A"): str(missing)} if checkpoint_exists else {}
    )
    with pytest.raises(
        RuntimeError, match="requires the reference checkpoint"
    ):
        job._state_job(
            np.zeros((1, 3)),
            0,
            "A",
            "reference",
            GaussianJobSettings(),
            analytic=True,
        )
