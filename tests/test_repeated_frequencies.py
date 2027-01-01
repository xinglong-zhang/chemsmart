"""Outputs that list their vibrational frequencies more than once.

Gaussian does so for ``opt=(ts,calcall) freq`` and ORCA for a search that
starts from a calculated Hessian. Only the last analysis, which belongs to the
final structure, may be used.
"""

import os

import numpy as np
import pytest

from chemsmart.analysis.thermochemistry import Thermochemistry
from chemsmart.io.gaussian.output import Gaussian16Output
from chemsmart.io.orca.output import ORCAOutput
from chemsmart.io.pyscf.output import PySCFOutput
from chemsmart.io.xtb.output import XTBOutput


class TestGaussian:
    def test_last_analysis_is_used(self, gaussian_pd_insertion_ts_r_outfile):
        output = Gaussian16Output(gaussian_pd_insertion_ts_r_outfile)
        assert output.num_atoms == 42
        # first analysis: -112.2257, 34.8697
        assert output.vibrational_frequencies[:2] == [-112.2250, 34.8750]
        for values in (
            output.vibrational_frequencies,
            output.reduced_masses,
            output.force_constants,
            output.ir_intensities,
            output.vibrational_mode_symmetries,
            output.vibrational_modes,
            output.molecule.vibrational_frequencies,
        ):
            assert len(values) == 3 * 42 - 6

    def test_thermochemistry_of_transition_state(
        self, gaussian_pd_insertion_ts_r_outfile
    ):
        """One imaginary frequency is found, and G matches Gaussian's."""
        thermochemistry = Thermochemistry(
            gaussian_pd_insertion_ts_r_outfile,
            temperature=298.15,
            pressure=1.0,
            energy_units="hartree",
        )
        thermochemistry.check_frequencies()
        energy = 4.3597447222e-18 * 6.02214076e23
        assert np.isclose(
            thermochemistry.zero_point_energy / energy, 0.326865, atol=1e-5
        )
        assert np.isclose(
            thermochemistry.gibbs_free_energy / energy,
            -1178.515941,
            atol=2e-4,
        )

    def test_thermochemistry_of_minimum(
        self, gaussian_co2_opt_outfile, gaussian_co2_repeated_freq_outfile
    ):
        """A minimum has no imaginary mode to reveal doubled frequencies."""
        once, twice = (
            Thermochemistry(path, temperature=298.15, pressure=1.0)
            for path in (
                gaussian_co2_opt_outfile,
                gaussian_co2_repeated_freq_outfile,
            )
        )
        assert twice.vibrational_frequencies == once.vibrational_frequencies
        assert twice.zero_point_energy == once.zero_point_energy
        assert twice.gibbs_free_energy == once.gibbs_free_energy


class TestORCA:
    def test_last_frequencies_and_modes_are_used(self, orca_hcn_ts_outfile):
        output = ORCAOutput(orca_hcn_ts_outfile)
        # starting structure: -1076.84, 2079.56, 2742.63
        assert output.vibrational_frequencies == [-1122.72, 2091.27, 2629.38]
        assert output.num_translation_and_rotation_modes == 6
        assert len(output.normal_modes) == 9
        assert len(output.vibrational_modes) == 3
        assert output.integrated_absorption_coefficients == [10.31, 151.11]
        assert len(output.transition_dipoles) == 2

    def test_last_thermochemistry_is_used(self, orca_hcn_ts_outfile):
        output = ORCAOutput(orca_hcn_ts_outfile)
        assert output.zero_point_energy == 0.01075445
        assert output.electronic_energy == -93.27590902
        assert output.enthalpy == -93.26137738
        assert output.gibbs_free_energy == -93.28616476
        assert np.isclose(output.electronic_energy, output.energies[-1])

    def test_structure_can_be_displaced_along_imaginary_mode(
        self, orca_hcn_ts_outfile
    ):
        molecule = ORCAOutput(orca_hcn_ts_outfile).molecule
        displaced = molecule.vibrationally_displaced(mode_idx=1, amp=0.5)
        assert not np.allclose(displaced.positions, molecule.positions)

    def test_output_cut_off_after_the_enthalpy(
        self, tmp_path, orca_hcn_ts_outfile
    ):
        """The symmetry of the first analysis must not be used instead."""
        with open(orca_hcn_ts_outfile, encoding="utf-8") as f:
            text = f.read()
        path = tmp_path / "cut.out"
        end = text.rindex("Point Group:", text.rindex("\nENTHALPY"))
        path.write_text(text[:end], encoding="utf-8")
        output = ORCAOutput(str(path))
        assert output.point_group is None
        assert output.rotational_symmetry_number is None


class TestOtherPrograms:
    """xTB and PySCF keep one analysis per calculation."""

    @pytest.mark.parametrize(
        "folder, num_atoms",
        [("water_ohess", 3), ("acetaldehyde_hess", 7)],
    )
    def test_xtb(self, xtb_outputs_directory, folder, num_atoms):
        output = XTBOutput(os.path.join(xtb_outputs_directory, folder))
        num_modes = 3 * num_atoms - 6
        assert len(output.vibrational_frequencies) == num_modes
        assert len(output.g98_file.vibrational_frequencies) == num_modes
        assert len(output.g98_file.vibrational_modes) == num_modes

    @pytest.mark.parametrize(
        "folder", ["water_opt_gas_phase", "water_hess_gas_phase"]
    )
    def test_pyscf(self, pyscf_outputs_directory, folder):
        output = PySCFOutput(
            os.path.join(pyscf_outputs_directory, folder, f"{folder}.h5")
        )
        assert len(output.vibrational_frequencies) == 3
        assert len(output.vibrational_modes) == 3
