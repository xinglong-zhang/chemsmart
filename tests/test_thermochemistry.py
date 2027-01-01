import importlib
import os
import os.path
import shutil
from shutil import copyfile
from unittest.mock import MagicMock, patch

import numpy as np
import pytest
from ase import units
from click.testing import CliRunner

from chemsmart.analysis.thermochemistry import (
    BoltzmannAverageThermochemistry,
    Thermochemistry,
    ThermochemistryError,
    thermochemistry_from_file,
)
from chemsmart.cli.thermochemistry.thermochemistry import (
    resolve_entropy_cutoff,
    thermochemistry,
)
from chemsmart.io.gaussian.output import Gaussian16Output
from chemsmart.io.molecules.structure import Molecule
from chemsmart.io.orca.output import ORCAOutput
from chemsmart.io.pyscf.output import PySCFOutput
from chemsmart.io.xtb.output import XTBOutput
from chemsmart.jobs.gaussian import GaussianOptJob
from chemsmart.jobs.thermochemistry.boltzmann import (
    BoltzmannAverageThermochemistryJob,
)
from chemsmart.jobs.thermochemistry.job import ThermochemistryJob
from chemsmart.jobs.thermochemistry.runner import ThermochemistryJobRunner
from chemsmart.jobs.thermochemistry.settings import ThermochemistryJobSettings
from chemsmart.settings.gaussian import GaussianProjectSettings
from chemsmart.utils.constants import (
    cal_to_joules,
    hartree_to_joules,
    joule_per_mol_to_hartree,
)
from tests.helpers import (
    make_spec_thermochemistry_mock,
    make_thermochemistry_mock,
    run_boltzmann_and_capture_kwargs,
    run_thermochemistry_and_capture_settings,
    run_thermochemistry_directory_mode,
    run_thermochemistry_with_directory,
    thermochemistry_cached_value,
    write_text_file,
)


class TestThermochemistry:
    @pytest.mark.parametrize(
        "root,excitation_hartree", [(1, 0.1), (2, 0.15), (3, 0.2)]
    )
    def test_td_thermochemistry_uses_target_state_energy(
        self,
        gaussian_co2_opt_outfile,
        write_tmp_file,
        root,
        excitation_hartree,
    ):
        """Keep the frequency corrections while shifting E and G to TD."""
        lines = []
        with open(gaussian_co2_opt_outfile, encoding="utf-8") as source:
            for line in source:
                if line.lstrip().startswith("#"):
                    line = f"{line.rstrip()} TD=(NStates=3,Root={root})\n"
                lines.append(line)
                if "SCF Done:" in line:
                    scf_energy = float(line.split("=")[1].split()[0])
                    lines.append(
                        " Total Energy, E(TD-HF/TD-DFT) = "
                        f"{scf_energy + excitation_hartree:.9f}\n"
                    )
        td_file = write_tmp_file("co2_td.log", "".join(lines))
        options = dict(
            temperature=298.15, s_freq_cutoff=100, h_freq_cutoff=100
        )
        ground = thermochemistry_from_file(gaussian_co2_opt_outfile, **options)
        excited = thermochemistry_from_file(td_file, **options)

        shift = excitation_hartree * hartree_to_joules * units._Nav
        assert ground.file_object.td_root is None
        assert excited.file_object.td_root == root
        assert (
            excited.electronic_energy - ground.electronic_energy
        ) == pytest.approx(shift)
        assert (
            excited.gibbs_free_energy - ground.gibbs_free_energy
        ) == pytest.approx(shift)
        assert (
            excited.qrrho_gibbs_free_energy - ground.qrrho_gibbs_free_energy
            == pytest.approx(shift)
        )

    def test_thermochemistry_from_gaussian_output(
        self, gaussian_singlet_opt_outfile
    ):
        """Values from Goodvices, as a reference:
                 Structure E ZPE H T.S
                 T.qh-S G(T) qh-G(T)
           ********************************************************************
        o nhc_neutral_singlet -1864.040180 0.284336
        -1863.732135 0.079236 0.072784 -1863.811371 -1863.804919
        """
        assert os.path.exists(gaussian_singlet_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_singlet_opt_outfile)
        assert g16_output.normal_termination

        mol = g16_output.molecule
        assert mol.empirical_formula == "C19H12F3I2N3O"
        assert np.isclose(mol.mass, 609.1230, rtol=1e-3)

        mol_as_ase_atoms = mol.to_ase()
        (
            mol_as_ase_atoms_moi_along_principal_axes,
            mol_as_ase_atoms_moi_principal_axes,
        ) = mol_as_ase_atoms.get_moments_of_inertia(vectors=True)

        assert np.allclose(mol.masses, mol_as_ase_atoms.get_masses())
        assert np.allclose(mol.positions, mol_as_ase_atoms.get_positions())
        assert np.allclose(
            mol.center_of_mass, mol_as_ase_atoms.get_center_of_mass()
        )

        # same moments of inertia along principal axes as from ase
        assert np.allclose(
            mol.moments_of_inertia,
            mol_as_ase_atoms_moi_along_principal_axes,
        )

        assert np.allclose(
            mol.moments_of_inertia,
            np.array([3111.56720644, 6850.18931668, 9483.18883579]),
            atol=1e-4,
        )

        # same moments of inertia principal axes as from ase
        assert np.allclose(
            mol.moments_of_inertia_principal_axes,
            mol_as_ase_atoms_moi_principal_axes,
        )

        # test moments of inertia from molecular
        # structure and from Gaussian output
        # can't get moments of inertia from
        # Gaussian output due to printing *****
        assert np.allclose(
            g16_output.moments_of_inertia, np.array([np.inf, np.inf, np.inf])
        )

        # test moments of inertia principal axes from
        # molecular structure and from Gaussian output
        assert np.allclose(
            mol.moments_of_inertia_principal_axes,
            g16_output.moments_of_inertia_principal_axes,
            atol=1e-4,
        )

        assert np.allclose(
            g16_output.moments_of_inertia_principal_axes[0],
            [0.99974, -0.02291, 0.00147],
        )

        # test rotational temperatures from molecule
        # (direct calc) same as from Gaussian output
        assert np.allclose(
            mol.rotational_temperatures,
            g16_output.rotational_temperatures,
            atol=1e-4,
        )  # [0.0078, 0.00354, 0.00256]

        expected_E = (
            -1864.040180
        )  # in Hartree, from Gaussian output last SCF Done value:
        # SCF Done:  E(RM062X) =  -1864.04018044     A.U. after    1 cycles
        assert np.isclose(g16_output.energies[-1], expected_E, rtol=10e-6)

        expected_ZPE = 0.284336  # in Hartree, from Gaussian output:
        # Zero-point correction=
        # 0.284336 (Hartree/Particle)
        assert np.isclose(
            g16_output.zero_point_energy, expected_ZPE, rtol=10e-6
        )

        # Thermochemistry using weighted mass
        thermochem1 = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            pressure=1,
            use_weighted_mass=True,
        )

        # q_t = (2 * pi * m * k_B * T / h^2)^(3/2) * (k_B * T / P)
        # here T = 298.15 K, P = 1 atm = 101325 Pa
        # k_B = 1.380649 * 10^-23 J/K
        # h = 6.62606957 * 10^-34 J s
        # A_N = 6.0221408e+23 mol^-1
        # using these constants, we got 8.732609925501497e+48
        expected_translational_partition_function = (
            (
                2
                * np.pi
                * (
                    mol.natural_abundance_weighted_mass
                    / (6.0221408 * 1e23 * 1000)
                )
                * 1.380649
                * 1e-23
                * 298.15
                / (6.62606957 * 1e-34 * 6.62606957 * 1e-34)
            )
        ) ** (3 / 2) * (1.380649 * 1e-23 * 298.15 / 101325)
        assert np.isclose(
            thermochem1.translational_partition_function,
            expected_translational_partition_function,
        )

        # Thermochemsitry not using weighted mass
        thermochem1 = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            pressure=1,
            use_weighted_mass=False,
        )

        # q_t = (2 * pi * m * k_B * T / h^2)^(3/2) * (k_B * T / P)
        expected_translational_partition_function = (
            (
                2
                * np.pi
                * (mol.most_abundant_mass / (6.0221408 * 1e23 * 1000))
                * 1.380649
                * 1e-23
                * 298.15
                / (6.62606957 * 1e-34 * 6.62606957 * 1e-34)
            )
        ) ** (3 / 2) * (1.380649 * 1e-23 * 298.15 / 101325)
        assert np.isclose(
            thermochem1.translational_partition_function,
            expected_translational_partition_function,
        )
        assert not np.isclose(mol.mass, mol.most_abundant_mass)

        # Thermochemsitry not using weighted mass at different temperature
        thermochem2 = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=598.15,
            pressure=1.2,
            use_weighted_mass=False,
        )

        expected_translational_partition_function2 = (
            (
                2
                * np.pi
                * (mol.most_abundant_mass / (6.0221408 * 1e23 * 1000))
                * 1.380649
                * 1e-23
                * 598.15
                / (6.62606957 * 1e-34 * 6.62606957 * 1e-34)
            )
        ) ** (3 / 2) * (1.380649 * 1e-23 * 598.15 / (1.2 * 101325))

        assert np.isclose(
            thermochem2.translational_partition_function,
            expected_translational_partition_function2,
        )

    def test_thermochemistry_co2(
        self,
        tmpdir,
        monkeypatch,
        gaussian_yaml_settings_gas_solv_project_name,
        gaussian_jobrunner_scratch,
        orca_co2_output,
    ):
        # set scratch
        gaussian_jobrunner_scratch.scratch_dir = tmpdir

        mol = Molecule.from_filepath(orca_co2_output)
        tmp_path = os.path.join(tmpdir, "CO2.com")

        monkeypatch.chdir(tmpdir)
        mol.write_com(tmp_path)

        # get project settings
        project_settings = GaussianProjectSettings.from_project(
            gaussian_yaml_settings_gas_solv_project_name
        )
        settings = project_settings.opt_settings()
        settings.charge = 0
        settings.multiplicity = 1

        # create gaussian job

        job = GaussianOptJob.from_filename(
            filename=tmp_path,
            settings=settings,
            jobrunner=gaussian_jobrunner_scratch,
        )
        assert isinstance(job, GaussianOptJob)

        # run the job
        job.run()
        assert job.is_complete()

        # check that the job finished
        tmp_log_path = tmpdir.join("CO2_fake.log")
        assert os.path.exists(tmp_log_path)
        assert np.isclose(mol.mass, 44.01, rtol=1e-2)

        # get thermochemistry for CO2 molecule
        # CO2_fake.log file has no thermochemistry data
        # since it was run with fake gaussian
        thermochem1 = Thermochemistry(
            filename=tmp_log_path, temperature=298.15, pressure=1
        )
        assert np.isclose(
            thermochem1.translational_partition_function, 1.15e7, rtol=1e5
        )
        assert thermochem1.vibrational_frequencies is None


class TestThermochemistryCO2:
    """CO2 is used as an example to test the
    thermochemical properties of linear molecules."""

    def test_thermochemistry_co2_gaussian_output(
        self, gaussian_co2_opt_outfile
    ):
        """Values from Gaussian output
        Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.
        Atom     1 has atomic number  8 and mass  15.99491
        Atom     2 has atomic number  8 and mass  15.99491
        Atom     3 has atomic number  6 and mass  12.00000
        Molecular mass:    43.98983 amu.
        Principal axes and moments of inertia in atomic units:
                                  1         2         3
            Eigenvalues --     0.00000 154.53094 154.53094
                  X           -0.00000   1.00000  -0.00000
                  Y            0.00000   0.00000   1.00000
                  Z            1.00000   0.00000  -0.00000
        This molecule is a prolate symmetric top.
        Rotational symmetry number  2.
        Rotational temperature (Kelvin)      0.56050
        Rotational constant (GHZ):          11.678834
        """
        assert os.path.exists(gaussian_co2_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_co2_opt_outfile)
        assert g16_output.normal_termination
        assert g16_output.jobtype == "opt"
        assert g16_output.freq
        assert g16_output.num_atoms == 3
        mol = g16_output.molecule
        mol_as_ase_atoms = mol.to_ase()
        (
            mol_as_ase_atoms_moi_along_principal_axes,
            mol_as_ase_atoms_moi_principal_axes,
        ) = mol_as_ase_atoms.get_moments_of_inertia(vectors=True)

        assert np.allclose(mol.masses, mol_as_ase_atoms.get_masses())
        assert np.allclose(mol.positions, mol_as_ase_atoms.get_positions())
        assert np.allclose(
            mol.center_of_mass, mol_as_ase_atoms.get_center_of_mass()
        )
        assert np.allclose(
            mol.moments_of_inertia,
            mol_as_ase_atoms_moi_along_principal_axes,
        )
        assert np.allclose(
            mol.moments_of_inertia_principal_axes,
            mol_as_ase_atoms_moi_principal_axes,
        )
        # test moments of inertia from molecular
        # structure and from gaussian output
        assert np.allclose(
            mol.moments_of_inertia, g16_output.moments_of_inertia, rtol=1e-2
        )
        assert np.allclose(
            mol.moments_of_inertia_principal_axes[0],
            g16_output.moments_of_inertia_principal_axes[0],
        )

        # components X and Y are swapped but they are
        # physically the same (same moment of inertia values)
        assert np.allclose(
            mol.moments_of_inertia_principal_axes[1],
            g16_output.moments_of_inertia_principal_axes[2],
        )
        assert np.allclose(
            mol.moments_of_inertia_principal_axes[2],
            g16_output.moments_of_inertia_principal_axes[1],
        )
        assert mol.empirical_formula == "CO2"
        assert g16_output.multiplicity == 1
        assert np.isclose(g16_output.energies[-1], -188.444679593)
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 44.0095457453718
        )  # use_weighted_mass=True
        assert np.isclose(
            mol.most_abundant_mass, 43.98982923914
        )  # use_weighted_mass=False
        assert np.isclose(g16_output.mass, 43.98983)
        assert np.isclose(
            g16_output.moments_of_inertia[-1], 43.27307045
        )  # in amu Å^2
        assert np.isclose(
            mol.moments_of_inertia_weighted_mass[-1], 43.285212973529816
        )  # use_weighted_mass=True
        assert np.isclose(
            mol.moments_of_inertia_most_abundant_mass[-1], 43.27306478437749
        )  # use_weighted_mass=False
        assert g16_output.rotational_symmetry_number == 2
        assert g16_output.rotational_temperatures == [0.56050]
        assert g16_output.rotational_constants_in_Hz == [11.678834 * 1e9]
        assert g16_output.vibrational_frequencies == [
            653.7393,
            653.7393,
            1389.0254,
            2472.7660,
        ]
        assert mol.is_linear
        assert (
            g16_output.num_vib_frequencies == 4
        )  # vDOF = 3 * num_atoms - 5 since CO2 is a linear molecule

        thermochem0 = Thermochemistry(
            filename=gaussian_co2_opt_outfile,
            temperature=298.15,
            pressure=1,
            use_weighted_mass=True,
        )
        # q_t = (2 * pi * m * k_B * T / h^2)^(3/2) * (k_B * T / P)
        # here T = 298.15 K, P = 1 atm = 101325 Pa
        # k_B = 1.3806488 * 10^-23 J/K
        # h = 6.62606957 * 10^-34 J s
        # N_A = 6.02214129 * 10^23 mol^-1
        # using these constants, we got 11475568.704837948
        expected_translational_partition_function = (
            2
            * np.pi
            * (
                mol.natural_abundance_weighted_mass
                / (6.02214129 * 1e23 * 1000)
            )
            * 1.3806488
            * 1e-23
            * 298.15
            / (6.62606957 * 1e-34) ** 2
        ) ** (3 / 2) * (1.3806488 * 1e-23 * 298.15 / 101325)
        assert np.isclose(
            thermochem0.translational_partition_function,
            expected_translational_partition_function,
        )

        # S_t = R * [ln(q_t) + 1 + 3 / 2]
        # R = 8.314462145468951 J mol^-1 K^-1
        # using these constants, we got 155.94381435430543 J mol^-1 K^-1
        expected_translational_entropy = 8.314462145468951 * (
            np.log(expected_translational_partition_function) + 1 + 3 / 2
        )
        assert np.isclose(
            thermochem0.translational_entropy,
            expected_translational_entropy,
        )

        # E_t = 3/2 * R * T
        # we got 3718.4353330073513 J mol^-1
        expected_translational_internal_energy = (
            3 / 2 * 8.314462145468951 * 298.15
        )
        assert np.isclose(
            thermochem0.translational_internal_energy,
            expected_translational_internal_energy,
        )

        # C_t = 3/2 * R
        # we got 12.471693218203427 J mol^-1 K^-1
        expected_translational_heat_capacity = 3 / 2 * 8.314462145468951
        assert np.isclose(
            thermochem0.translational_heat_capacity,
            expected_translational_heat_capacity,
        )

        # q_e = ω_0
        # ω_0 = multiplicity
        # we got 1
        expected_electronic_partition_function = g16_output.multiplicity
        assert np.isclose(
            thermochem0.electronic_partition_function,
            expected_electronic_partition_function,
        )

        # S_e = R * ln(q_e)
        # we got 0 J mol^-1 K^-1
        expected_electronic_entropy = 8.314462145468951 * np.log(
            expected_electronic_partition_function
        )
        assert np.isclose(
            thermochem0.electronic_entropy,
            expected_electronic_entropy,
        )

        # E_e = 0 J mol^-1
        expected_electronic_internal_energy = 0
        assert np.isclose(
            thermochem0.electronic_internal_energy,
            expected_electronic_internal_energy,
        )

        # C_e = 0 J mol^-1 K^-1
        expected_electronic_heat_capacity = 0
        assert np.isclose(
            thermochem0.electronic_heat_capacity,
            expected_electronic_heat_capacity,
        )

        # q_r = 1 / σ_r * (T / Θ_r)
        # Θ_r = h^2 / (8 * pi^2 * I * k_B)
        # 1 Angstrom = 1 * 10^-10 m
        # using these constants, we got 266.0445737136595
        expected_rotational_partition_function = (
            1
            / g16_output.rotational_symmetry_number
            * (
                298.15
                / (
                    (6.62606957 * 1e-34) ** 2
                    / (
                        8
                        * np.pi**2
                        * (
                            mol.moments_of_inertia_weighted_mass[-1]
                            / (6.02214129 * 1e23 * 1000)
                            * 1e-10**2
                        )
                        * 1.3806488
                        * 1e-23
                    )
                )
            )
        )
        assert np.isclose(
            thermochem0.rotational_partition_function,
            expected_rotational_partition_function,
        )

        # S_r = R * (ln(q_r) + 1)
        # we got 54.739623984828 J mol^-1 K^-1
        expected_rotational_entropy = 8.314462145468951 * (
            np.log(expected_rotational_partition_function) + 1
        )
        assert np.isclose(
            thermochem0.rotational_entropy,
            expected_rotational_entropy,
        )

        # E_r = R * T
        # we got 2478.956888671568 J mol^-1
        expected_rotational_internal_energy = 8.314462145468951 * 298.15
        assert np.isclose(
            thermochem0.rotational_internal_energy,
            expected_rotational_internal_energy,
        )

        # C_r = R
        expected_rotational_heat_capacity = 8.314462145468951
        assert np.isclose(
            thermochem0.rotational_heat_capacity,
            expected_rotational_heat_capacity,
        )

        # q_v = q_1 * q_2 * ... * q_vDOF
        # For the zero reference point is the bottom of the well (BOT)
        # q_v,K = exp(-Θ_v,K / (2 * T)) / (1 - exp(-Θ_v,K / T))
        # Θ_v,K = h * v_K / k_B
        # c = 2.99792458 * 10^10 cm s^-1
        vibrational_frequencies = np.array(g16_output.vibrational_frequencies)
        expected_theta = (
            6.62606957
            * 1e-34
            * vibrational_frequencies
            * 2.99792458
            * 1e10
            / (1.3806488 * 1e-23)
        )
        # we got [0.21571805, 0.21571805, 0.03507491, 0.00256349]
        expected_vibrational_partition_function_by_mode_bot = np.exp(
            -expected_theta / (2 * 298.15)
        ) / (1 - np.exp(-expected_theta / 298.15))
        assert np.allclose(
            thermochem0.vibrational_partition_function_by_mode_bot,
            expected_vibrational_partition_function_by_mode_bot,
        )
        # we got 4.184098315130738e-06
        expected_vibrational_partition_function_bot = np.prod(
            expected_vibrational_partition_function_by_mode_bot
        )
        assert np.isclose(
            thermochem0.vibrational_partition_function_bot,
            expected_vibrational_partition_function_bot,
        )

        # For the zero reference point is the
        # first vibrational energy level (V=0)
        # q_v,K = 1 / (1 - exp(-Θ_v,K / T))
        # we got [1.04454961, 1.04454961, 1.00122874, 1.00000657]
        expected_vibrational_partition_function_by_mode_v0 = 1 / (
            1 - np.exp(-expected_theta / 298.15)
        )
        assert np.allclose(
            thermochem0.vibrational_partition_function_by_mode_v0,
            expected_vibrational_partition_function_by_mode_v0,
        )
        # we got 1.0924317232036713
        expected_vibrational_partition_function_v0 = np.prod(
            expected_vibrational_partition_function_by_mode_v0
        )
        assert np.isclose(
            thermochem0.vibrational_partition_function_v0,
            expected_vibrational_partition_function_v0,
        )

        # S_v = R * Σ((Θ_v,K / T) / (exp(Θ_v,K
        # / T) - 1) - ln(1 - exp(-Θ_v,K / T)))
        # we got 3.1412492303422708 J mol^-1 K^-1
        expected_vibrational_entropy = 8.314462145468951 * np.sum(
            (expected_theta / 298.15) / (np.exp(expected_theta / 298.15) - 1)
            - np.log(1 - np.exp(-expected_theta / 298.15))
        )
        assert np.isclose(
            thermochem0.vibrational_entropy,
            expected_vibrational_entropy,
        )

        # E_v = R * Σ(Θ_v,K * (1/2 + 1 / (exp(Θ_v,K / T) - 1)))
        # we got 31636.50928586775 J mol^-1
        expected_vibrational_internal_energy = 8.314462145468951 * np.sum(
            expected_theta
            * (1 / 2 + 1 / (np.exp(expected_theta / 298.15) - 1))
        )
        assert np.isclose(
            thermochem0.vibrational_internal_energy,
            expected_vibrational_internal_energy,
        )

        # C_v = R * Σ(exp(-Θ_v,K / T) * ((Θ_v,K
        # / T) / (exp(-Θ_v,K / T) - 1))^2)
        # we got 8.16865700927472 J mol^-1 K^-1
        expected_vibrational_heat_capacity = 8.314462145468951 * np.sum(
            np.exp(-expected_theta / 298.15)
            * (
                (expected_theta / 298.15)
                / (np.exp(-expected_theta / 298.15) - 1)
            )
            ** 2
        )
        assert np.isclose(
            thermochem0.vibrational_heat_capacity,
            expected_vibrational_heat_capacity,
        )

        # q_tot = q_t * q_r * q_v * q_e
        # we got 3335208016.8069067
        expected_total_partition_function = (
            expected_translational_partition_function
            * expected_rotational_partition_function
            * expected_vibrational_partition_function_v0
            * expected_electronic_partition_function
        )
        assert np.isclose(
            thermochem0.total_partition_function,
            expected_total_partition_function,
        )

        # S_tot = S_t + S_r + S_v + S_e
        # we got 213.8246875694757 J mol^-1 K^-1
        expected_total_entropy = (
            expected_translational_entropy
            + expected_rotational_entropy
            + expected_vibrational_entropy
            + expected_electronic_entropy
        )
        assert np.isclose(
            thermochem0.total_entropy,
            expected_total_entropy,
        )

        # E_tot = E_t + E_r + E_v + E_e
        # we got 37833.90150754667 J mol^-1
        expected_total_internal_energy = (
            expected_translational_internal_energy
            + expected_rotational_internal_energy
            + expected_vibrational_internal_energy
            + expected_electronic_internal_energy
        )
        assert np.isclose(
            thermochem0.total_internal_energy,
            expected_total_internal_energy,
        )

        # C_tot = C_t + C_r + C_v + C_e
        # we got 28.954812372947096 J mol^-1 K^-1
        expected_total_heat_capacity = (
            expected_translational_heat_capacity
            + expected_rotational_heat_capacity
            + expected_vibrational_heat_capacity
            + expected_electronic_heat_capacity
        )
        assert np.isclose(
            thermochem0.total_heat_capacity,
            expected_total_heat_capacity,
        )

        thermochem1 = Thermochemistry(
            filename=gaussian_co2_opt_outfile,
            temperature=298.15,
            pressure=1,
            use_weighted_mass=False,
        )
        """Values from Gaussian output
                            E (Thermal)             CV                S
                             KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
        Total                    9.043              6.920             51.103
        Electronic               0.000              0.000              0.000
        Translational            0.889              2.981             37.270
        Rotational               0.592              1.987             13.083
        Vibrational              7.561              1.952              0.751
                              Q            Log10(Q)             Ln(Q)
        Total Bot       0.127619D+05          4.105917          9.454223
        Total V=0       0.333203D+10          9.522709         21.926848
        Vib (Bot)       0.418410D-05         -5.378398        -12.384219
        Vib (V=0)       0.109243D+01          0.038394          0.088406
        Electronic      0.100000D+01          0.000000          0.000000
        Translational   0.114679D+08          7.059482         16.255059
        Rotational      0.265970D+03          2.424833          5.583383
        """
        assert np.isclose(
            thermochem1.translational_partition_function,
            0.114679e08,
        )
        assert np.isclose(
            thermochem1.translational_entropy / cal_to_joules,
            37.270,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.translational_internal_energy / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.translational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.electronic_partition_function, 0.100000e01
        )
        assert np.isclose(
            thermochem1.electronic_entropy / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.electronic_internal_energy / (cal_to_joules * 1000),
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.electronic_heat_capacity / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.rotational_partition_function, 0.265970e03
        )
        assert np.isclose(
            thermochem1.rotational_entropy / cal_to_joules, 13.083, atol=1e-3
        )
        assert np.isclose(
            thermochem1.rotational_internal_energy / (cal_to_joules * 1000),
            0.592,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.rotational_heat_capacity / cal_to_joules,
            1.987,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.vibrational_partition_function_bot,
            0.418410e-05,
        )
        assert np.isclose(
            thermochem1.vibrational_partition_function_v0,
            0.109243e01,
        )
        assert np.isclose(
            thermochem1.vibrational_entropy / cal_to_joules, 0.751, atol=1e-3
        )
        assert np.isclose(
            thermochem1.vibrational_internal_energy / (cal_to_joules * 1000),
            7.561,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.vibrational_heat_capacity / cal_to_joules,
            1.952,
            atol=1e-3,
        )
        assert np.isclose(thermochem1.total_partition_function, 0.333203e10)
        assert np.isclose(
            thermochem1.total_entropy / cal_to_joules,
            51.103,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.total_internal_energy / (cal_to_joules * 1000),
            9.043,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem1.total_heat_capacity / cal_to_joules,
            6.920,
            atol=1e-3,
        )

    def test_thermochemistry_co2_orca_output(self, orca_co2_output):
        """Values from ORCA output
        --------------------------
        THERMOCHEMISTRY AT 298.15K
        --------------------------

        Temperature         ...   298.15 K
        Pressure            ...     1.00 atm
        Total Mass          ...    44.01 AMU
        ...
        The molecule is recognized as being linear
        ...
        freq.     679.10  E(vib)   ...       0.08
        freq.     679.10  E(vib)   ...       0.08
        freq.    1440.27  E(vib)   ...       0.00
        freq.    2532.19  E(vib)   ...       0.00
        ...
        Point Group:  D(inf)h, Symmetry Number:   1
        Rotational constants in cm-1:     0.000000     0.394105     0.394105
        """
        assert os.path.exists(orca_co2_output)
        orca_out = ORCAOutput(filename=orca_co2_output)
        assert orca_out.normal_termination
        assert orca_out.jobtype == "opt"
        assert orca_out.num_atoms == 3
        mol = orca_out.molecule
        assert mol.empirical_formula == "CO2"
        assert orca_out.multiplicity == 1
        assert np.isclose(orca_out.energies[-1], -188.370538039014)
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 44.0095457453718
        )  # use_weighted_mass=True
        assert np.isclose(orca_out.mass, 44.01)
        assert orca_out.rotational_symmetry_number == 1
        assert orca_out.rotational_constants_in_wavenumbers == [
            0.000000,
            0.394105,
            0.394105,
        ]
        assert orca_out.vibrational_frequencies == [
            679.10,
            679.10,
            1440.27,
            2532.19,
        ]
        assert mol.is_linear
        assert orca_out.num_vibration_modes == 4

    def test_thermochemistry_co2_xtb_output(self, xtb_co2_outfolder):
        """Values from xTB output
                   -------------------------------------------------
                  |                Geometry Summary                 |
                   -------------------------------------------------

              molecular mass/u    :       44.0095457
           center of mass at/Å    :       -0.0000000       0.0000000       0.0000000
          moments of inertia/u·Å² :       -0.3040259E-14   0.4185248E+02   0.4185248E+02
        rotational constants/cm⁻¹ :       -0.5544801E+16   0.4027869E+00   0.4027869E+00
        ...
                   -------------------------------------------------
                  |               Frequency Printout                |
                   -------------------------------------------------
         vibrational frequencies (cm⁻¹)
        eigval :        0.00     0.00     0.00     0.00     0.00   600.31
        eigval :      600.31  1424.78  2593.07
        ...
                   -------------------------------------------------
                  |             Thermodynamic Functions             |
                   -------------------------------------------------

        din symmetry found (for desy threshold:  0.10E+00) used in thermo

                  ...................................................
                  :                      SETUP                      :
                  :.................................................:
                  :  # frequencies                           4      :
                  :  # imaginary freq.                       0      :
                  :  linear?                              true      :
                  :  only rotor calc.                    false      :
                  :  symmetry                              din      :
                  :  rotational number                       2      :
                  :  scaling factor                  1.0000000      :
                  :  rotor cutoff                   50.0000000 cm⁻¹ :
                  :  imag. cutoff                  -20.0000000 cm⁻¹ :
                  :.................................................:
        """
        assert os.path.exists(xtb_co2_outfolder)
        xtb_out = XTBOutput(folder=xtb_co2_outfolder)
        assert xtb_out.normal_termination
        assert xtb_out.jobtype == "opt"
        assert xtb_out.num_atoms == 3
        mol = xtb_out.molecule
        assert mol.empirical_formula == "CO2"
        assert xtb_out.multiplicity == 1
        assert np.isclose(xtb_out.energies[-1], -10.3084523)
        assert np.isclose(
            mol.most_abundant_mass, 43.98982923914
        )  # use_weighted_mass=False
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 44.0095457453718
        )  # use_weighted_mass=True
        assert np.isclose(xtb_out.mass, 44.0095457)
        assert np.allclose(
            xtb_out.moments_of_inertia,
            [
                -0.3040259e-14,
                0.4185248e02,
                0.4185248e02,
            ],
        )  # in amu Å^2
        assert np.allclose(
            mol.moments_of_inertia_weighted_mass,
            [4.13590306e-25, 41.8524765, 41.8524765],
        )  # use_weighted_mass=True
        assert np.allclose(
            mol.moments_of_inertia_most_abundant_mass,
            [4.91559911e-25, 41.8407304, 41.8407304],
        )  # use_weighted_mass=False
        assert xtb_out.rotational_symmetry_number == 2
        assert xtb_out.rotational_constants_in_wavenumbers == [
            -0.5544801e16,
            0.4027869,
            0.4027869,
        ]
        assert xtb_out.vibrational_frequencies == [
            600.31,
            600.31,
            1424.78,
            2593.07,
        ]
        assert mol.is_linear
        assert xtb_out.num_vib_frequencies == 4

    def test_thermochemistry_co2_qrrho(self, gaussian_co2_opt_outfile):
        """Values from Goodvibes, as a reference:
                goodvibes -f 100 -c 1.0 -t 298.15
                --qs grimme --bav "conf" co2.log
        Structure E ZPE H T.S
        T.qh-S G(T) qh-G(T)
           ********************************************************************
        o co2 -188.444680 0.011776 -188.429325
        0.021262 0.021262 -188.450587 -188.450588
           ********************************************************************
        """
        assert os.path.exists(gaussian_co2_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_co2_opt_outfile)
        vibrational_frequencies = np.array(g16_output.vibrational_frequencies)
        assert g16_output.normal_termination
        mol = g16_output.molecule
        qrrho_thermochem_co2_1 = Thermochemistry(
            filename=gaussian_co2_opt_outfile,
            temperature=298.15,
            concentration=1.0,
            use_weighted_mass=False,
            h_freq_cutoff=100,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )

        # when arguments are not specified, the quasi-rrho calculation use
        # default cutoff frequency of 100 cm^-1 for entropy
        # and default alpha of 4
        # we got [0.9994528, 0.9994528, 0.99997314, 0.99999733]
        expected_entropy_damping_function = 1 / (
            1 + (100 / vibrational_frequencies) ** 4
        )
        assert np.allclose(
            qrrho_thermochem_co2_1.entropy_damping_function,
            expected_entropy_damping_function,
        )

        # S_R,K = R * (1/2 + ln((8 * pi^3 * u'_K * k_B * T / h^2)^(1/2)))
        # u'_K = u_K * B_av / (u_K + B_av)
        # u_K = h / (8 * pi^2 * v_K)
        # B_av = h / (8 * pi^2 * I)
        expected_i = (
            mol.moments_of_inertia_most_abundant_mass[-1]
            / (6.02214129 * 1e23 * 1000)
            * 1e-10**2
        )
        # we got B_av = 5.673570380737674 * 10^-44 kg m^2
        expected_bav = (
            6.62606957
            * 1e-34
            / (6.62606957 * 1e-34 / (8 * np.pi**2 * expected_i))
        )
        expected_mu = (
            6.62606957
            * 1e-34
            / (8 * np.pi**2 * vibrational_frequencies * 2.99792458 * 1e10)
        )
        expected_mu_prime = (
            expected_mu * expected_bav / (expected_mu + expected_bav)
        )
        # we got S_R,K = [4.13984132, 4.13984132,
        # 1.00676497, -1.39084927] in J mol^-1 K^-1
        expected_free_rotor_entropy = 8.314462145468951 * (
            1 / 2
            + np.log(
                (
                    8
                    * np.pi**3
                    * expected_mu_prime
                    * 1.3806488
                    * 1e-23
                    * 298.15
                    / (6.62606957 * 1e-34) ** 2
                )
                ** (1 / 2)
            )
        )
        assert np.allclose(
            qrrho_thermochem_co2_1.free_rotor_entropy,
            expected_free_rotor_entropy,
        )

        # S^rrho_v,K = R * [(Θ_v,K / T) / (exp(Θ_v,K
        # / T) - 1) - ln(1 - exp(-Θ_v,K / T))]
        # Θ_v,K = h * v_K / k_B
        expected_theta = (
            6.62606957
            * 1e-34
            * vibrational_frequencies
            * 2.99792458
            * 1e10
            / (1.3806488 * 1e-23)
        )
        # we got [1.53092635e+00, 1.53092635e+00,
        # 7.86899024e-02, 7.06622985e-04] in J mol^-1 K^-1
        expected_rrho_entropy = 8.314462145468951 * (
            (expected_theta / 298.15) / (np.exp(expected_theta / 298.15) - 1)
            - np.log(1 - np.exp(-expected_theta / 298.15))
        )
        assert np.allclose(
            qrrho_thermochem_co2_1.rrho_entropy,
            expected_rrho_entropy,
        )

        # S^qrrho_v = Σ(w(v_K) * S^rrho_v,K + (1 - w(v_K)) * S_R,K)
        # we got S^qrrho_v = 3.144125621155244 J mol^-1 K^-1
        expected_qrrho_vibrational_entropy = np.sum(
            expected_entropy_damping_function * expected_rrho_entropy
            + (1 - expected_entropy_damping_function)
            * expected_free_rotor_entropy
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_vibrational_entropy,
            expected_qrrho_vibrational_entropy,
        )

        # q_t = (2 * pi * m * k_B * T / h^2)^(3/2) * (1 / c)
        # we got 468737.7609035391
        expected_translational_partition_function = (
            2
            * np.pi
            * (mol.most_abundant_mass / (6.02214129 * 1e23 * 1000))
            * 1.3806488
            * 1e-23
            * 298.15
            / (6.62606957 * 1e-34) ** 2
        ) ** (3 / 2) * (1 / (1.0 * 6.02214129 * 1e23 * 1000))
        assert np.isclose(
            qrrho_thermochem_co2_1.translational_partition_function,
            expected_translational_partition_function,
        )

        # S_t = R * [ln(q_t) + 1 + 3/2]
        # we got 129.3547287392227 J mol^-1 K^-1
        expected_translational_entropy = 8.314462145468951 * (
            np.log(expected_translational_partition_function) + 1 + 3 / 2
        )
        # S^qrrho_tot = S_t + S_r + S^qrrho_v + S_e
        # we got 129.3547287392227 + 54.73729016622342 +
        # 3.144125621155244 + 0 = 187.23614452660138 J mol^-1 K^-1
        expected_rotational_entropy = 8.314462145468951 * (
            np.log(
                1
                / g16_output.rotational_symmetry_number
                * (
                    298.15
                    / (
                        (6.62606957 * 1e-34) ** 2
                        / (
                            8
                            * np.pi**2
                            * (
                                mol.moments_of_inertia_most_abundant_mass[-1]
                                / (6.02214129 * 1e23 * 1000)
                                * 1e-10**2
                            )
                            * 1.3806488
                            * 1e-23
                        )
                    )
                )
            )
            + 1
        )
        expected_electronic_entropy = 8.314462145468951 * np.log(
            g16_output.multiplicity
        )
        expected_qrrho_total_entropy = (
            expected_translational_entropy
            + expected_rotational_entropy
            + expected_qrrho_vibrational_entropy
            + expected_electronic_entropy
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_total_entropy,
            expected_qrrho_total_entropy,
        )

        # E0 in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.electronic_energy
            / (hartree_to_joules * units._Nav),
            -188.444680,
            atol=1e-6,
        )

        # ZPE in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.011776,
            atol=1e-6,
        )

        # E_tot = E_t + E_r + E_v + E_e
        # we got 3718.4353330073513 + 2478.956888671568 +
        # 31636.50928586775 + 0 = 37833.90150754667 J mol^-1
        expected_translational_internal_energy = (
            3 / 2 * 8.314462145468951 * 298.15
        )
        expected_rotational_internal_energy = 8.314462145468951 * 298.15
        expected_vibrational_internal_energy = 8.314462145468951 * np.sum(
            expected_theta
            * (1 / 2 + 1 / (np.exp(expected_theta / 298.15) - 1))
        )
        expected_electronic_internal_energy = 0
        expected_total_internal_energy = (
            expected_translational_internal_energy
            + expected_rotational_internal_energy
            + expected_vibrational_internal_energy
            + expected_electronic_internal_energy
        )
        # H = E0 + E_tot + k_B * T
        # we got -494721090.06974626 J mol^-1
        expected_enthalpy = g16_output.energies[
            -1
        ] * hartree_to_joules * units._Nav + (
            expected_total_internal_energy + 8.314462145468951 * 298.15
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.enthalpy,
            expected_enthalpy,
        )

        # H in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.enthalpy / (hartree_to_joules * units._Nav),
            -188.429325,
            atol=1e-6,
        )

        # T.S in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.021262,
            atol=1e-6,
        )

        # T * S^qrrho_tot
        # we got 55824.45649060619 J mol^-1
        expected_qrrho_entropy_times_temperature = (
            298.15 * expected_qrrho_total_entropy
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_entropy_times_temperature,
            expected_qrrho_entropy_times_temperature,
        )

        # T.qh-S in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.021262,
            atol=1e-6,
        )

        # G(T) in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.450587,
            atol=1e-6,
        )

        # G^qrrho_qs = H - T * S^qrrho_tot
        # we got -494776914.5262369 J mol^-1
        expected_qrrho_gibbs_free_energy_qs = (
            expected_enthalpy - expected_qrrho_entropy_times_temperature
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_gibbs_free_energy_qs,
            expected_qrrho_gibbs_free_energy_qs,
        )

        # qh-G(T) in Hartree
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_gibbs_free_energy_qs
            / (hartree_to_joules * units._Nav),
            -188.450588,
            atol=1e-6,
        )

        """Values from Goodvibes, as a reference:
                goodvibes -f 100 -c 1.0 -t 298.15 -q --bav "conf" co2.log
           Structure E ZPE H qh-H
           T.S T.qh-S G(T) qh-G(T)
           ********************************************************************
        o co2 -188.444680 0.011776 -188.429325 -188.429327
        0.021262 0.021262 -188.450587 -188.450589
           ********************************************************************
        """
        # quasi-rrho correction is turned for both entropy and enthalpy,
        # with default cutoff frequencies of 100 cm^-1
        expected_enthalpy_damping_function = 1 / (
            1 + (100 / vibrational_frequencies) ** 4
        )
        assert np.allclose(
            qrrho_thermochem_co2_1.enthalpy_damping_function,
            expected_enthalpy_damping_function,
        )

        # E^rrho_v,K = R * Θ_v,K * (1/2 + 1 / (exp(Θ_v,K / T) - 1))
        # we got [4258.62774713, 4258.62774713,
        # 8328.63418484, 14790.61960677] in J mol^-1
        expected_rrho_internal_energy = (
            8.314462145468951
            * expected_theta
            * (1 / 2 + 1 / (np.exp(expected_theta / 298.15) - 1))
        )
        assert np.allclose(
            qrrho_thermochem_co2_1.rrho_internal_energy,
            expected_rrho_internal_energy,
        )

        # E^qrrho_v = Σ(w(v_K) * E^rrho_v,K + (1 - w(v_K)) * 1/2 * R * T)
        # we got 31632.978467909088 J mol^-1
        expected_qrrho_vibrational_internal_energy = np.sum(
            expected_enthalpy_damping_function * expected_rrho_internal_energy
            + (1 - expected_enthalpy_damping_function)
            * 1
            / 2
            * 8.314462145468951
            * 298.15
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_vibrational_internal_energy,
            expected_qrrho_vibrational_internal_energy,
        )

        # E^qrrho_tot = E_t + E_r + E^qrrho_v + E_e
        # we got 3718.4353330073513 + 2478.956888671568 +
        # 31632.978467909088 + 0 = 37830.37068958801 J mol^-1
        expected_qrrho_total_internal_energy = (
            expected_translational_internal_energy
            + expected_rotational_internal_energy
            + expected_qrrho_vibrational_internal_energy
            + expected_electronic_internal_energy
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_total_internal_energy,
            expected_qrrho_total_internal_energy,
        )
        # H^qrrho = E0 + E^qrrho_tot + R * T
        # we got -494721093.60056424 J mol^-1
        expected_qrrho_enthalpy = g16_output.energies[
            -1
        ] * hartree_to_joules * units._Nav + (
            expected_qrrho_total_internal_energy + 8.314462145468951 * 298.15
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_enthalpy,
            expected_qrrho_enthalpy,
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_enthalpy
            / (hartree_to_joules * units._Nav),
            -188.429327,
            atol=1e-6,
        )

        # G^qrrho_qh = H - T * S^qrrho_tot
        # we got -494776914.5262369 J mol^-1
        expected_qrrho_gibbs_free_energy_qh = (
            expected_enthalpy - expected_qrrho_entropy_times_temperature
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_gibbs_free_energy_qh,
            expected_qrrho_gibbs_free_energy_qh,
        )

        # G^qrrho_q = H^qrrho - T * S^qrrho_tot
        # we got -494776918.0570549 J mol^-1
        expected_qrrho_gibbs_free_energy = (
            expected_qrrho_enthalpy - expected_qrrho_entropy_times_temperature
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_gibbs_free_energy,
            expected_qrrho_gibbs_free_energy,
        )
        assert np.isclose(
            qrrho_thermochem_co2_1.qrrho_gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.450589,
            atol=1e-6,
        )

        """Values from Goodvibes, as a reference:
                goodvibes -f 100 -t 298.15 -q --bav "conf" co2.log
        Structure E ZPE H qh-H
        T.S T.qh-S G(T) qh-G(T)
           ********************************************************************
        o co2 -188.444680 0.011776 -188.429325 -188.429327
        0.024281 0.024281 -188.453606 -188.453608
           ********************************************************************
        """
        qrrho_thermochem_co2_1_gas = Thermochemistry(
            filename=gaussian_co2_opt_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            h_freq_cutoff=100,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )
        # In Goodvibes, if no concentration is specified,
        # the default pressure is 1 atmosphere.
        assert np.isclose(
            qrrho_thermochem_co2_1_gas.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.024281,
            atol=1e-6,
        )

        # S^qrrho_tot = S_t + S_r + S^qrrho_v + S_e
        # we got 155.93822974452405 + 54.73729016622342 +
        # 3.144125621155244 + 0 = 213.81964553190272 J mol^-1 K^-1
        expected_translational_entropy = 8.314462145468951 * (
            np.log(
                (
                    (
                        2
                        * np.pi
                        * (mol.most_abundant_mass / (6.0221408 * 1e23 * 1000))
                        * 1.380649
                        * 1e-23
                        * 298.15
                        / (6.62606957 * 1e-34) ** 2
                    )
                )
                ** (3 / 2)
                * (1.380649 * 1e-23 * 298.15 / 101325)
            )
            + 1
            + 3 / 2
        )
        expected_qrrho_total_entropy = (
            expected_translational_entropy
            + expected_rotational_entropy
            + expected_qrrho_vibrational_entropy
            + expected_electronic_entropy
        )
        assert np.isclose(
            qrrho_thermochem_co2_1_gas.qrrho_total_entropy,
            expected_qrrho_total_entropy,
        )

        # T * S^qrrho_tot
        # we got 63750.32731533679 J mol^-1
        expected_qrrho_entropy_times_temperature = (
            298.15 * expected_qrrho_total_entropy
        )
        assert np.isclose(
            qrrho_thermochem_co2_1_gas.qrrho_entropy_times_temperature,
            expected_qrrho_entropy_times_temperature,
        )

        assert np.isclose(
            qrrho_thermochem_co2_1_gas.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.024281,
            atol=1e-5,
        )
        assert np.isclose(
            qrrho_thermochem_co2_1_gas.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.453606,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_1_gas.qrrho_gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.453608,
            atol=1e-6,
        )

        """Values from Goodvibes, as a reference:
                goodvibes -f 100 -c 0.5 -t 598.15
                --qs grimme --bav "conf" co2.log
        Structure E ZPE H T.S
        T.qh-S G(T) qh-G(T)
           ********************************************************************
        o co2 -188.444680 0.011776 -188.424452
        0.049327 0.049327 -188.473778 -188.473779
           ********************************************************************
        """
        qrrho_thermochem_co2_2 = Thermochemistry(
            filename=gaussian_co2_opt_outfile,
            temperature=598.15,
            concentration=0.5,
            use_weighted_mass=False,
            h_freq_cutoff=100,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.electronic_energy
            / (hartree_to_joules * units._Nav),
            -188.444680,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.011776,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.enthalpy / (hartree_to_joules * units._Nav),
            -188.424452,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.049327,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.049327,
            atol=1e-5,
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.473778,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_2.qrrho_gibbs_free_energy_qs
            / (hartree_to_joules * units._Nav),
            -188.473779,
            atol=1e-6,
        )

        """Values from Goodvibes, as a reference:
                goodvibes -f 1000 -c 1.0 -t 298.15 -q --bav "conf" co2.log
        Structure E ZPE H qh-H
        T.S T.qh-S G(T) qh-G(T)
           ********************************************************************
        o co2 -188.444680 0.011776 -188.429325 -188.431976
        0.021262 0.021781 -188.450587 -188.453757
           ********************************************************************
        """
        qrrho_thermochem_co2_3 = Thermochemistry(
            filename=gaussian_co2_opt_outfile,
            temperature=298.15,
            concentration=1.0,
            s_freq_cutoff=1000,
            entropy_method="grimme",
            h_freq_cutoff=1000,
        )
        # the cutoff frequency for both entropy
        # and enthalpy is specified as 1000 cm^-1
        # we got [0.15444091, 0.15444091, 0.78825007, 0.97395018]
        expected_damping_function = 1 / (
            1 + (1000 / vibrational_frequencies) ** 4
        )
        assert np.allclose(
            qrrho_thermochem_co2_3.entropy_damping_function,
            expected_damping_function,
        )
        assert np.allclose(
            qrrho_thermochem_co2_3.enthalpy_damping_function,
            expected_damping_function,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.electronic_energy
            / (hartree_to_joules * units._Nav),
            -188.444680,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.011776,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.enthalpy / (hartree_to_joules * units._Nav),
            -188.429325,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.qrrho_enthalpy
            / (hartree_to_joules * units._Nav),
            -188.431976,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.021262,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.021781,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.450587,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_co2_3.qrrho_gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -188.453757,
            atol=1e-6,
        )


class TestThermochemistryKOH:
    """KOH is a quasi-linear triatomic molecule whose Gaussian output
    prints '****...' instead of a numeric value for the rotational constant
    and temperature along the molecular axis (because the moment of inertia
    for that axis is zero, making the rotational constant effectively
    infinite). This class verifies that parsing and thermochemistry
    calculations work correctly in that situation."""

    def test_koh_parsing_does_not_raise(
        self, gaussian_koh_quasi_linear_outfile, orca_koh_quasi_linear_output
    ):
        """Ensure KOH outputs from Gaussian and ORCA can be parsed successfully."""
        assert os.path.exists(gaussian_koh_quasi_linear_outfile)
        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        assert g16_output.normal_termination

        # This previously raised:
        # ValueError: could not convert string to float: '************'
        mol = g16_output.molecule
        assert mol is not None

        assert os.path.exists(orca_koh_quasi_linear_output)
        orca_out = ORCAOutput(filename=orca_koh_quasi_linear_output)
        assert orca_out.normal_termination
        mol = orca_out.molecule
        assert mol is not None

    def test_koh_molecule_is_quasi_linear(
        self, gaussian_koh_quasi_linear_outfile, orca_koh_quasi_linear_output
    ):
        """KOH is bent by 0.01 to 0.2 degrees in these outputs."""
        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        mol_gaussian = g16_output.molecule
        assert mol_gaussian.is_quasi_linear
        assert not mol_gaussian.is_monoatomic

        orca_out = ORCAOutput(filename=orca_koh_quasi_linear_output)
        mol_orca = orca_out.molecule
        assert mol_orca.is_quasi_linear
        assert not mol_orca.is_monoatomic

    def test_koh_rotational_constants_skip_overflow(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """Rotational constants in Hz must only return one unique finite value;
        '****...' tokens must be skipped and the two degenerate B = C values
        for a linear molecule collapsed to a single entry."""
        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        rot_consts = g16_output.rotational_constants_in_Hz
        assert rot_consts is not None
        # '****' for the molecular-axis constant is skipped; the two degenerate
        # perpendicular constants are collapsed to one unique value.
        assert len(rot_consts) == 1
        assert all(np.isfinite(c) for c in rot_consts)
        assert np.allclose(rot_consts, [8.30647e9], rtol=1e-4)

    def test_koh_rotational_temperatures_skip_overflow(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """Rotational temperatures must return one unique finite value;
        '****...' tokens must be skipped and the two degenerate B = C
        temperatures for a linear molecule collapsed to a single entry."""
        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        rot_temps = g16_output.rotational_temperatures
        assert rot_temps is not None
        # '****' for the molecular-axis temperature is skipped; the two
        # degenerate perpendicular temperatures are collapsed to one.
        assert len(rot_temps) == 1
        assert all(np.isfinite(t) for t in rot_temps)
        assert np.allclose(rot_temps, [0.39865], atol=1e-4)

    def test_koh_all_rotational_constants_uses_inf(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """Per-step rotational constants must handle '****...' overflow tokens.
        Linear/quasi-linear geometries should be collapsed to a single perpendicular
        constant (degenerate B = C) without raising parsing errors."""

        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        all_rot_consts = g16_output.all_rotational_constants(mode="gaussian")
        all_rot_consts_with_status = g16_output.all_rotational_constants(
            mode="gaussian",
            return_status=True,
        )
        assert len(all_rot_consts) == 17
        for step_consts in all_rot_consts[:-1]:
            assert len(step_consts) == 3
        assert np.isinf(all_rot_consts[-1][0])
        assert np.allclose(
            all_rot_consts[-1][1:], [8.30647 * 1e9, 8.30647 * 1e9], rtol=1e-4
        )
        assert all_rot_consts_with_status[-1][1] == "gaussian_overflow"

    def test_koh_all_rotational_constants_physical_cleanup(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """Physical mode must collapse the effectively linear final steps to a
        single perpendicular rotational constant."""
        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        all_rot_consts = g16_output.all_rotational_constants(mode="physical")
        all_rot_consts_with_status = g16_output.all_rotational_constants(
            mode="physical",
            return_status=True,
        )
        assert len(all_rot_consts) == 17
        for step_consts in all_rot_consts[:12]:
            assert len(step_consts) == 3
        for step_consts in all_rot_consts[12:]:
            assert len(step_consts) == 1
        assert all_rot_consts_with_status[12][1] == "quasi_linear"
        assert all_rot_consts_with_status[-1][1] == "linear"

    def test_koh_molecule_rotational_temperatures_linear(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """The Molecule.rotational_temperatures property must not raise
        ZeroDivisionError for a linear molecule and must return the finite
         perpendicular-axis rotational temperature."""
        g16_output = Gaussian16Output(
            filename=gaussian_koh_quasi_linear_outfile
        )
        mol = g16_output.molecule
        assert mol.is_quasi_linear
        # Must not raise ZeroDivisionError
        rot_temps = mol.rotational_temperatures
        assert len(rot_temps) == 1
        assert np.isclose(rot_temps[0], 0.39865, atol=1e-3)
        rot_consts = mol.rotational_constants
        assert len(rot_consts) == 1
        assert np.isclose(rot_consts[0], 8.30647 * 1e9, rtol=1e-4)

    def test_koh_thermochemistry_runs_without_error(
        self, gaussian_koh_quasi_linear_outfile, orca_koh_quasi_linear_output
    ):
        """Running the full thermochemistry calculation for KOH must succeed."""
        thermochem_gaussian = Thermochemistry(
            filename=gaussian_koh_quasi_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
        )
        # Basic sanity checks on the computed quantities
        assert thermochem_gaussian.molecule.is_quasi_linear
        assert thermochem_gaussian.rotational_symmetry_number == 1
        # Rotational partition function for a linear molecule
        assert np.isfinite(thermochem_gaussian.rotational_partition_function)
        assert thermochem_gaussian.rotational_partition_function > 0
        # Enthalpy, entropy and Gibbs free energy must all be finite
        assert np.isfinite(thermochem_gaussian.enthalpy)
        assert np.isfinite(thermochem_gaussian.total_entropy)
        assert np.isfinite(thermochem_gaussian.gibbs_free_energy)

        thermochem_orca = Thermochemistry(
            filename=orca_koh_quasi_linear_output,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
        )
        assert thermochem_orca.molecule.is_quasi_linear
        assert thermochem_orca.rotational_symmetry_number == 1
        assert np.isfinite(thermochem_orca.rotational_partition_function)
        assert thermochem_orca.rotational_partition_function > 0
        assert np.isfinite(thermochem_orca.enthalpy)
        assert np.isfinite(thermochem_orca.total_entropy)
        assert np.isfinite(thermochem_orca.gibbs_free_energy)

    def test_koh_physical_mode_pads_degenerate_bending_frequency(
        self, gaussian_koh_quasi_linear_outfile, orca_koh_quasi_linear_output
    ):
        """In physical mode, quasi-linear KOH has only 3N-6 = 3 frequencies
        from Gaussian/ORCA, but linear treatment requires 3N-5 = 4. The
        cleaned_frequencies property must duplicate the lowest positive
        frequency to supply the missing degenerate bending mode.
        """
        # KOH.log raw frequencies: [396.9613, 501.2227, 3851.9955]
        # After padding:           [396.9613, 501.2227, 3851.9955, 396.9613]
        thermochem_gaussian = Thermochemistry(
            filename=gaussian_koh_quasi_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="physical",
        )
        raw_gaussian = thermochem_gaussian.vibrational_frequencies
        assert len(raw_gaussian) == 3
        cleaned_gaussian = thermochem_gaussian.cleaned_frequencies
        assert len(cleaned_gaussian) == 4
        assert np.allclose(
            cleaned_gaussian,
            [396.9613, 501.2227, 3851.9955, 396.9613],
            rtol=1e-4,
        )

        # KOH_quasi_linear.out raw frequencies: [394.53, 501.16, 3846.03]
        # After padding:           [394.53, 501.16, 3846.03, 394.53]
        thermochem_orca = Thermochemistry(
            filename=orca_koh_quasi_linear_output,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="physical",
        )
        raw_orca = thermochem_orca.vibrational_frequencies
        assert len(raw_orca) == 3
        cleaned_orca = thermochem_orca.cleaned_frequencies
        assert len(cleaned_orca) == 4
        assert np.allclose(
            cleaned_orca,
            [394.53, 501.16, 3846.03, 394.53],
            rtol=1e-4,
        )

    def test_gaussian_mode_does_not_pad_frequencies(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """In gaussian mode the quasi-linear KOH must retain the original
        3N-6 = 3 frequencies without any padding, because the correction
        only applies in physical mode."""
        thermochem = Thermochemistry(
            filename=gaussian_koh_quasi_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="gaussian",
        )
        assert len(thermochem.cleaned_frequencies) == 3
        assert thermochem.cleaned_frequencies == list(
            thermochem.vibrational_frequencies
        )

    def test_koh_thermochemistry_matches_log(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """Thermochemistry values calculated from the molecular structure must
        match the reference values recorded in the KOH log file.

        Log-file reference (thermochemistry section of KOH.log):
                             E (Thermal)             CV                S
                              KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
         Total                    8.904              8.686             42.597
         Electronic               0.000              0.000              0.000
         Translational            0.889              2.981             37.988
         Rotational               0.889              2.981              2.981
         Vibrational              7.127              2.724              1.629
         Vibration     1          0.763              1.477              0.974
         Vibration     2          0.857              1.247              0.655
                               Q            Log10(Q)             Ln(Q)
         Total Bot       0.223020D+03          2.348344          5.407262
         Total V=0       0.211826D+08          7.325979         16.868689
         Vib (Bot)       0.135532D-04         -4.867957        -11.208886
         Vib (Bot)    1  0.449998D+00         -0.346790         -0.798513
         Vib (Bot)    2  0.327548D+00         -0.484725         -1.116121
         Vib (V=0)       0.128729D+01          0.109677          0.252541
         Vib (V=0)    1  0.117268D+01          0.069179          0.159291
         Vib (V=0)    2  0.109774D+01          0.040498          0.093249
         Electronic      0.100000D+01          0.000000          0.000000
         Translational   0.164568D+08          7.216345         16.616250
         Rotational      0.999899D+00         -0.000044         -0.000101
        """
        from chemsmart.utils.constants import cal_to_joules

        thermochem = Thermochemistry(
            filename=gaussian_koh_quasi_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="gaussian",
        )

        # Rotational partition function matches log
        # (q_r = 298.15/0.39865=747.89915966)
        # this is different from Gaussian output file which treats molecule
        # as non-linear rotor with a huge/overflowed first rotational constant.
        assert np.isclose(
            thermochem.rotational_partition_function, 0.999899, rtol=1e-2
        )
        # Wider tolerance (~3e-3) for rotational entropy because the overflow
        # fallback replaces Gaussian's internal rotational constants with geometry-derived
        # ones; the near-zero axial moment of inertia of this quasi-linear
        # molecule amplifies tiny geometry differences.
        assert np.isclose(
            thermochem.rotational_entropy / cal_to_joules,
            2.981,
            atol=0.01,
        )
        # Rotational internal energy matches log (0.889 kcal/mol)
        assert np.isclose(
            thermochem.rotational_internal_energy / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        # Rotational heat capacity matches log (2.981 cal/mol/K)
        assert np.isclose(
            thermochem.rotational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        # Translational entropy matches log (37.988 cal/mol/K)
        assert np.isclose(
            thermochem.translational_entropy / cal_to_joules,
            37.988,
            atol=1e-3,
        )
        # Vibrational entropy matches log (1.629 cal/mol/K)
        assert np.isclose(
            thermochem.vibrational_entropy / cal_to_joules,
            1.629,
            atol=1e-3,
        )
        # Vibrational internal energy matches log (7.127 kcal/mol)
        assert np.isclose(
            thermochem.vibrational_internal_energy / (cal_to_joules * 1000),
            7.127,
            atol=1e-3,
        )
        # Vibrational heat capacity matches log (2.724 cal/mol/K)
        assert np.isclose(
            thermochem.vibrational_heat_capacity / cal_to_joules,
            2.724,
            atol=1e-3,
        )
        # Total entropy matches log (42.597 cal/mol/K);
        # dominated by the rotational constant overflow fallback error.
        assert np.isclose(
            thermochem.total_entropy / cal_to_joules,
            42.597,
            atol=0.02,
        )
        # Total internal energy matches log (8.904 kcal/mol)
        assert np.isclose(
            thermochem.total_internal_energy / (cal_to_joules * 1000),
            8.904,
            atol=1e-3,
        )
        # Total heat capacity matches log (8.686 cal/mol/K)
        assert np.isclose(
            thermochem.total_heat_capacity / cal_to_joules,
            8.686,
            atol=1e-3,
        )

    def test_koh_physical_rotational_thermochemistry(
        self, gaussian_koh_quasi_linear_outfile
    ):
        """Physical mode must treat KOH as a linear rotor."""
        thermochem = Thermochemistry(
            filename=gaussian_koh_quasi_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="physical",
        )
        assert thermochem.is_linear_rotor
        mol = thermochem.molecule

        # q_r = 1 / σ_r * (T / Θ_r)   [linear rotor]
        # Θ_r = h^2 / (8 * pi^2 * I * k_B)
        # I is the perpendicular moment of inertia in kg m^2
        expected_i = (
            mol.moments_of_inertia_most_abundant_mass[-1]
            / (6.02214129 * 1e23 * 1000)
            * 1e-10**2
        )
        expected_theta = (6.62606957 * 1e-34) ** 2 / (
            8 * np.pi**2 * expected_i * 1.3806488 * 1e-23
        )
        expected_rotational_partition_function = (
            1
            / thermochem.rotational_symmetry_number
            * (298.15 / expected_theta)
        )
        assert np.isclose(
            thermochem.rotational_partition_function,
            expected_rotational_partition_function,
            rtol=1e-3,
        )

        # S_r = R * (ln(q_r) + 1)   [linear rotor]
        expected_rotational_entropy = 8.314462145468951 * (
            np.log(expected_rotational_partition_function) + 1
        )
        assert np.isclose(
            thermochem.rotational_entropy,
            expected_rotational_entropy,
            rtol=1e-3,
        )

        # E_r = R * T   [linear rotor]
        expected_rotational_internal_energy = 8.314462145468951 * 298.15
        assert np.isclose(
            thermochem.rotational_internal_energy,
            expected_rotational_internal_energy,
        )

        # C_r = R   [linear rotor]
        expected_rotational_heat_capacity = 8.314462145468951
        assert np.isclose(
            thermochem.rotational_heat_capacity,
            expected_rotational_heat_capacity,
        )


class TestThermochemistryKOHLinear:
    """
    KOH_linear.log is generated by re-optimizing the structure from KOH.log,
    using the optimized geometry in KOH.log as the initial guess. This step
    is necessary because the equilibrium structure in KOH.log is quasi-linear.

    During re-optimization, a linear (C∞v) constraint is automatically applied
    so that Gaussian treats the system as a true linear rotor, yielding 3N-5 = 4
    vibrational frequencies, including the doubly degenerate bending mode.

    This test compares thermochemical results from KOH_linear.log with those
    obtained from the quasi-linear treatment of KOH.log using
    rotational_mode="physical". The goal is to verify that the quasi-linear
    frequency correction (degenerate mode restoration) produces results
    consistent with a properly constrained linear calculation.
    """

    def test_orca_koh_does_not_depend_on_orientation(
        self,
        orca_koh_linear_on_axis_output,
        orca_koh_linear_off_axis_output,
        orca_koh_quasi_linear_output,
    ):
        """ORCA treats only the first as linear, but the free energies agree.

        ORCA prints G = -675.53336284 Eh for it.
        """
        corrections = []
        for filename in (
            orca_koh_linear_on_axis_output,
            orca_koh_linear_off_axis_output,
            orca_koh_quasi_linear_output,
        ):
            thermochem = Thermochemistry(
                filename=filename,
                temperature=298.15,
                pressure=1.0,
                use_weighted_mass=False,
            )
            assert thermochem.is_linear_rotor
            assert len(thermochem.cleaned_frequencies) == 4
            results = thermochem.compute_thermochemistry()
            electronic_energy, gibbs_free_energy = results[1], results[7]
            corrections.append(gibbs_free_energy - electronic_energy)
            if filename == orca_koh_linear_on_axis_output:
                assert gibbs_free_energy == pytest.approx(
                    -675.53336284, abs=1e-5
                )
        assert corrections == pytest.approx([corrections[0]] * 3, abs=1e-5)

    def test_koh_linear_is_truly_linear(self, gaussian_koh_linear_outfile):
        """KOH_linear must be identified as linear with 4 vibrational
        frequencies (3N-5)."""
        g16 = Gaussian16Output(filename=gaussian_koh_linear_outfile)
        assert g16.normal_termination
        mol = g16.molecule
        assert mol.is_linear
        assert mol.num_atoms == 3
        assert g16.rotational_symmetry_number == 1
        assert len(g16.vibrational_frequencies) == 4
        assert g16.vibrational_frequencies == [
            396.3310,
            396.3310,
            501.2090,
            3851.7496,
        ]

    def test_koh_linear_thermochemistry_matches_log(
        self, gaussian_koh_linear_outfile
    ):
        """Thermochemistry values must match the KOH_linear.log reference.

        Log-file reference (thermochemistry section of KOH_linear.log):
                             E (Thermal)             CV                S
                              KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
         Total                    9.370              9.171             55.733
         Electronic               0.000              0.000              0.000
         Translational            0.889              2.981             37.988
         Rotational               0.592              1.987             15.137
         Vibrational              7.889              4.203              2.608
         Vibration     1          0.763              1.478              0.976
         Vibration     2          0.763              1.478              0.976
         Vibration     3          0.857              1.247              0.655
                               Q            Log10(Q)             Ln(Q)
         Total Bot       0.754218D+05          4.877497         11.230851
         Total V=0       0.185998D+11         10.269507         23.646415
         Vib (Bot)       0.612781D-05         -5.212694        -12.002672
         Vib (Bot)    1  0.450920D+00         -0.345901         -0.796466
         Vib (Bot)    2  0.450920D+00         -0.345901         -0.796466
         Vib (Bot)    3  0.327561D+00         -0.484708         -1.116082
         Vib (V=0)       0.151118D+01          0.179316          0.412891
         Vib (V=0)    1  0.117330D+01          0.069408          0.159818
         Vib (V=0)    2  0.117330D+01          0.069408          0.159818
         Vib (V=0)    3  0.109774D+01          0.040500          0.093256
         Electronic      0.100000D+01          0.000000          0.000000
         Translational   0.164568D+08          7.216345         16.616250
         Rotational      0.747904D+03          2.873846          6.617274
        """
        thermochem = Thermochemistry(
            filename=gaussian_koh_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
        )
        assert thermochem.is_linear_rotor
        assert np.isclose(
            thermochem.rotational_partition_function, 0.747904e03
        )
        assert np.isclose(
            thermochem.rotational_entropy / cal_to_joules,
            15.137,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.rotational_internal_energy / (cal_to_joules * 1000),
            0.592,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.rotational_heat_capacity / cal_to_joules,
            1.987,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.translational_entropy / cal_to_joules,
            37.988,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.vibrational_entropy / cal_to_joules,
            2.608,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.vibrational_internal_energy / (cal_to_joules * 1000),
            7.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.vibrational_heat_capacity / cal_to_joules,
            4.203,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.total_entropy / cal_to_joules,
            55.733,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.total_internal_energy / (cal_to_joules * 1000),
            9.370,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem.total_heat_capacity / cal_to_joules,
            9.171,
            atol=1e-3,
        )

    def test_quasi_linear_koh_physical_matches_true_linear_koh(
        self,
        gaussian_koh_quasi_linear_outfile,
        gaussian_koh_linear_outfile,
    ):
        """Core validation: quasi-linear KOH.log processed with
        rotational_mode="physical" must yield thermochemistry close to
        KOH_linear.log which Gaussian treats as truly linear.

        The two calculations start from slightly different optimised
        geometries (bent vs forced-linear), so their vibrational frequencies
        differ by ~0.6 cm^-1 in the bending mode. Nevertheless, the
        resulting thermodynamic quantities should agree within tight
        tolerances, demonstrating that the quasi-linear frequency padding
        works correctly.
        """
        quasi = Thermochemistry(
            filename=gaussian_koh_quasi_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="physical",
        )
        linear = Thermochemistry(
            filename=gaussian_koh_linear_outfile,
            temperature=298.15,
            pressure=1.0,
            use_weighted_mass=False,
            rotational_mode="physical",
        )

        assert quasi.is_linear_rotor
        assert linear.is_linear_rotor
        assert len(quasi.cleaned_frequencies) == len(
            linear.cleaned_frequencies
        )

        # Rotational thermochemistry must match (both are linear rotors
        # with nearly identical rotational constants)
        assert np.isclose(
            quasi.rotational_partition_function,
            linear.rotational_partition_function,
            rtol=1e-3,
        )
        assert np.isclose(
            quasi.rotational_entropy,
            linear.rotational_entropy,
            atol=1e-3,
        )

        # Vibrational thermochemistry must be close (small frequency
        # difference from slightly different geometries)
        assert np.isclose(
            quasi.vibrational_entropy,
            linear.vibrational_entropy,
            rtol=0.01,
        )
        assert np.isclose(
            quasi.vibrational_internal_energy,
            linear.vibrational_internal_energy,
            rtol=1e-3,
        )
        assert np.isclose(
            quasi.vibrational_heat_capacity,
            linear.vibrational_heat_capacity,
            rtol=1e-3,
        )

        # Total entropy and internal energy must converge
        assert np.isclose(
            quasi.total_entropy,
            linear.total_entropy,
            rtol=1e-3,
        )
        assert np.isclose(
            quasi.total_internal_energy,
            linear.total_internal_energy,
            rtol=1e-3,
        )


class TestThermochemistryHe:
    """He is used as an example to test the
    thermochemical properties of monoatomic molecules."""

    def test_thermochemistry_he_gaussian_output(self, gaussian_he_opt_outfile):
        """Values from Gaussian output
        Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.
        Atom     1 has atomic number  2 and mass   4.00260
        Molecular mass:     4.00260 amu
        """
        assert os.path.exists(gaussian_he_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_he_opt_outfile)
        assert g16_output.normal_termination
        assert g16_output.jobtype == "opt"
        assert g16_output.freq
        assert g16_output.num_atoms == 1
        mol = g16_output.molecule
        assert mol.empirical_formula == "He"
        assert g16_output.multiplicity == 1
        assert np.isclose(g16_output.energies[-1], -2.91512971456)
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 4.002601932120929
        )  # use_weighted_mass=True
        assert np.isclose(
            mol.most_abundant_mass, 4.00260325413
        )  # use_weighted_mass=False
        assert np.isclose(g16_output.mass, 4.00260)
        assert g16_output.vibrational_frequencies == []
        assert mol.is_monoatomic

        thermochem2 = Thermochemistry(
            filename=gaussian_he_opt_outfile,
            temperature=298.15,
            pressure=1,
            use_weighted_mass=False,
        )
        """Values from Gaussian output
                            E (Thermal)             CV                S
                             KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
        Total                    0.889              2.981             30.125
        Electronic               0.000              0.000              0.000
        Translational            0.889              2.981             30.125
        Rotational               0.000              0.000              0.000
        Vibrational              0.000              0.000              0.000
                              Q            Log10(Q)             Ln(Q)
        Total Bot       0.314751D+06          5.497968         12.659538
        Total V=0       0.314751D+06          5.497968         12.659538
        Vib (Bot)       0.100000D+01          0.000000          0.000000
        Vib (V=0)       0.100000D+01          0.000000          0.000000
        Electronic      0.100000D+01          0.000000          0.000000
        Translational   0.314751D+06          5.497968         12.659538
        Rotational 0.100000D+01
        0.000000 0.000000
        """
        assert np.isclose(
            thermochem2.translational_partition_function, 0.314751e06
        )
        assert np.isclose(
            thermochem2.translational_entropy / cal_to_joules,
            30.125,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.translational_internal_energy / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.translational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.electronic_partition_function, 0.100000e01
        )
        assert np.isclose(
            thermochem2.electronic_entropy / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.electronic_internal_energy / (cal_to_joules * 1000),
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.electronic_heat_capacity / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.rotational_partition_function, 0.100000e01
        )
        assert np.isclose(
            thermochem2.rotational_entropy / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.rotational_internal_energy / (cal_to_joules * 1000),
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.rotational_heat_capacity / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.vibrational_partition_function_bot, 0.100000e01
        )
        assert np.isclose(
            thermochem2.vibrational_partition_function_v0, 0.100000e01
        )
        assert np.isclose(
            thermochem2.vibrational_entropy / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.vibrational_internal_energy / (cal_to_joules * 1000),
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.vibrational_heat_capacity / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(thermochem2.total_partition_function, 0.314751e06)
        assert np.isclose(
            thermochem2.total_entropy / cal_to_joules,
            30.125,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.total_internal_energy / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.total_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem2.enthalpy / (hartree_to_joules * units._Nav),
            -2.912769,
            atol=1e-6,
        )
        assert np.isclose(
            thermochem2.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.014313,
            atol=1e-6,
        )

        assert np.isclose(
            thermochem2.gibbs_free_energy / (hartree_to_joules * units._Nav),
            -2.927083,
            atol=1e-6,
        )

    def test_thermochemistry_he_orca_output(self, orca_he_output_freq):
        """Values from ORCA output
        --------------------------
        THERMOCHEMISTRY AT 298.15K
        --------------------------

        Temperature         ...   298.15 K
        Pressure            ...     1.00 atm
        Total Mass          ...     4.00 AMU
        ...
        Point Group:  Kh, Symmetry Number:   1
        Rotational constants in cm-1:     0.000000     0.000000     0.000000
        """
        assert os.path.exists(orca_he_output_freq)
        orca_out = ORCAOutput(filename=orca_he_output_freq)
        assert orca_out.normal_termination
        #        assert orca_out.jobtype == "opt"
        assert orca_out.num_atoms == 1
        mol = orca_out.molecule
        assert mol.empirical_formula == "He"
        assert orca_out.multiplicity == 1
        assert np.isclose(orca_out.energies[-1], -2.899160731389)
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 4.002602
        )  # use_weighted_mass=True
        assert np.isclose(orca_out.mass, 4.0)
        assert orca_out.rotational_symmetry_number == 1
        assert orca_out.rotational_constants_in_wavenumbers == [
            0,
            0,
            0,
        ]
        assert orca_out.vibrational_frequencies == []
        assert mol.is_monoatomic
        assert orca_out.num_vibration_modes == 0

    def test_thermochemistry_he_xtb_output(self, xtb_he_outfolder):
        """Values from xtb output
                   -------------------------------------------------
                  |               Frequency Printout                |
                   -------------------------------------------------
         vibrational frequencies (cm⁻¹)
        eigval :        0.50     0.50     0.50
        ...
                   -------------------------------------------------
                  |             Thermodynamic Functions             |
                   -------------------------------------------------

        Kh  symmetry found (for desy threshold:  0.10E+00) used in thermo

                  ...................................................
                  :                      SETUP                      :
                  :.................................................:
                  :  # frequencies                           0      :
                  :  # imaginary freq.                       0      :
                  :  linear?                              true      :
                  :  only rotor calc.                     true      :
                  :  symmetry                               Kh      :
                  :  rotational number                       1      :
                  :  scaling factor                  1.0000000      :
                  :  rotor cutoff                   50.0000000 cm⁻¹ :
                  :  imag. cutoff                  -20.0000000 cm⁻¹ :
                  :.................................................:
        """
        assert os.path.exists(xtb_he_outfolder)
        xtb_out = XTBOutput(folder=xtb_he_outfolder)
        assert xtb_out.normal_termination
        assert xtb_out.jobtype == "hess"
        assert xtb_out.num_atoms == 1
        mol = xtb_out.molecule
        assert mol.empirical_formula == "He"
        assert xtb_out.multiplicity == 1
        assert np.isclose(xtb_out.energies[-1], -1.743126632946)
        assert xtb_out.rotational_symmetry_number == 1
        assert xtb_out.vibrational_frequencies == []
        assert mol.is_monoatomic
        assert xtb_out.num_vib_frequencies == 0

    def test_thermochemistry_he_qrrho(self, gaussian_he_opt_outfile):
        """Values from Goodvibes, as a reference:
                goodvibes -f 1000 -c 0.5 -t 598.15 -q --bav "conf" he.log
        Structure E ZPE H qh-H
        T.S T.qh-S G(T) qh-G(T)
           ********************************************************************
        o He -2.915130 0.000000 -2.910394 -2.910394
        0.025951 0.025951 -2.936345 -2.936345
           ********************************************************************
        """
        assert os.path.exists(gaussian_he_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_he_opt_outfile)
        assert g16_output.normal_termination
        qrrho_thermochem_he = Thermochemistry(
            filename=gaussian_he_opt_outfile,
            temperature=598.15,
            concentration=0.5,
            use_weighted_mass=False,
            s_freq_cutoff=1000,
            entropy_method="grimme",
            h_freq_cutoff=1000,
        )
        assert np.isclose(
            qrrho_thermochem_he.electronic_energy
            / (hartree_to_joules * units._Nav),
            -2.915130,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.000000,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.enthalpy / (hartree_to_joules * units._Nav),
            -2.910394,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.qrrho_enthalpy
            / (hartree_to_joules * units._Nav),
            -2.910394,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.025951,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.025951,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -2.936345,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_he.qrrho_gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -2.936345,
            atol=1e-6,
        )


class TestThermochemistryH2O:
    """Water is used as an example to test the thermochemical
    properties of non-linear polyatomic molecules."""

    def test_thermochemistry_water_gaussian_output(
        self, gaussian_mp2_outputfile
    ):
        """Values from Gaussian output
        Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.
        Atom     1 has atomic number  8 and mass  15.99491
        Atom     2 has atomic number  1 and mass   1.00783
        Atom     3 has atomic number  1 and mass   1.00783
        Molecular mass:    18.01056 amu.
        Principal axes and moments of inertia in atomic units:
                                  1         2         3
            Eigenvalues --     2.23367   4.13757   6.37124
                  X           -0.00000   0.00000   1.00000
                  Y            1.00000   0.00000   0.00000
                  Z           -0.00000   1.00000   0.00000
        This molecule is an asymmetric top.
        Rotational symmetry number  2.
        Rotational temperatures (Kelvin)     38.77653    20.93353    13.59452
        Rotational constants (GHZ):         807.97175   436.18400   283.26385
        """
        assert os.path.exists(gaussian_mp2_outputfile)
        g16_output = Gaussian16Output(filename=gaussian_mp2_outputfile)
        assert g16_output.normal_termination
        assert g16_output.jobtype == "opt"
        assert g16_output.freq
        assert g16_output.num_atoms == 3
        mol = g16_output.molecule
        assert mol.empirical_formula == "H2O"
        assert g16_output.multiplicity == 1
        assert np.isclose(g16_output.energies[-1], -76.328992324258)
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 18.015286432429832
        )  # use_weighted_mass=True
        assert np.isclose(
            mol.most_abundant_mass, 18.010564684029998
        )  # use_weighted_mass=False
        assert np.isclose(g16_output.mass, 18.01056)
        assert np.allclose(
            g16_output.moments_of_inertia, [0.62549131, 1.15863761, 1.78412891]
        )  # in amu Å^2
        assert np.allclose(
            mol.moments_of_inertia_weighted_mass,
            [0.6255744, 1.15876948, 1.78434388],
        )  # use_weighted_mass=True
        assert np.allclose(
            mol.moments_of_inertia_most_abundant_mass,
            [0.62549096, 1.15863644, 1.7841274],
        )  # use_weighted_mass=False
        assert g16_output.rotational_symmetry_number == 2
        assert g16_output.rotational_temperatures == [
            38.77653,
            20.93353,
            13.59452,
        ]
        assert g16_output.rotational_constants_in_Hz == [
            807.97175 * 1e9,
            436.18400 * 1e9,
            283.26385 * 1e9,
        ]
        assert g16_output.vibrational_frequencies == [
            1628.3334,
            3821.7812,
            3947.6507,
        ]
        assert not mol.is_monoatomic
        assert not mol.is_linear
        assert (
            g16_output.num_vib_frequencies == 3
        )  # vDOF = 3 * num_atoms - 6 since H2O is a non-linear molecule

        thermochem3 = Thermochemistry(
            filename=gaussian_mp2_outputfile,
            temperature=298.15,
            pressure=1,
            use_weighted_mass=False,
        )
        """Values from Gaussian output
                            E (Thermal)             CV                S
                             KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
        Total                   15.214              6.009             45.090
        Electronic               0.000              0.000              0.000
        Translational            0.889              2.981             34.608
        Rotational               0.889              2.981             10.475
        Vibrational             13.437              0.047              0.007
                              Q            Log10(Q)             Ln(Q)
        Total Bot       0.185336D-01         -1.732040         -3.988170
        Total V=0       0.130534D+09          8.115722         18.687141
        Vib (Bot)       0.142038D-09         -9.847595        -22.674925
        Vib (V=0)       0.100039D+01          0.000168          0.000387
        Electronic      0.100000D+01          0.000000          0.000000
        Translational   0.300431D+07          6.477745         14.915559
        Rotational      0.434320D+02          1.637809          3.771196
        """
        assert np.isclose(
            thermochem3.translational_partition_function, 0.300431e07
        )
        assert np.isclose(
            thermochem3.translational_entropy / cal_to_joules,
            34.608,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.translational_internal_energy / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.translational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.electronic_partition_function, 0.100000e01
        )
        assert np.isclose(
            thermochem3.electronic_entropy / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.electronic_internal_energy / (cal_to_joules * 1000),
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.electronic_heat_capacity / cal_to_joules,
            0.000,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.rotational_partition_function, 0.434320e02
        )
        assert np.isclose(
            thermochem3.rotational_entropy / cal_to_joules,
            10.475,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.rotational_internal_energy / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.rotational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.vibrational_partition_function_bot, 0.142038e-09
        )
        assert np.isclose(
            thermochem3.vibrational_partition_function_v0, 0.100039e01
        )
        assert np.isclose(
            thermochem3.vibrational_entropy / cal_to_joules,
            0.007,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.vibrational_internal_energy / (cal_to_joules * 1000),
            13.437,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.vibrational_heat_capacity / cal_to_joules,
            0.047,
            atol=1e-3,
        )
        assert np.isclose(thermochem3.total_partition_function, 0.130534e09)
        assert np.isclose(
            thermochem3.total_entropy / cal_to_joules,
            45.090,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.total_internal_energy / (cal_to_joules * 1000),
            15.214,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem3.total_heat_capacity / cal_to_joules,
            6.009,
            atol=1e-3,
        )

    def test_thermochemistry_water_orca_output(self, water_output_gas_path):
        """Values from ORCA output
        --------------------------
        THERMOCHEMISTRY AT 298.15K
        --------------------------

        Temperature         ... 298.15 K
        Pressure            ... 1.00 atm
        Total Mass          ... 18.02 AMU
        ...
        freq.    1625.35  E(vib)   ...       0.00
        freq.    3875.61  E(vib)   ...       0.00
        freq.    3971.90  E(vib)   ...       0.00
        ...
        Point Group:  C2v, Symmetry Number:   2
        Rotational constants in cm-1:    26.416987    14.661432     9.428573
        """
        assert os.path.exists(water_output_gas_path)
        orca_out = ORCAOutput(filename=water_output_gas_path)
        assert orca_out.normal_termination
        assert orca_out.jobtype == "opt"
        assert orca_out.num_atoms == 3
        mol = orca_out.molecule
        assert mol.empirical_formula == "H2O"
        assert orca_out.multiplicity == 1
        assert np.isclose(orca_out.energies[-1], -76.323311011349)
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 18.015286432429832
        )  # use_weighted_mass=True
        assert np.isclose(orca_out.mass, 18.02)
        assert orca_out.rotational_symmetry_number == 2
        assert orca_out.rotational_constants_in_wavenumbers == [
            26.416987,
            14.661432,
            9.428573,
        ]
        assert orca_out.vibrational_frequencies == [
            1625.35,
            3875.61,
            3971.90,
        ]
        assert not mol.is_monoatomic
        assert not mol.is_linear
        assert orca_out.num_vibration_modes == 3

    def test_thermochemistry_water_xtb_output(self, xtb_water_outfolder):
        """Values from xTB output
                   -------------------------------------------------
                  |                Geometry Summary                 |
                   -------------------------------------------------

              molecular mass/u    :       18.0152864
           center of mass at/Å    :       -0.0000011      -0.0000006      -0.3156363
          moments of inertia/u·Å² :        0.5795334E+00   0.1202080E+01   0.1781614E+01
        rotational constants/cm⁻¹ :        0.2908828E+02   0.1402372E+02   0.9462003E+01
        ...
                   -------------------------------------------------
                  |               Frequency Printout                |
                   -------------------------------------------------
         projected vibrational frequencies (cm⁻¹)
        eigval :       -0.00    -0.00     0.00     0.00     0.00     0.00
        eigval :     1539.30  3643.51  3651.71
        ...
                   -------------------------------------------------
                  |             Thermodynamic Functions             |
                   -------------------------------------------------

        c2v symmetry found (for desy threshold:  0.10E+00) used in thermo

                  ...................................................
                  :                      SETUP                      :
                  :.................................................:
                  :  # frequencies                           3      :
                  :  # imaginary freq.                       0      :
                  :  linear?                             false      :
                  :  only rotor calc.                    false      :
                  :  symmetry                              c2v      :
                  :  rotational number                       2      :
                  :  scaling factor                  1.0000000      :
                  :  rotor cutoff                   50.0000000 cm⁻¹ :
                  :  imag. cutoff                  -20.0000000 cm⁻¹ :
                  :.................................................:
        """
        assert os.path.exists(xtb_water_outfolder)
        xtb_out = XTBOutput(folder=xtb_water_outfolder)
        assert xtb_out.normal_termination
        assert xtb_out.jobtype == "opt"
        assert xtb_out.num_atoms == 3
        mol = xtb_out.molecule
        assert mol.empirical_formula == "H2O"
        assert xtb_out.multiplicity == 1
        assert np.isclose(xtb_out.energies[-1], -5.0705444)
        assert np.isclose(
            mol.most_abundant_mass, 18.010564684029998
        )  # use_weighted_mass=False
        assert np.isclose(
            mol.natural_abundance_weighted_mass, 18.015286432429832
        )  # use_weighted_mass=True
        assert np.isclose(xtb_out.mass, 18.0152864)
        assert xtb_out.rotational_symmetry_number == 2
        assert xtb_out.rotational_constants_in_wavenumbers == [
            29.08828,
            14.02372,
            9.462003,
        ]
        assert xtb_out.vibrational_frequencies == [
            1539.30,
            3643.51,
            3651.71,
        ]
        assert not mol.is_monoatomic
        assert not mol.is_linear
        assert xtb_out.num_vib_frequencies == 3

    def test_thermochemistry_water_qrrho(self, gaussian_mp2_outputfile):
        """Values from Goodvibes, as a reference:
                goodvibes -f 500 -c 2.0 -t 1298.15
                -q --bav "conf" water_mp2.log
        Structure E ZPE H qh-H
        T.S T.qh-S G(T) qh-G(T)
           ********************************************************************
        o water_mp2 -76.328992 0.021410 -76.289193
        -76.289224 0.098212 0.098221 -76.387404 -76.387445
           ********************************************************************
        """
        assert os.path.exists(gaussian_mp2_outputfile)
        g16_output = Gaussian16Output(filename=gaussian_mp2_outputfile)
        assert g16_output.normal_termination
        mol = g16_output.molecule
        qrrho_thermochem_water = Thermochemistry(
            filename=gaussian_mp2_outputfile,
            temperature=1298.15,
            concentration=2.0,
            s_freq_cutoff=500,
            entropy_method="grimme",
            h_freq_cutoff=500,
        )
        vibrational_frequencies = np.array(g16_output.vibrational_frequencies)
        moments_of_inertia = np.array(
            mol.moments_of_inertia_most_abundant_mass
        )
        expected_mu = (
            6.62606957
            * 1e-34
            / (8 * np.pi**2 * vibrational_frequencies * 2.99792458 * 1e10)
        )
        expected_i = moments_of_inertia / (6.02214129 * 1e23 * 1000) * 1e-10**2
        expected_b = 6.62606957 * 1e-34 / (8 * np.pi**2 * expected_i)
        # we got 509139993335.7498 Hz
        expected_average_rotational_constant = sum(expected_b) / len(
            expected_b
        )
        # B_av = (B_x + B_y + B_z) / 3
        # B_i = h / (8 * pi^2 * I_i) for i = x, y, z
        # we got B_av = 1.3014239024099745 * 10^-45 kg m^2
        expected_bav = (
            6.62606957 * 1e-34 / expected_average_rotational_constant
        )
        expected_mu_prime = (
            expected_mu * expected_bav / (expected_mu + expected_bav)
        )
        # we got S_R,K = [6.46111664, 2.91465036, 2.77994671] in J mol^-1 K^-1
        expected_free_rotor_entropy = 8.314462145468951 * (
            1 / 2
            + np.log(
                (
                    8
                    * np.pi**3
                    * expected_mu_prime
                    * 1.3806488
                    * 1e-23
                    * 1298.15
                    / (6.62606957 * 1e-34) ** 2
                )
                ** (1 / 2)
            )
        )
        assert np.allclose(
            qrrho_thermochem_water.free_rotor_entropy,
            expected_free_rotor_entropy,
        )

        assert np.isclose(
            qrrho_thermochem_water.electronic_energy
            / (hartree_to_joules * units._Nav),
            -76.328992,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.021410,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.enthalpy / (hartree_to_joules * units._Nav),
            -76.289193,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.qrrho_enthalpy
            / (hartree_to_joules * units._Nav),
            -76.289224,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.098212,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.098221,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -76.387404,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_water.qrrho_gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -76.387445,
            atol=1e-6,
        )


class TestThermochemistryPressure:

    def test_thermochemistry_co2_pressure1p5(
        self, gaussian_co2_pressure1p5_outfile
    ):
        """Values from Gaussian output
        Temperature   298.150 Kelvin.  Pressure   1.50000 Atm.
                            E (Thermal)             CV                S
                             KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
        Total                    9.043              6.920             50.298
        Electronic               0.000              0.000              0.000
        Translational            0.889              2.981             36.464
        Rotational               0.592              1.987             13.083
        Vibrational              7.561              1.952              0.751
                              Q            Log10(Q)             Ln(Q)
        Total Bot       0.850796D+04          3.929825          9.048757
        Total V=0       0.222135D+10          9.346618         21.521383
        Vib (Bot)       0.418410D-05         -5.378398        -12.384220
        Vib (V=0)       0.109243D+01          0.038394          0.088406
        Electronic      0.100000D+01          0.000000          0.000000
        Translational   0.764524D+07          6.883391         15.849594
        Rotational      0.265970D+03          2.424833          5.583383
        """
        assert os.path.exists(gaussian_co2_pressure1p5_outfile)
        g16_output_pressure1p5 = Gaussian16Output(
            filename=gaussian_co2_pressure1p5_outfile
        )
        assert g16_output_pressure1p5.normal_termination
        thermochem_pressure1p5 = Thermochemistry(
            filename=gaussian_co2_pressure1p5_outfile,
            temperature=298.15,
            pressure=1.5,
            use_weighted_mass=False,
        )
        assert np.isclose(
            thermochem_pressure1p5.translational_partition_function,
            0.764524e07,
        )
        assert np.isclose(
            thermochem_pressure1p5.translational_entropy / cal_to_joules,
            36.464,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure1p5.translational_internal_energy
            / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure1p5.translational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure1p5.total_partition_function, 0.222135e10
        )
        assert np.isclose(
            thermochem_pressure1p5.total_entropy / cal_to_joules,
            50.298,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure1p5.total_internal_energy
            / (cal_to_joules * 1000),
            9.043,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure1p5.total_heat_capacity / cal_to_joules,
            6.920,
            atol=1e-3,
        )

    def test_thermochemistry_co2_pressure3(
        self, gaussian_co2_pressure3_outfile
    ):
        """Values from Gaussian output
        Temperature   298.150 Kelvin.  Pressure   3.00000 Atm.
                            E (Thermal)             CV                S
                             KCal/Mol        Cal/Mol-Kelvin    Cal/Mol-Kelvin
        Total                    9.043              6.920             48.920
        Electronic               0.000              0.000              0.000
        Translational            0.889              2.981             35.087
        Rotational               0.592              1.987             13.083
        Vibrational              7.561              1.952              0.751
                              Q            Log10(Q)             Ln(Q)
        Total Bot       0.425398D+04          3.628795          8.355610
        Total V=0       0.111068D+10          9.045588         20.828236
        Vib (Bot)       0.418410D-05         -5.378398        -12.384220
        Vib (V=0)       0.109243D+01          0.038394          0.088406
        Electronic      0.100000D+01          0.000000          0.000000
        Translational   0.382262D+07          6.582361         15.156446
        Rotational      0.265970D+03          2.424833          5.583383
        """
        assert os.path.exists(gaussian_co2_pressure3_outfile)
        g16_output_pressure3 = Gaussian16Output(
            filename=gaussian_co2_pressure3_outfile
        )
        assert g16_output_pressure3.normal_termination
        thermochem_pressure3 = Thermochemistry(
            filename=gaussian_co2_pressure3_outfile,
            temperature=298.15,
            pressure=3,
            use_weighted_mass=False,
        )
        assert np.isclose(
            thermochem_pressure3.translational_partition_function,
            0.382262e07,
        )
        assert np.isclose(
            thermochem_pressure3.translational_entropy / cal_to_joules,
            35.087,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure3.translational_internal_energy
            / (cal_to_joules * 1000),
            0.889,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure3.translational_heat_capacity / cal_to_joules,
            2.981,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure3.total_partition_function, 0.111068e10
        )
        assert np.isclose(
            thermochem_pressure3.total_entropy / cal_to_joules,
            48.920,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure3.total_internal_energy
            / (cal_to_joules * 1000),
            9.043,
            atol=1e-3,
        )
        assert np.isclose(
            thermochem_pressure3.total_heat_capacity / cal_to_joules,
            6.920,
            atol=1e-3,
        )


class TestThermochemistryEntropyMethod:

    def test_thermochemistry_grimme_method(self, gaussian_singlet_opt_outfile):
        """Values from Goodvibes, as a reference:
                goodvibes --fs 500 -t 298.15 --qs grimme
                --bav "conf" nhc_neutral_singlet.log
        Structure E ZPE H T.S
        T.qh-S G(T) qh-G(T)
           ********************************************************************
        o nhc_neutral_singlet -1864.040180 0.284336
        -1863.732135 0.082255 0.078764 -1863.814390 -1863.810899
           ********************************************************************
        """
        assert os.path.exists(gaussian_singlet_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_singlet_opt_outfile)
        assert g16_output.normal_termination
        mol = g16_output.molecule
        vibrational_frequencies = np.array(g16_output.vibrational_frequencies)
        moments_of_inertia = np.array(
            mol.moments_of_inertia_most_abundant_mass
        )
        expected_theta = (
            6.62606957
            * 1e-34
            * vibrational_frequencies
            * 2.99792458
            * 1e10
            / (1.3806488 * 1e-23)
        )
        expected_entropy_damping_function = 1 / (
            1 + (500 / vibrational_frequencies) ** 4
        )
        expected_mu = (
            6.62606957
            * 1e-34
            / (8 * np.pi**2 * vibrational_frequencies * 2.99792458 * 1e10)
        )
        expected_i = moments_of_inertia / (6.02214129 * 1e23 * 1000) * 1e-10**2
        expected_b = 6.62606957 * 1e-34 / (8 * np.pi**2 * expected_i)
        expected_average_rotational_constant = sum(expected_b) / len(
            expected_b
        )
        expected_bav = (
            6.62606957 * 1e-34 / expected_average_rotational_constant
        )
        expected_mu_prime = (
            expected_mu * expected_bav / (expected_mu + expected_bav)
        )
        expected_free_rotor_entropy = 8.314462145468951 * (
            1 / 2
            + np.log(
                (
                    8
                    * np.pi**3
                    * expected_mu_prime
                    * 1.3806488
                    * 1e-23
                    * 298.15
                    / (6.62606957 * 1e-34) ** 2
                )
                ** (1 / 2)
            )
        )
        expected_rrho_entropy = 8.314462145468951 * (
            (expected_theta / 298.15) / (np.exp(expected_theta / 298.15) - 1)
            - np.log(1 - np.exp(-expected_theta / 298.15))
        )
        expected_qrrho_vibrational_entropy = np.sum(
            expected_entropy_damping_function * expected_rrho_entropy
            + (1 - expected_entropy_damping_function)
            * expected_free_rotor_entropy
        )

        qrrho_thermochem_nhc_grimme = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            s_freq_cutoff=500,
            entropy_method="grimme",
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.qrrho_vibrational_entropy,
            expected_qrrho_vibrational_entropy,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.electronic_energy
            / (hartree_to_joules * units._Nav),
            -1864.040180,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.284336,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.enthalpy
            / (hartree_to_joules * units._Nav),
            -1863.732135,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.082255,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.078764,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -1863.814390,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_grimme.qrrho_gibbs_free_energy_qs
            / (hartree_to_joules * units._Nav),
            -1863.810899,
            atol=1e-6,
        )

    def test_thermochemistry_truhlar_method(
        self, gaussian_singlet_opt_outfile
    ):
        """Values from Goodvibes, as a reference:
                goodvibes --fs 500 -t 298.15 --qs truhlar
                --bav "conf" nhc_neutral_singlet.log
        Structure E ZPE H T.S
        T.qh-S G(T) qh-G(T)
           ********************************************************************
        o nhc_neutral_singlet -1864.040180 0.284336
        -1863.732135 0.082255 0.052926 -1863.814390 -1863.785062
           ********************************************************************
        """
        assert os.path.exists(gaussian_singlet_opt_outfile)
        g16_output = Gaussian16Output(filename=gaussian_singlet_opt_outfile)
        assert g16_output.normal_termination
        vibrational_frequencies = np.array(g16_output.vibrational_frequencies)
        expected_theta_cutoff = (
            6.62606957 * 1e-34 * 500 * 2.99792458 * 1e10 / (1.3806488 * 1e-23)
        )
        expected_rrho_entropy_cutoff = 8.314462145468951 * (
            (expected_theta_cutoff / 298.15)
            / (np.exp(expected_theta_cutoff / 298.15) - 1)
            - np.log(1 - np.exp(-expected_theta_cutoff / 298.15))
        )
        expected_qrrho_vibrational_entropy = 0
        for v_k in vibrational_frequencies:
            expected_theta_vk = (
                6.62606957
                * 1e-34
                * v_k
                * 2.99792458
                * 1e10
                / (1.3806488 * 1e-23)
            )
            expected_rrho_entropy_vk = 8.314462145468951 * (
                (expected_theta_vk / 298.15)
                / (np.exp(expected_theta_vk / 298.15) - 1)
                - np.log(1 - np.exp(-expected_theta_vk / 298.15))
            )
            if v_k > 500:
                expected_qrrho_vibrational_entropy += expected_rrho_entropy_vk
            else:
                expected_qrrho_vibrational_entropy += (
                    expected_rrho_entropy_cutoff
                )

        qrrho_thermochem_nhc_truhlar = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            s_freq_cutoff=500,
            entropy_method="truhlar",
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.qrrho_vibrational_entropy,
            expected_qrrho_vibrational_entropy,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.electronic_energy
            / (hartree_to_joules * units._Nav),
            -1864.040180,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.zero_point_energy
            / (hartree_to_joules * units._Nav),
            0.284336,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.enthalpy
            / (hartree_to_joules * units._Nav),
            -1863.732135,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.082255,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.qrrho_entropy_times_temperature
            / (hartree_to_joules * units._Nav),
            0.052926,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.gibbs_free_energy
            / (hartree_to_joules * units._Nav),
            -1863.814390,
            atol=1e-6,
        )
        assert np.isclose(
            qrrho_thermochem_nhc_truhlar.qrrho_gibbs_free_energy_qs
            / (hartree_to_joules * units._Nav),
            -1863.785062,
            atol=1e-6,
        )


class TestBoltzmannWeightedAverage:

    def test_thermochemistry_boltzmann_electronic(
        self,
        gaussian_conformer1_outfile,
        gaussian_conformer2_outfile,
    ):
        assert os.path.exists(gaussian_conformer1_outfile)
        assert os.path.exists(gaussian_conformer2_outfile)
        g16_output_conformer1 = Gaussian16Output(
            filename=gaussian_conformer1_outfile
        )
        g16_output_conformer2 = Gaussian16Output(
            filename=gaussian_conformer2_outfile
        )
        assert g16_output_conformer1.normal_termination
        assert g16_output_conformer2.normal_termination
        assert np.isclose(g16_output_conformer1.energies[-1], -2189.63187379)
        assert np.isclose(g16_output_conformer2.energies[-1], -2189.63199488)
        boltzmannthermochem_electronic = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
            energy_type="electronic",
        )
        boltzmannthermochem_electronic.compute_boltzmann_averages()

        # Convert the electronic energies from Hartree to J/mol
        # 1 J/mol = 3.8087991196914175 *10^-7 Hartree
        electronic_energy_1 = (
            g16_output_conformer1.energies[-1] / joule_per_mol_to_hartree
        )
        electronic_energy_2 = (
            g16_output_conformer2.energies[-1] / joule_per_mol_to_hartree
        )

        # energies shifted: deltaE1 = E1 - min(E1, E2)
        # deltaE2 = E2 - min(E1, E2)
        expected_energies_shifted_1 = electronic_energy_1 - min(
            electronic_energy_1, electronic_energy_2
        )
        expected_energies_shifted_2 = electronic_energy_2 - min(
            electronic_energy_1, electronic_energy_2
        )

        # partition function Z = b1 + b2
        # where boltzmann factors: b_1 = exp(-deltaE1
        # * beta), b_2 = exp(-deltaE2 * beta)
        # beta = 1 / (R * T)
        # T = 298.15 K, R = 8.314462145468951 J mol^-1 K^-1
        expected_beta = 1 / (8.314462145468951 * 298.15)
        expected_boltzmann_factor_1 = np.exp(
            -expected_energies_shifted_1 * expected_beta
        )
        expected_boltzmann_factor_2 = np.exp(
            -expected_energies_shifted_2 * expected_beta
        )
        expected_partition_function = (
            expected_boltzmann_factor_1 + expected_boltzmann_factor_2
        )

        # weights: w1 = b_1 / Z, w2 = b_2 / Z
        # we got w1 = 0.4679818262421348, w2 = 0.5320181737578652
        expected_weight_1 = (
            expected_boltzmann_factor_1 / expected_partition_function
        )
        expected_weight_2 = (
            expected_boltzmann_factor_2 / expected_partition_function
        )

        # boltzmann electronic energy = w1 * E1 + w2 * E2
        # we got -5748877452.979145 J/mol = -2189.6319382120805 Hartree
        expected_boltzmann_electronic_energy = (
            expected_weight_1 * electronic_energy_1
            + expected_weight_2 * electronic_energy_2
        )
        assert np.isclose(
            boltzmannthermochem_electronic.boltzmann_electronic_energy,
            expected_boltzmann_electronic_energy,
            atol=1e-6,
        )

    def test_thermochemistry_boltzmann_gibbs(
        self,
        gaussian_conformer1_outfile,
        gaussian_conformer2_outfile,
    ):
        assert os.path.exists(gaussian_conformer1_outfile)
        assert os.path.exists(gaussian_conformer2_outfile)
        thermochem_conformer1 = Thermochemistry(
            filename=gaussian_conformer1_outfile,
            temperature=598.15,
            concentration=0.5,
            use_weighted_mass=False,
            s_freq_cutoff=1000,
            entropy_method="grimme",
            h_freq_cutoff=1000,
        )
        thermochem_conformer2 = Thermochemistry(
            filename=gaussian_conformer2_outfile,
            temperature=598.15,
            concentration=0.5,
            use_weighted_mass=False,
            s_freq_cutoff=1000,
            entropy_method="grimme",
            h_freq_cutoff=1000,
        )
        """Values from Goodvibes, as a reference:
                goodvibes -f 1000 -c 0.5 -t 598.15 -q --bav "conf"
                udc3_mCF3_monomer_c1.log udc3_mCF3_monomer_c4.log
        Structure E ZPE H qh-H
        T.S T.qh-S G(T) qh-G(T)
           ********************************************************************
        o udc3_mCF3_monomer_c1 -2189.631874 0.288636 -2189.241594
        -2189.344286 0.285181 0.267978 -2189.526775 -2189.612264
        o udc3_mCF3_monomer_c4 -2189.631995 0.288817 -2189.241650
        -2189.344328 0.283751 0.267251 -2189.525401 -2189.611579
           ********************************************************************
        """
        assert np.isclose(
            thermochem_conformer1.electronic_energy * joule_per_mol_to_hartree,
            -2189.631874,
        )
        assert np.isclose(
            thermochem_conformer2.electronic_energy * joule_per_mol_to_hartree,
            -2189.631995,
        )
        assert np.isclose(
            thermochem_conformer1.zero_point_energy * joule_per_mol_to_hartree,
            0.288636,
        )
        assert np.isclose(
            thermochem_conformer2.zero_point_energy * joule_per_mol_to_hartree,
            0.288817,
        )
        assert np.isclose(
            thermochem_conformer1.enthalpy * joule_per_mol_to_hartree,
            -2189.241594,
        )
        assert np.isclose(
            thermochem_conformer2.enthalpy * joule_per_mol_to_hartree,
            -2189.241650,
        )
        assert np.isclose(
            thermochem_conformer1.qrrho_enthalpy * joule_per_mol_to_hartree,
            -2189.344286,
        )
        assert np.isclose(
            thermochem_conformer2.qrrho_enthalpy * joule_per_mol_to_hartree,
            -2189.344328,
        )
        assert np.isclose(
            thermochem_conformer1.entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.285181,
        )
        assert np.isclose(
            thermochem_conformer2.entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.283751,
        )
        assert np.isclose(
            thermochem_conformer1.qrrho_entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.267978,
        )
        assert np.isclose(
            thermochem_conformer2.qrrho_entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.267251,
        )
        assert np.isclose(
            thermochem_conformer1.gibbs_free_energy * joule_per_mol_to_hartree,
            -2189.526775,
        )
        assert np.isclose(
            thermochem_conformer2.gibbs_free_energy * joule_per_mol_to_hartree,
            -2189.525401,
        )
        assert np.isclose(
            thermochem_conformer1.qrrho_gibbs_free_energy
            * joule_per_mol_to_hartree,
            -2189.612264,
        )
        assert np.isclose(
            thermochem_conformer2.qrrho_gibbs_free_energy
            * joule_per_mol_to_hartree,
            -2189.611579,
        )

        boltzmannthermochem_gibbs = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=598.15,
            concentration=0.5,
            use_weighted_mass=False,
            s_freq_cutoff=1000,
            entropy_method="grimme",
            h_freq_cutoff=1000,
            energy_type="gibbs",
        )
        boltzmannthermochem_gibbs.compute_boltzmann_averages()

        # We got 0.5894337012657813
        expected_weight_conformer1 = np.exp(
            -(
                thermochem_conformer1.qrrho_gibbs_free_energy
                - min(
                    thermochem_conformer1.qrrho_gibbs_free_energy,
                    thermochem_conformer2.qrrho_gibbs_free_energy,
                )
            )
            * 1
            / (8.314462145468951 * 598.15)
        ) / (
            np.exp(
                -(
                    thermochem_conformer1.qrrho_gibbs_free_energy
                    - min(
                        thermochem_conformer1.qrrho_gibbs_free_energy,
                        thermochem_conformer2.qrrho_gibbs_free_energy,
                    )
                )
                * 1
                / (8.314462145468951 * 598.15)
            )
            + np.exp(
                -(
                    thermochem_conformer2.qrrho_gibbs_free_energy
                    - min(
                        thermochem_conformer1.qrrho_gibbs_free_energy,
                        thermochem_conformer2.qrrho_gibbs_free_energy,
                    )
                )
                * 1
                / (8.314462145468951 * 598.15)
            )
        )

        # We got 0.41056629873421874
        expected_weight_conformer2 = np.exp(
            -(
                thermochem_conformer2.qrrho_gibbs_free_energy
                - min(
                    thermochem_conformer1.qrrho_gibbs_free_energy,
                    thermochem_conformer2.qrrho_gibbs_free_energy,
                )
            )
            * 1
            / (8.314462145468951 * 598.15)
        ) / (
            np.exp(
                -(
                    thermochem_conformer1.qrrho_gibbs_free_energy
                    - min(
                        thermochem_conformer1.qrrho_gibbs_free_energy,
                        thermochem_conformer2.qrrho_gibbs_free_energy,
                    )
                )
                * 1
                / (8.314462145468951 * 598.15)
            )
            + np.exp(
                -(
                    thermochem_conformer2.qrrho_gibbs_free_energy
                    - min(
                        thermochem_conformer1.qrrho_gibbs_free_energy,
                        thermochem_conformer2.qrrho_gibbs_free_energy,
                    )
                )
                * 1
                / (8.314462145468951 * 598.15)
            )
        )

        # We got -5748877414.3860235 J/mol = -2189.6319235127357 Hartree
        expected_boltzmann_electronic_energy = (
            expected_weight_conformer1
            * thermochem_conformer1.electronic_energy
            + expected_weight_conformer2
            * thermochem_conformer2.electronic_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_electronic_energy,
            expected_boltzmann_electronic_energy,
            atol=1e-6,
        )

        # We got 758009.132385368 J/mol = 0.28871045161474446 Hartree
        expected_boltzmann_zero_point_energy = (
            expected_weight_conformer1
            * thermochem_conformer1.zero_point_energy
            + expected_weight_conformer2
            * thermochem_conformer2.zero_point_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_zero_point_energy,
            expected_boltzmann_zero_point_energy,
            atol=1e-6,
        )

        # We got -5747852664.229075 J/mol = -2189.2416167631673 Hartree
        expected_boltzmann_enthalpy = (
            expected_weight_conformer1 * thermochem_conformer1.enthalpy
            + expected_weight_conformer2 * thermochem_conformer2.enthalpy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_enthalpy,
            expected_boltzmann_enthalpy,
            atol=1e-6,
        )

        # We got -5748122268.356057 J/mol = -2189.3443035593186 Hartree
        expected_boltzmann_qrrho_enthalpy = (
            expected_weight_conformer1 * thermochem_conformer1.qrrho_enthalpy
            + expected_weight_conformer2 * thermochem_conformer2.qrrho_enthalpy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_qrrho_enthalpy,
            expected_boltzmann_qrrho_enthalpy,
            atol=1e-6,
        )

        # We got 747202.2326409034 J/mol = 0.2845943205914135 Hartree
        expected_boltzmann_entropy_times_temperature = (
            expected_weight_conformer1
            * thermochem_conformer1.entropy_times_temperature
            + expected_weight_conformer2
            * thermochem_conformer2.entropy_times_temperature
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_entropy_times_temperature,
            expected_boltzmann_entropy_times_temperature,
            atol=1e-6,
        )

        # We got 702792.6079621073 J/mol = 0.267679586653171 Hartree
        expected_boltzmann_qrrho_entropy_times_temperature = (
            expected_weight_conformer1
            * thermochem_conformer1.qrrho_entropy_times_temperature
            + expected_weight_conformer2
            * thermochem_conformer2.qrrho_entropy_times_temperature
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_qrrho_entropy_times_temperature,
            expected_boltzmann_qrrho_entropy_times_temperature,
            atol=1e-6,
        )

        # We got -5748599866.461717 J/mol = -2189.5262110837584 Hartree
        expected_boltzmann_gibbs_free_energy = (
            expected_weight_conformer1
            * thermochem_conformer1.gibbs_free_energy
            + expected_weight_conformer2
            * thermochem_conformer2.gibbs_free_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_gibbs_free_energy,
            expected_boltzmann_gibbs_free_energy,
            atol=1e-6,
        )

        # We got -5748825060.96402 J/mol = -2189.611983145972 Hartree
        expected_boltzmann_qrrho_gibbs_free_energy = (
            expected_weight_conformer1
            * thermochem_conformer1.qrrho_gibbs_free_energy
            + expected_weight_conformer2
            * thermochem_conformer2.qrrho_gibbs_free_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs.boltzmann_qrrho_gibbs_free_energy,
            expected_boltzmann_qrrho_gibbs_free_energy,
            atol=1e-6,
        )

        thermochem2_conformer1 = Thermochemistry(
            filename=gaussian_conformer1_outfile,
            temperature=298.15,
            concentration=1.0,
            use_weighted_mass=False,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )
        thermochem2_conformer2 = Thermochemistry(
            filename=gaussian_conformer2_outfile,
            temperature=298.15,
            concentration=1.0,
            use_weighted_mass=False,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )
        """Values from Goodvibes, as a reference:
                goodvibes --fs 100 -c 1.0 -t 298.15 --qs grimme --bav
                "conf" udc3_mCF3_monomer_c1.log udc3_mCF3_monomer_c4.log
        Structure E ZPE H T.S
        T.qh-S G(T) qh-G(T)
           ********************************************************************
        o udc3_mCF3_monomer_c1 -2189.631874 0.288636
        -2189.312505 0.094364 0.085837 -2189.406868 -2189.398342
        o udc3_mCF3_monomer_c4 -2189.631995 0.288817
        -2189.312528 0.093674 0.085518 -2189.406202 -2189.398046
           ********************************************************************
        """
        assert np.isclose(
            thermochem2_conformer1.electronic_energy
            * joule_per_mol_to_hartree,
            -2189.631874,
        )
        assert np.isclose(
            thermochem2_conformer2.electronic_energy
            * joule_per_mol_to_hartree,
            -2189.631995,
        )
        assert np.isclose(
            thermochem2_conformer1.zero_point_energy
            * joule_per_mol_to_hartree,
            0.288636,
        )
        assert np.isclose(
            thermochem2_conformer2.zero_point_energy
            * joule_per_mol_to_hartree,
            0.288817,
        )
        assert np.isclose(
            thermochem2_conformer1.enthalpy * joule_per_mol_to_hartree,
            -2189.312505,
        )
        assert np.isclose(
            thermochem2_conformer2.enthalpy * joule_per_mol_to_hartree,
            -2189.312528,
        )
        assert np.isclose(
            thermochem2_conformer1.entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.094364,
        )
        assert np.isclose(
            thermochem2_conformer2.entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.093674,
        )
        assert np.isclose(
            thermochem2_conformer1.qrrho_entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.085837,
        )
        assert np.isclose(
            thermochem2_conformer2.qrrho_entropy_times_temperature
            * joule_per_mol_to_hartree,
            0.085518,
        )
        assert np.isclose(
            thermochem2_conformer1.gibbs_free_energy
            * joule_per_mol_to_hartree,
            -2189.406868,
        )
        assert np.isclose(
            thermochem2_conformer2.gibbs_free_energy
            * joule_per_mol_to_hartree,
            -2189.406202,
        )
        assert np.isclose(
            thermochem2_conformer1.qrrho_gibbs_free_energy_qs
            * joule_per_mol_to_hartree,
            -2189.398342,
        )
        assert np.isclose(
            thermochem2_conformer2.qrrho_gibbs_free_energy_qs
            * joule_per_mol_to_hartree,
            -2189.398046,
        )

        boltzmannthermochem_gibbs2 = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
            concentration=1.0,
            use_weighted_mass=False,
            s_freq_cutoff=100,
            entropy_method="grimme",
            energy_type="gibbs",
        )
        boltzmannthermochem_gibbs2.compute_boltzmann_averages()

        # We got 0.5776632391523949
        expected_weight2_conformer1 = np.exp(
            -(
                thermochem2_conformer1.qrrho_gibbs_free_energy_qs
                - min(
                    thermochem2_conformer1.qrrho_gibbs_free_energy_qs,
                    thermochem2_conformer2.qrrho_gibbs_free_energy_qs,
                )
            )
            * 1
            / (8.314462145468951 * 298.15)
        ) / (
            np.exp(
                -(
                    thermochem2_conformer1.qrrho_gibbs_free_energy_qs
                    - min(
                        thermochem2_conformer1.qrrho_gibbs_free_energy_qs,
                        thermochem2_conformer2.qrrho_gibbs_free_energy_qs,
                    )
                )
                * 1
                / (8.314462145468951 * 298.15)
            )
            + np.exp(
                -(
                    thermochem2_conformer2.qrrho_gibbs_free_energy_qs
                    - min(
                        thermochem2_conformer1.qrrho_gibbs_free_energy_qs,
                        thermochem2_conformer2.qrrho_gibbs_free_energy_qs,
                    )
                )
                * 1
                / (8.314462145468951 * 298.15)
            )
        )

        # We got 0.422336760847605
        expected_weight2_conformer2 = np.exp(
            -(
                thermochem2_conformer2.qrrho_gibbs_free_energy_qs
                - min(
                    thermochem2_conformer1.qrrho_gibbs_free_energy_qs,
                    thermochem2_conformer2.qrrho_gibbs_free_energy_qs,
                )
            )
            * 1
            / (8.314462145468951 * 298.15)
        ) / (
            np.exp(
                -(
                    thermochem2_conformer1.qrrho_gibbs_free_energy_qs
                    - min(
                        thermochem2_conformer1.qrrho_gibbs_free_energy_qs,
                        thermochem2_conformer2.qrrho_gibbs_free_energy_qs,
                    )
                )
                * 1
                / (8.314462145468951 * 298.15)
            )
            + np.exp(
                -(
                    thermochem2_conformer2.qrrho_gibbs_free_energy_qs
                    - min(
                        thermochem2_conformer1.qrrho_gibbs_free_energy_qs,
                        thermochem2_conformer2.qrrho_gibbs_free_energy_qs,
                    )
                )
                * 1
                / (8.314462145468951 * 298.15)
            )
        )

        # We got -5748877418.109041 J/mol = -2189.6319249307585 Hartree
        expected_boltzmann_electronic_energy2 = (
            expected_weight2_conformer1
            * thermochem2_conformer1.electronic_energy
            + expected_weight2_conformer2
            * thermochem2_conformer2.electronic_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_electronic_energy,
            expected_boltzmann_electronic_energy2,
            atol=1e-6,
        )

        # We got 758014.6864178268 J/mol = 0.28871256703413845 Hartree
        expected_boltzmann_zero_point_energy2 = (
            expected_weight2_conformer1
            * thermochem2_conformer1.zero_point_energy
            + expected_weight2_conformer2
            * thermochem2_conformer2.zero_point_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_zero_point_energy,
            expected_boltzmann_zero_point_energy2,
            atol=1e-6,
        )

        # We got -5748038805.996368 J/mol = -2189.3125144231076 Hartree
        expected_boltzmann_enthalpy2 = (
            expected_weight2_conformer1 * thermochem2_conformer1.enthalpy
            + expected_weight2_conformer2 * thermochem2_conformer2.enthalpy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_enthalpy,
            expected_boltzmann_enthalpy2,
            atol=1e-6,
        )

        # We got 246987.60494575504 J/mol = 0.09407261722920834 Hartree
        expected_boltzmann_entropy_times_temperature2 = (
            expected_weight2_conformer1
            * thermochem2_conformer1.entropy_times_temperature
            + expected_weight2_conformer2
            * thermochem2_conformer2.entropy_times_temperature
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_entropy_times_temperature,
            expected_boltzmann_entropy_times_temperature2,
            atol=1e-6,
        )

        # We got 225012.1625810314 J/mol = 0.08570261267584946 Hartree
        expected_boltzmann_qrrho_entropy_times_temperature2 = (
            expected_weight2_conformer1
            * thermochem2_conformer1.qrrho_entropy_times_temperature
            + expected_weight2_conformer2
            * thermochem2_conformer2.qrrho_entropy_times_temperature
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_qrrho_entropy_times_temperature,
            expected_boltzmann_qrrho_entropy_times_temperature2,
            atol=1e-6,
        )

        # We got -5748285793.601315 J/mol = -2189.406587040337 Hartree
        expected_boltzmann_gibbs_free_energy2 = (
            expected_weight2_conformer1
            * thermochem2_conformer1.gibbs_free_energy
            + expected_weight2_conformer2
            * thermochem2_conformer2.gibbs_free_energy
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_gibbs_free_energy,
            expected_boltzmann_gibbs_free_energy2,
            atol=1e-6,
        )

        # We got -5748263818.158951 J/mol = -2189.398217035784 Hartree
        expected_boltzmann_qrrho_gibbs_free_energy2 = (
            expected_weight2_conformer1
            * thermochem2_conformer1.qrrho_gibbs_free_energy_qs
            + expected_weight2_conformer2
            * thermochem2_conformer2.qrrho_gibbs_free_energy_qs
        )
        assert np.isclose(
            boltzmannthermochem_gibbs2.boltzmann_qrrho_gibbs_free_energy,
            expected_boltzmann_qrrho_gibbs_free_energy2,
            atol=1e-6,
        )


class TestThermochemistryBatchMode:
    """Tests for batch processing behavior in thermochemistry output."""

    def test_batch_mode_header_writing(
        self,
        tmpdir,
        gaussian_singlet_opt_outfile,
        gaussian_triplet_opt_outfile,
        gaussian_quintet_opt_outfile,
    ):
        """
        Test that in batch mode, the header is written only once when multiple
        structures are written to the same output file.

        Verifies the following behavior:
        - First CLI call (T=298.15K): Processes 2 files
        (singlet + triplet) with header written once
        - Second CLI call (T=398.15K): Processes 1 file
        (singlet) with new header for different temperature
        - Third CLI call (T=198.15K): Processes 1 file (quintet)
        with overwrite enabled, replacing all previous content
        """
        # Create a temporary output file path
        output_file = os.path.join(tmpdir, "batch_thermochemistry.dat")

        # Create settings with write_header=True for the first job
        settings1 = ThermochemistryJobSettings(
            temperature=298.15,
            outputfile=output_file,
            write_header=True,
        )

        # Create first thermochemistry job
        thermochem1 = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=settings1.temperature,
            outputfile=settings1.outputfile,
        )

        # Compute and write first result with header
        (
            structure1,
            electronic_energy1,
            zero_point_energy1,
            enthalpy1,
            qrrho_enthalpy1,
            entropy_times_temperature1,
            qrrho_entropy_times_temperature1,
            gibbs_free_energy1,
            qrrho_gibbs_free_energy1,
        ) = thermochem1.compute_thermochemistry()

        thermochem1.log_results_to_file(
            structure1,
            electronic_energy1,
            zero_point_energy1,
            enthalpy1,
            qrrho_enthalpy1,
            entropy_times_temperature1,
            qrrho_entropy_times_temperature1,
            gibbs_free_energy1,
            qrrho_gibbs_free_energy1,
            outputfile=settings1.outputfile,
            write_header=settings1.write_header,
        )

        # Verify that the file was created
        assert os.path.exists(output_file)

        # Read the file content after first write
        with open(output_file, "r", encoding="utf-8") as f:
            content1 = f.read()

        # Verify that header is present in the first write
        assert "Temperature: 298.15 K" in content1
        assert "Pressure: 1.0 atm" in content1
        assert "Structure" in content1
        assert "===" in content1  # Header separator line

        # Count the number of data lines (excluding header and separator)
        lines1 = content1.strip().split("\n")
        data_lines1 = [line for line in lines1 if line.startswith(structure1)]

        # Should have exactly 1 data line after first write
        assert len(data_lines1) == 1

        # Verify that the data line contains numeric values
        assert f"{gibbs_free_energy1:.6f}" in data_lines1[0]

        # Create settings for the second job with write_header=False
        # This simulates the batch mode where
        # header should NOT be written again
        settings2 = ThermochemistryJobSettings(
            temperature=298.15,
            outputfile=output_file,
            write_header=False,  # No header for subsequent writes
        )

        # Create second thermochemistry job with a different file
        thermochem2 = Thermochemistry(
            filename=gaussian_triplet_opt_outfile,
            temperature=settings2.temperature,
            outputfile=settings2.outputfile,
        )

        # Compute and append second result WITHOUT header
        (
            structure2,
            electronic_energy2,
            zero_point_energy2,
            enthalpy2,
            qrrho_enthalpy2,
            entropy_times_temperature2,
            qrrho_entropy_times_temperature2,
            gibbs_free_energy2,
            qrrho_gibbs_free_energy2,
        ) = thermochem2.compute_thermochemistry()

        thermochem2.log_results_to_file(
            structure2,
            electronic_energy2,
            zero_point_energy2,
            enthalpy2,
            qrrho_enthalpy2,
            entropy_times_temperature2,
            qrrho_entropy_times_temperature2,
            gibbs_free_energy2,
            qrrho_gibbs_free_energy2,
            outputfile=settings2.outputfile,
            write_header=settings2.write_header,
        )

        # Read the file content after second write
        with open(output_file, "r", encoding="utf-8") as f:
            content2 = f.read()

        # Verify that header appears only ONCE in the entire file
        assert content2.count("Temperature:") == 1

        # Verify that the separator line appears only ONCE
        separator_count = sum(
            1 for line in content2.split("\n") if set(line.strip()) == {"="}
        )
        assert separator_count == 1

        # Count data lines after second write
        lines2 = content2.strip().split("\n")
        data_lines2 = [
            line
            for line in lines2
            if line.startswith(structure1) or line.startswith(structure2)
        ]

        # Should have exactly 2 data lines after second write
        assert len(data_lines2) == 2

        # Verify that the data lines contain numeric values
        assert f"{gibbs_free_energy1:.6f}" in data_lines2[0]
        assert f"{gibbs_free_energy2:.6f}" in data_lines2[1]

        # Create settings for the third job with write_header=True
        # Simulates a new CLI call with DIFFERENT temperature
        settings3 = ThermochemistryJobSettings(
            temperature=398.15,
            outputfile=output_file,
            write_header=True,  # New CLI → header expected again
        )

        thermochem3 = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=settings3.temperature,
            outputfile=settings3.outputfile,
        )

        (
            structure3,
            electronic_energy3,
            zero_point_energy3,
            enthalpy3,
            qrrho_enthalpy3,
            entropy_times_temperature3,
            qrrho_entropy_times_temperature3,
            gibbs_free_energy3,
            qrrho_gibbs_free_energy3,
        ) = thermochem3.compute_thermochemistry()

        thermochem3.log_results_to_file(
            structure3,
            electronic_energy3,
            zero_point_energy3,
            enthalpy3,
            qrrho_enthalpy3,
            entropy_times_temperature3,
            qrrho_entropy_times_temperature3,
            gibbs_free_energy3,
            qrrho_gibbs_free_energy3,
            outputfile=settings3.outputfile,
            write_header=settings3.write_header,
        )

        # Read file after third write
        with open(output_file, "r", encoding="utf-8") as f:
            content3 = f.read()

        # Now BOTH temperatures (298.15 & 398.15) should appear once
        assert content3.count("Temperature: 298.15 K") == 1
        assert content3.count("Temperature: 398.15 K") == 1

        # Verify that header appears only TWICE
        assert content3.count("Temperature:") == 2

        # Count data lines after third write
        lines3 = content3.strip().split("\n")
        data_lines3 = [
            line
            for line in lines3
            if line.startswith(structure1)
            or line.startswith(structure2)
            or line.startswith(structure3)
        ]

        # Should have exactly 3 data lines after third write
        assert len(data_lines3) == 3

        # Verify that the data lines contain numeric values
        assert f"{gibbs_free_energy1:.6f}" in data_lines3[0]
        assert f"{gibbs_free_energy2:.6f}" in data_lines3[1]
        assert f"{gibbs_free_energy3:.6f}" in data_lines3[2]

        # Create settings for the fourth job with overwrite=True
        # Simulates a new CLI call with OVERWRITE enabled
        settings4 = ThermochemistryJobSettings(
            temperature=198.15,
            outputfile=output_file,
            overwrite=True,
            write_header=True,
        )

        thermochem4 = Thermochemistry(
            filename=gaussian_quintet_opt_outfile,
            temperature=settings4.temperature,
            outputfile=settings4.outputfile,
        )

        (
            structure4,
            electronic_energy4,
            zero_point_energy4,
            enthalpy4,
            qrrho_enthalpy4,
            entropy_times_temperature4,
            qrrho_entropy_times_temperature4,
            gibbs_free_energy4,
            qrrho_gibbs_free_energy4,
        ) = thermochem4.compute_thermochemistry()

        thermochem4.log_results_to_file(
            structure4,
            electronic_energy4,
            zero_point_energy4,
            enthalpy4,
            qrrho_enthalpy4,
            entropy_times_temperature4,
            qrrho_entropy_times_temperature4,
            gibbs_free_energy4,
            qrrho_gibbs_free_energy4,
            outputfile=settings4.outputfile,
            overwrite=settings4.overwrite,
            write_header=settings4.write_header,
        )

        # Read file after overwrite
        with open(output_file, "r", encoding="utf-8") as f:
            content4 = f.read()

        # After overwrite: ONLY the 198.15 K header should exist
        assert content4.count("Temperature: 298.15 K") == 0
        assert content4.count("Temperature: 398.15 K") == 0
        assert content4.count("Temperature: 198.15 K") == 1

        # Verify that header appears only ONCE
        assert content4.count("Temperature:") == 1

        # Count data lines after fourth write
        lines4 = content4.strip().split("\n")
        data_lines4 = [
            line
            for line in lines4
            if line.startswith(structure1)
            or line.startswith(structure2)
            or line.startswith(structure3)
            or line.startswith(structure4)
        ]

        # Only one data line
        assert len(data_lines4) == 1

        # Verify that the data line contains correct values (structure4)
        assert f"{gibbs_free_energy4:.6f}" in data_lines4[0]


class TestCleanedFrequencies:
    """Unit tests for Thermochemistry.cleaned_frequencies.

    Tests cover both the strict (check_imaginary_frequencies=True) and
    permissive (check_imaginary_frequencies=False) modes, TS vs non-TS jobs,
    single vs multiple imaginary frequencies, and cutoff value validation.
    """

    # ------------------------------------------------------------------
    # Shared: None / no imaginary
    # ------------------------------------------------------------------

    def test_none_vibrational_frequencies_returns_none(self):
        mock = make_thermochemistry_mock(vibrational_frequencies=None)
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result is None

    def test_no_imaginary_frequencies_returns_unchanged(self):
        freqs = [100.0, 200.0, 300.0]
        mock = make_thermochemistry_mock(vibrational_frequencies=freqs)
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == freqs

    # ------------------------------------------------------------------
    # Non-TS strict mode
    # ------------------------------------------------------------------

    def test_non_ts_strict_raises_on_imaginary(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-50.0, 100.0, 200.0],
            jobtype="opt",
            check_imaginary_frequencies=True,
        )
        with pytest.raises(ValueError, match="imaginary frequencies"):
            Thermochemistry.cleaned_frequencies.fget(mock)

    # ------------------------------------------------------------------
    # Non-TS permissive mode
    # ------------------------------------------------------------------

    def test_non_ts_permissive_replaces_single_imaginary_with_default_cutoff(
        self,
    ):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-50.0, 100.0, 200.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [100.0, 100.0, 200.0]

    def test_non_ts_permissive_replaces_multiple_imaginary_with_default_cutoff(
        self,
    ):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-80.0, 100.0, -30.0, 200.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [100.0, 100.0, 100.0, 200.0]

    def test_non_ts_permissive_uses_s_freq_cutoff(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-80.0, 100.0, 200.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
            s_freq_cutoff_cm=50.0,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [50.0, 100.0, 200.0]

    def test_non_ts_permissive_uses_h_freq_cutoff_when_no_s_cutoff(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-80.0, 100.0, 200.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
            s_freq_cutoff_cm=None,
            h_freq_cutoff_cm=75.0,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [75.0, 100.0, 200.0]

    # ------------------------------------------------------------------
    # TS strict mode
    # ------------------------------------------------------------------

    def test_ts_single_imaginary_strict_removes_it(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-300.0, 100.0, 200.0],
            jobtype="ts",
            check_imaginary_frequencies=True,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [100.0, 200.0]

    def test_ts_multiple_imaginary_strict_raises(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-300.0, -50.0, 100.0, 200.0],
            jobtype="ts",
            check_imaginary_frequencies=True,
        )
        with pytest.raises(ValueError, match="multiple imaginary frequencies"):
            Thermochemistry.cleaned_frequencies.fget(mock)

    # ------------------------------------------------------------------
    # TS permissive mode
    # ------------------------------------------------------------------

    def test_ts_single_imaginary_permissive_removes_it(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-300.0, 100.0, 200.0],
            jobtype="ts",
            check_imaginary_frequencies=False,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [100.0, 200.0]

    def test_ts_multiple_imaginary_permissive_removes_first_replaces_rest(
        self,
    ):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-300.0, -50.0, 100.0, 200.0],
            jobtype="ts",
            check_imaginary_frequencies=False,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        # -300.0 removed as reaction coordinate; -50.0 replaced by 100.0
        assert result == [100.0, 100.0, 200.0]

    def test_ts_multiple_imaginary_permissive_uses_custom_cutoff(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-300.0, -50.0, -20.0, 100.0],
            jobtype="ts",
            check_imaginary_frequencies=False,
            s_freq_cutoff_cm=60.0,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        # -300.0 removed; -50.0 and -20.0 replaced by 60.0
        assert result == [60.0, 60.0, 100.0]

    # ------------------------------------------------------------------
    # Cutoff validation
    # ------------------------------------------------------------------

    def test_zero_cutoff_raises_value_error(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-50.0, 100.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
            s_freq_cutoff_cm=0.0,
        )
        with pytest.raises(ValueError, match="must be positive"):
            Thermochemistry.cleaned_frequencies.fget(mock)

    def test_negative_cutoff_raises_value_error(self):
        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-50.0, 100.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
            s_freq_cutoff_cm=-10.0,
        )
        with pytest.raises(ValueError, match="must be positive"):
            Thermochemistry.cleaned_frequencies.fget(mock)


class TestThermochemistryFileObjectAndRotationalConstants:
    """file_object, average_rotational_constant,
    geometry/gaussian/effective_rotational_constants_in_Hz,
    effective_rotational_temperatures, and vibrational/real/imaginary
    frequencies had several branches never reached by the extensive
    real-fixture tests elsewhere in this file (which all use normally
    terminated, non-monoatomic, frequency-bearing Gaussian outputs).
    """

    def test_file_object_constructs_real_xtb_output(self, xtb_co2_outfolder):
        """No test anywhere actually constructs a Thermochemistry from
        an xTB output despite several tests being named as if they
        did -- they only ever construct XTBOutput directly."""
        main_out = os.path.join(xtb_co2_outfolder, "co2_ohess.out")
        thermochem = Thermochemistry(filename=main_out, temperature=298.15)
        assert thermochem.program == "xtb"
        from chemsmart.io.xtb.output import XTBOutput

        assert isinstance(thermochem.file_object, XTBOutput)
        assert thermochem.gibbs_free_energy is not None

    def test_file_object_unsupported_format_raises(self):
        mock = make_spec_thermochemistry_mock(
            program="unknown", filename="some.xyz"
        )
        with pytest.raises(ValueError, match="Unsupported file format"):
            thermochemistry_cached_value("file_object", mock)

    def test_file_object_abnormal_termination_raises(self):
        mock = make_spec_thermochemistry_mock(
            program="gaussian", filename="some.log"
        )
        with patch(
            "chemsmart.analysis.thermochemistry.load_program_output"
        ) as mock_load:
            mock_load.return_value = MagicMock(normal_termination=False)
            with pytest.raises(ValueError, match="did not terminate normally"):
                thermochemistry_cached_value("file_object", mock)

    def test_average_rotational_constant_none_when_constants_none(self):
        mock = make_spec_thermochemistry_mock(
            molecule=MagicMock(is_monoatomic=False),
            effective_rotational_constants_in_Hz=None,
        )
        assert Thermochemistry.average_rotational_constant.fget(mock) is None

    def test_average_rotational_constant_none_when_constants_empty(self):
        mock = make_spec_thermochemistry_mock(
            molecule=MagicMock(is_monoatomic=False),
            effective_rotational_constants_in_Hz=[],
        )
        assert Thermochemistry.average_rotational_constant.fget(mock) is None

    def test_linear_molecule_in_any_orientation(
        self, mocker, gaussian_co2_opt_outfile
    ):
        """Rounding can make the moment about the axis slightly negative."""
        load_molecule = Thermochemistry._load_molecule
        entropies = []
        for degrees in range(0, 90, 5):

            def load_rotated(self, filename, angle=np.radians(degrees)):
                molecule = load_molecule(self, filename).copy()
                cos, sin = np.cos(angle), np.sin(angle)
                about_x = [[1, 0, 0], [0, cos, -sin], [0, sin, cos]]
                about_z = [[cos, -sin, 0], [sin, cos, 0], [0, 0, 1]]
                molecule.positions = (
                    molecule.positions @ np.array(about_x) @ np.array(about_z)
                )
                return molecule

            mocker.patch.object(
                Thermochemistry, "_load_molecule", load_rotated
            )
            thermochemistry = Thermochemistry(
                gaussian_co2_opt_outfile, temperature=298.15, pressure=1.0
            )
            assert thermochemistry.is_linear_rotor
            entropies.append(thermochemistry.rotational_entropy)
        assert entropies == pytest.approx([54.737] * len(entropies), abs=0.01)

    def test_geometry_rotational_constants_none_for_monoatomic(self):
        mock = make_spec_thermochemistry_mock(
            molecule=MagicMock(is_monoatomic=True)
        )
        assert (
            thermochemistry_cached_value(
                "geometry_rotational_constants_in_Hz", mock
            )
            is None
        )

    def test_gaussian_rotational_constants_none_for_non_gaussian_output(self):
        from chemsmart.io.orca.output import ORCAOutput

        mock = make_spec_thermochemistry_mock(
            file_object=MagicMock(spec=ORCAOutput)
        )
        assert (
            thermochemistry_cached_value(
                "gaussian_rotational_constants_in_Hz", mock
            )
            is None
        )

    def test_gaussian_rotational_constants_none_when_empty(self):
        fake_g16 = MagicMock(spec=Gaussian16Output)
        fake_g16.all_rotational_constants.return_value = []
        mock = make_spec_thermochemistry_mock(file_object=fake_g16)
        assert (
            thermochemistry_cached_value(
                "gaussian_rotational_constants_in_Hz", mock
            )
            is None
        )

    def test_effective_rotational_constants_gaussian_mode_falls_back(self):
        mock = make_spec_thermochemistry_mock(
            molecule=MagicMock(is_monoatomic=False),
            rotational_mode="gaussian",
            gaussian_rotational_constants_in_Hz=None,
            geometry_rotational_constants_in_Hz=np.array([1.0, 2.0]),
        )
        result = thermochemistry_cached_value(
            "effective_rotational_constants_in_Hz", mock
        )
        assert list(result) == [1.0, 2.0]

    def test_effective_rotational_constants_gaussian_mode_succeeds(self):
        mock = make_spec_thermochemistry_mock(
            molecule=MagicMock(is_monoatomic=False),
            rotational_mode="gaussian",
            gaussian_rotational_constants_in_Hz=np.array([1.0, 2.0]),
        )
        result = thermochemistry_cached_value(
            "effective_rotational_constants_in_Hz", mock
        )
        assert list(result) == [1.0, 2.0]

    def test_effective_rotational_constants_unsupported_mode_raises(self):
        mock = make_spec_thermochemistry_mock(
            molecule=MagicMock(is_monoatomic=False),
            rotational_mode="bogus",
        )
        with pytest.raises(ValueError, match="Unsupported rotational"):
            thermochemistry_cached_value(
                "effective_rotational_constants_in_Hz", mock
            )

    def test_effective_rotational_temperatures_none(self):
        mock = make_spec_thermochemistry_mock(
            effective_rotational_constants_in_Hz=None
        )
        assert (
            thermochemistry_cached_value(
                "effective_rotational_temperatures", mock
            )
            is None
        )

    def test_vibrational_frequencies_none_without_freq_job(self):
        mock = make_spec_thermochemistry_mock(
            file_object=MagicMock(freq=False)
        )
        assert Thermochemistry.vibrational_frequencies.fget(mock) is None

    def test_real_frequencies_none_without_vibrational_frequencies(self):
        mock = make_spec_thermochemistry_mock(vibrational_frequencies=None)
        assert Thermochemistry.real_frequencies.fget(mock) is None

    def test_imaginary_frequencies_none_without_vibrational_frequencies(self):
        mock = make_spec_thermochemistry_mock(vibrational_frequencies=None)
        assert Thermochemistry.imaginary_frequencies.fget(mock) is None


class TestThermochemistryNoFrequencyDataPropertyGuards:
    """Every real fixture used elsewhere in this file has vibrational
    frequency data, so the "no frequencies available" (theta/v/derived
    property is None) branch of ~20 downstream properties was never
    exercised. Calls each property's getter directly on a
    MagicMock(spec=Thermochemistry) with only the specific upstream
    attribute it checks set to None, bypassing the need to construct
    a full Thermochemistry from a real (freq-less) output file."""

    def test_vibrational_partition_function_bot_none(self):
        mock = make_spec_thermochemistry_mock(
            vibrational_partition_function_by_mode_bot=None
        )
        assert (
            Thermochemistry.vibrational_partition_function_bot.fget(mock)
            is None
        )

    def test_vibrational_partition_function_v0_none(self):
        mock = make_spec_thermochemistry_mock(
            vibrational_partition_function_by_mode_v0=None
        )
        assert (
            Thermochemistry.vibrational_partition_function_v0.fget(mock)
            is None
        )

    def test_vibrational_entropy_none_without_theta(self):
        mock = make_spec_thermochemistry_mock(theta=None)
        assert Thermochemistry.vibrational_entropy.fget(mock) is None

    def test_zero_point_energy_none_without_theta(self):
        mock = make_spec_thermochemistry_mock(theta=None)
        assert Thermochemistry.zero_point_energy.fget(mock) is None

    def test_vibrational_internal_energy_none_without_theta(self):
        mock = make_spec_thermochemistry_mock(theta=None)
        assert Thermochemistry.vibrational_internal_energy.fget(mock) is None

    def test_vibrational_heat_capacity_none_without_theta(self):
        mock = make_spec_thermochemistry_mock(theta=None)
        assert Thermochemistry.vibrational_heat_capacity.fget(mock) is None

    def test_total_partition_function_none(self):
        mock = make_spec_thermochemistry_mock(
            vibrational_partition_function_v0=None
        )
        assert Thermochemistry.total_partition_function.fget(mock) is None

    def test_total_entropy_none(self):
        mock = make_spec_thermochemistry_mock(vibrational_entropy=None)
        assert Thermochemistry.total_entropy.fget(mock) is None

    def test_total_internal_energy_none(self):
        mock = make_spec_thermochemistry_mock(vibrational_internal_energy=None)
        assert Thermochemistry.total_internal_energy.fget(mock) is None

    def test_total_heat_capacity_none(self):
        mock = make_spec_thermochemistry_mock(vibrational_heat_capacity=None)
        assert Thermochemistry.total_heat_capacity.fget(mock) is None

    def test_calculate_damping_function_none_freq_cutoff(self):
        mock = make_spec_thermochemistry_mock()
        assert Thermochemistry._calculate_damping_function(mock, None) is None

    def test_calculate_damping_function_none_v(self):
        mock = make_spec_thermochemistry_mock(v=None)
        assert Thermochemistry._calculate_damping_function(mock, 100.0) is None

    def test_free_rotor_entropy_none_without_v(self):
        mock = make_spec_thermochemistry_mock(v=None)
        assert Thermochemistry.free_rotor_entropy.fget(mock) is None

    def test_free_rotor_entropy_empty_list_without_bav(self):
        mock = make_spec_thermochemistry_mock(v=[1.0, 2.0], Bav=None)
        assert Thermochemistry.free_rotor_entropy.fget(mock) == []

    def test_rrho_entropy_none_without_theta(self):
        mock = make_spec_thermochemistry_mock(theta=None)
        assert Thermochemistry.rrho_entropy.fget(mock) is None

    def test_rrho_internal_energy_none_without_theta(self):
        mock = make_spec_thermochemistry_mock(theta=None)
        assert Thermochemistry.rrho_internal_energy.fget(mock) is None

    def test_enthalpy_none(self):
        mock = make_spec_thermochemistry_mock(total_internal_energy=None)
        assert Thermochemistry.enthalpy.fget(mock) is None

    def test_qrrho_total_entropy_none(self):
        mock = make_spec_thermochemistry_mock(qrrho_vibrational_entropy=None)
        assert Thermochemistry.qrrho_total_entropy.fget(mock) is None

    def test_entropy_times_temperature_none(self):
        mock = make_spec_thermochemistry_mock(total_entropy=None)
        assert Thermochemistry.entropy_times_temperature.fget(mock) is None

    def test_qrrho_entropy_times_temperature_none(self):
        mock = make_spec_thermochemistry_mock(qrrho_total_entropy=None)
        assert (
            Thermochemistry.qrrho_entropy_times_temperature.fget(mock) is None
        )

    def test_gibbs_free_energy_none(self):
        mock = make_spec_thermochemistry_mock(
            entropy_times_temperature=None, enthalpy=1.0
        )
        assert Thermochemistry.gibbs_free_energy.fget(mock) is None

    def test_qrrho_total_internal_energy_none(self):
        mock = make_spec_thermochemistry_mock(
            qrrho_vibrational_internal_energy=None
        )
        assert Thermochemistry.qrrho_total_internal_energy.fget(mock) is None

    def test_qrrho_enthalpy_none(self):
        mock = make_spec_thermochemistry_mock(qrrho_total_internal_energy=None)
        assert Thermochemistry.qrrho_enthalpy.fget(mock) is None

    def test_qrrho_gibbs_free_energy_none(self):
        mock = make_spec_thermochemistry_mock(
            qrrho_enthalpy=None, qrrho_entropy_times_temperature=1.0
        )
        assert Thermochemistry.qrrho_gibbs_free_energy.fget(mock) is None

    def test_qrrho_gibbs_free_energy_qs_none(self):
        mock = make_spec_thermochemistry_mock(
            qrrho_entropy_times_temperature=None, enthalpy=1.0
        )
        assert Thermochemistry.qrrho_gibbs_free_energy_qs.fget(mock) is None

    def test_qrrho_gibbs_free_energy_qh_none(self):
        mock = make_spec_thermochemistry_mock(
            qrrho_enthalpy=None, entropy_times_temperature=1.0
        )
        assert Thermochemistry.qrrho_gibbs_free_energy_qh.fget(mock) is None


class TestThermochemistryCLI:
    """CLI option-propagation tests for the thermochemistry command."""

    def test_weighted_flag_propagated(
        self,
    ):
        result, settings = run_thermochemistry_and_capture_settings(
            extra_args=["--weighted"]
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.use_weighted_mass is True

    def test_no_weighted_flag_propagated(
        self,
    ):
        result, settings = run_thermochemistry_and_capture_settings(
            extra_args=["--no-weighted"]
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.use_weighted_mass is False

    def test_check_imaginary_frequencies_flag_propagated(
        self,
    ):
        result, settings = run_thermochemistry_and_capture_settings(
            extra_args=["--check-imaginary-frequencies"]
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.check_imaginary_frequencies is True

    def test_no_check_imaginary_frequencies_flag_propagated(
        self,
    ):
        result, settings = run_thermochemistry_and_capture_settings(
            extra_args=["--no-check-imaginary-frequencies"]
        )

        assert result.exit_code == 0, result.output
        assert settings is not None
        assert settings.check_imaginary_frequencies is False

    def test_xtb_output_file_is_accepted(self):
        result, settings = run_thermochemistry_and_capture_settings(
            filename="water_opt/water_opt.out",
            detected_program="xtb",
        )

        assert result.exit_code == 0, result.output
        assert settings is not None

    def test_pyscf_result_gives_the_free_energy_its_reader_reports(
        self, pyscf_benzene_outfolder, tmp_path, monkeypatch
    ):
        """End to end on a real PySCF opt+freq result.

        The reader evaluates thermochemistry with most-abundant isotope
        masses, so the CLI must agree with it under ``--no-weighted``.
        """
        monkeypatch.chdir(tmp_path)
        logfile = os.path.join(
            pyscf_benzene_outfolder, "benzene_gas_phase.out"
        )
        outputfile = tmp_path / "thermo.dat"
        result = CliRunner().invoke(
            thermochemistry,
            ["-f", logfile, "-T", "298.15", "--no-weighted"]
            + ["-o", str(outputfile)],
            obj={},
            catch_exceptions=False,
        )

        assert result.exit_code == 0, result.output
        row = outputfile.read_text(encoding="utf-8").splitlines()[-1].split()
        assert row[0] == "benzene_gas_phase"
        assert float(row[-1]) == pytest.approx(
            PySCFOutput(logfile).gibbs_free_energy, abs=1e-6
        )


class TestThermochemistryCLIFolderOptions:
    """Folder options are wired correctly into the ``thermochemistry`` CLI."""

    def test_directory_with_program_accepted(self, tmp_path):
        """``-d dir -p gaussian -T 298.15`` is accepted without error."""
        result, mock_from_filename = run_thermochemistry_with_directory(
            [
                "-d",
                str(tmp_path),
                "-p",
                "gaussian",
                "-T",
                "298.15",
            ]
        )
        # Add your assertions here
        assert result.exit_code == 0, result.output

    def test_directory_with_filetype_accepted(self, tmp_path):
        """``-d dir -t log -T 298.15`` is accepted without error."""
        result, mock_from_filename = run_thermochemistry_with_directory(
            [
                "-d",
                str(tmp_path),
                "-t",
                "log",
                "-T",
                "298.15",
            ]
        )
        assert result.exit_code == 0, result.output

    def test_directory_without_program_or_filetype_raises(self, tmp_path):
        """``-d dir`` alone (no ``-p`` / ``-t``) is rejected."""
        result, _ = run_thermochemistry_with_directory(
            ["-d", str(tmp_path), "-T", "298.15"],
        )
        assert result.exit_code != 0 or isinstance(
            result.exception, (ValueError, SystemExit)
        )
        error_text = f"{result.exception}\n{result.output}".lower()
        assert (
            "program" in error_text
            or "filetype" in error_text
            or "-p" in error_text
            or "-t" in error_text
        )

    def test_directory_and_filenames_mutually_exclusive(self, tmp_path):
        """Providing both ``-d`` and ``-f`` raises a ``ValueError``."""
        result, _ = run_thermochemistry_with_directory(
            [
                "-d",
                str(tmp_path),
                "-f",
                "dummy.log",
                "-p",
                "gaussian",
                "-T",
                "298.15",
            ],
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "Cannot specify both" in str(result.exception)

    def test_directory_with_unsupported_program_raises(self, tmp_path):
        """``-d dir -p unsupported_prog`` raises a ``ValueError``."""
        result, _ = run_thermochemistry_with_directory(
            [
                "-d",
                str(tmp_path),
                "-p",
                "unsupported_prog",
                "-T",
                "298.15",
            ],
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "Unsupported program" in str(result.exception)

    def test_directory_with_program_calls_from_filename_for_each_file(
        self,
        tmp_path,
        gaussian_co2_opt_outfile,
        gaussian_ozone_opt_outfile,
    ):
        """Each discovered file triggers a ``ThermochemistryJob.from_filename`` call."""
        # copy two gaussian log files to tmp_path so we have 2 discovered files
        mock_files = []
        for i, file in enumerate(
            [gaussian_co2_opt_outfile, gaussian_ozone_opt_outfile]
        ):
            tmp_filepath = os.path.join(str(tmp_path), f"file{i}.log")
            copyfile(file, tmp_filepath)
            mock_files.append(tmp_filepath)

        result, mock_from_filename = run_thermochemistry_with_directory(
            [
                "-d",
                str(tmp_path),
                "-p",
                "gaussian",
                "-T",
                "298.15",
            ],
            mock_files=mock_files,
        )
        assert result.exit_code == 0, result.output
        assert mock_from_filename.call_count == 2

    def test_xtb_parent_directory_discovers_output_files(
        self,
        xtb_water_outfolder,
        mocker,
    ):
        parent_directory = os.path.dirname(xtb_water_outfolder)
        xtb_output = os.path.join(xtb_water_outfolder, "water_ohess.out")

        thermochemistry_module = importlib.import_module(
            "chemsmart.cli.thermochemistry.thermochemistry"
        )
        mock_job = mocker.MagicMock()
        mock_job.label = "water_ohess"
        mock_from_filename = mocker.patch.object(
            thermochemistry_module.ThermochemistryJob,
            "from_filename",
            return_value=mock_job,
        )

        result = CliRunner().invoke(
            thermochemistry_module.thermochemistry,
            [
                "-d",
                parent_directory,
                "-p",
                "xtb",
                "-T",
                "298.15",
                "-o",
                "thermo.dat",
            ],
        )

        assert result.exit_code == 0, result.output
        discovered_files = [
            call.kwargs["filename"]
            for call in mock_from_filename.call_args_list
        ]
        assert xtb_output in discovered_files


class TestThermochemistryRemainingBranches:
    """Covers a handful of remaining branches in Thermochemistry that the
    extensive real-fixture tests elsewhere in this file never reach:
    an infinite rotational constant inside effective_rotational_temperatures,
    non-None real_frequencies, the "unknown entropy_method" fallthrough in
    qrrho_vibrational_entropy, the check_imaginary_frequencies=False skip in
    _compute_thermochemistry, check_frequencies' two error branches, and
    Thermochemistry.__str__. Uses the same MagicMock(spec=Thermochemistry) +
    unbound-method-call pattern established in
    TestThermochemistryFileObjectAndRotationalConstants.
    """

    def test_effective_rotational_temperatures_handles_infinite_constant(
        self,
    ):
        mock = make_spec_thermochemistry_mock(
            effective_rotational_constants_in_Hz=np.array([1e10, np.inf, 2e10])
        )
        result = thermochemistry_cached_value(
            "effective_rotational_temperatures", mock
        )
        assert result[1] == np.inf
        assert np.isfinite(result[0])
        assert np.isfinite(result[2])

    def test_real_frequencies_filters_negative_values(self):
        mock = make_spec_thermochemistry_mock(
            vibrational_frequencies=[-50.0, 100.0, 200.0, -10.0]
        )
        result = Thermochemistry.real_frequencies.fget(mock)
        assert result == [100.0, 200.0]

    def test_qrrho_vibrational_entropy_unknown_method_returns_zero(self):
        """Real bug: if entropy_method is left at its default None (or set
        to any value other than "grimme"/"truhlar") while s_freq_cutoff is
        set, qrrho_vibrational_entropy silently returns 0.0 instead of
        raising or warning. See BUGS_FOUND.md for details."""
        mock = make_spec_thermochemistry_mock(
            s_freq_cutoff=100.0,
            v=[1e13, 2e13, 3e13],
            entropy_method=None,
        )
        result = Thermochemistry.qrrho_vibrational_entropy.fget(mock)
        assert result == 0

    def test_compute_thermochemistry_skips_check_when_disabled(self):
        mock = make_spec_thermochemistry_mock(
            check_imaginary_frequencies=False,
            filename="/tmp/some_structure.log",
            energy_units="hartree",
        )
        mock.convert_energy_units.return_value = (1, 2, 3, 4, 5, 6, 7, 8)
        result = Thermochemistry._compute_thermochemistry(mock)
        assert result == ("some_structure", 1, 2, 3, 4, 5, 6, 7, 8)
        mock.check_frequencies.assert_not_called()

    def test_check_frequencies_ts_with_multiple_imaginary_raises(self):
        mock = make_spec_thermochemistry_mock(
            imaginary_frequencies=[-10.0, -20.0],
            jobtype="ts",
            filename="ts.log",
        )
        with pytest.raises(
            ValueError, match="Invalid number of imaginary frequencies"
        ):
            Thermochemistry.check_frequencies(mock)

    def test_check_frequencies_non_ts_with_imaginary_raises(self):
        mock = make_spec_thermochemistry_mock(
            imaginary_frequencies=[-10.0],
            jobtype="opt",
            filename="opt.log",
        )
        with pytest.raises(ValueError, match="Invalid geometry optimization"):
            Thermochemistry.check_frequencies(mock)

    def test_str_representation_of_thermochemistry(
        self, gaussian_singlet_opt_outfile
    ):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
        )
        text = str(thermochem)
        assert "Thermochemistry Results for" in text
        assert "Temperature: 298.15 K" in text
        assert "Pressure: 1.0 atm" in text
        assert "Most Abundant Masses" in text
        assert "Energy Unit: hartree" in text

    def test_str_representation_with_concentration_and_weighted_mass(
        self, gaussian_singlet_opt_outfile
    ):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            concentration=1.0,
            use_weighted_mass=True,
        )
        text = str(thermochem)
        assert "Concentration: 1.0 mol/L" in text
        assert "Natural Abundance Weighted Masses" in text


class TestConvertEnergyUnitsBranches:
    """convert_energy_units' four s_freq_cutoff/h_freq_cutoff combinations
    were only ever exercised via the "neither" (default) combination in
    TestThermochemistryBatchMode -- no test called compute_thermochemistry()
    /convert_energy_units() with s_freq_cutoff and/or h_freq_cutoff set."""

    def test_both_cutoffs_set(self, gaussian_singlet_opt_outfile):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            s_freq_cutoff=100,
            h_freq_cutoff=100,
            entropy_method="grimme",
        )
        result = thermochem.convert_energy_units()
        assert result[-1] is not None
        assert np.isclose(
            result[-1],
            thermochem.qrrho_gibbs_free_energy * joule_per_mol_to_hartree,
        )

    def test_s_freq_cutoff_only(self, gaussian_singlet_opt_outfile):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )
        result = thermochem.convert_energy_units()
        assert result[-1] is not None
        assert np.isclose(
            result[-1],
            thermochem.qrrho_gibbs_free_energy_qs * joule_per_mol_to_hartree,
        )

    def test_h_freq_cutoff_only(self, gaussian_singlet_opt_outfile):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            h_freq_cutoff=100,
        )
        result = thermochem.convert_energy_units()
        assert result[-1] is not None
        assert np.isclose(
            result[-1],
            thermochem.qrrho_gibbs_free_energy_qh * joule_per_mol_to_hartree,
        )


class TestLogResultsToFileHeaderAndRowBranches:
    """build_header()/build_row() inside log_results_to_file adapt their
    column layout depending on which of s_freq_cutoff/h_freq_cutoff are
    set, and whether concentration vs pressure is in use. No existing test
    ever called log_results_to_file with s_freq_cutoff and/or h_freq_cutoff
    set, or with concentration set, so those branches were never
    exercised; nor was the all-None "NO FREQ INFO" placeholder row, nor
    the default (auto-derived) outputfile path."""

    def test_both_cutoffs_and_concentration_grimme(
        self, gaussian_singlet_opt_outfile, tmp_path
    ):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            concentration=1.0,
            s_freq_cutoff=100,
            h_freq_cutoff=100,
            entropy_method="grimme",
        )
        result = thermochem.compute_thermochemistry()
        outputfile = os.path.join(str(tmp_path), "both.dat")
        thermochem.log_results_to_file(*result, outputfile=outputfile)

        with open(outputfile, encoding="utf-8") as f:
            content = f.read()

        assert "Concentration: 1.0 mol/L" in content
        assert "Entropy Frequency Cut-off:" in content
        assert "Enthalpy Frequency Cut-off:" in content
        assert "Damping Function Exponent:" in content
        assert "Grimme's quasi-RRHO entropy" in content
        assert "Head-Gordon's quasi-RRHO enthalpy" in content
        assert "Chai and Head-Gordon" in content
        assert "qh-H" in content
        assert "T.qh-S" in content
        assert "qh-G(T)" in content

    def test_s_freq_cutoff_only_truhlar(
        self, gaussian_singlet_opt_outfile, tmp_path
    ):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            s_freq_cutoff=100,
            entropy_method="truhlar",
        )
        result = thermochem.compute_thermochemistry()
        outputfile = os.path.join(str(tmp_path), "s_only.dat")
        thermochem.log_results_to_file(*result, outputfile=outputfile)

        with open(outputfile, encoding="utf-8") as f:
            content = f.read()

        assert "Entropy Frequency Cut-off:" in content
        assert "Enthalpy Frequency Cut-off:" not in content
        assert "Truhlar's quasi-RRHO entropy" in content
        assert "Head-Gordon's quasi-RRHO enthalpy" not in content
        assert "qh-H" not in content
        assert "T.qh-S" in content
        assert "qh-G(T)" in content

    def test_h_freq_cutoff_only(self, gaussian_singlet_opt_outfile, tmp_path):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile,
            temperature=298.15,
            h_freq_cutoff=100,
        )
        result = thermochem.compute_thermochemistry()
        outputfile = os.path.join(str(tmp_path), "h_only.dat")
        thermochem.log_results_to_file(*result, outputfile=outputfile)

        with open(outputfile, encoding="utf-8") as f:
            content = f.read()

        assert "Enthalpy Frequency Cut-off:" in content
        assert "Entropy Frequency Cut-off:" not in content
        assert "Head-Gordon's quasi-RRHO enthalpy" in content
        assert "Grimme's quasi-RRHO entropy" not in content
        assert "Truhlar's quasi-RRHO entropy" not in content
        assert "qh-H" in content
        assert "T.qh-S" not in content
        assert "qh-G(T)" in content

    def test_all_none_writes_no_freq_placeholder(
        self, gaussian_singlet_opt_outfile, tmp_path
    ):
        thermochem = Thermochemistry(
            filename=gaussian_singlet_opt_outfile, temperature=298.15
        )
        outputfile = os.path.join(str(tmp_path), "none.dat")
        thermochem.log_results_to_file(
            "no_freq_structure",
            -100.0,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            outputfile=outputfile,
        )
        with open(outputfile, encoding="utf-8") as f:
            content = f.read()
        assert "NO FREQ INFO" in content
        assert "no_freq_structure" in content

    def test_default_outputfile_derived_from_filename(
        self, gaussian_singlet_opt_outfile, tmp_path
    ):
        copied = os.path.join(str(tmp_path), "copy_of_singlet.log")
        copyfile(gaussian_singlet_opt_outfile, copied)
        thermochem = Thermochemistry(filename=copied, temperature=298.15)
        result = thermochem.compute_thermochemistry()
        thermochem.log_results_to_file(*result)

        expected_outputfile = os.path.splitext(copied)[0] + ".dat"
        assert os.path.exists(expected_outputfile)


class TestBoltzmannJobConstruction:
    def test_label_actually_derives_from_filename_not_files(
        self, gaussian_co2_opt_outfile
    ):
        """The boltzmann-specific "common prefix of ``files``" label logic
        in ``BoltzmannAverageThermochemistryJob.__init__`` is dead code in
        practice: ``ThermochemistryJob.__init__`` (called first via
        ``super().__init__``) already derives ``self.label`` from
        ``filename`` whenever one is given, so the child's own
        ``if self.label is None`` branch never fires as long as the
        (mandatory, see docstring) ``filename`` is supplied."""
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["conformer_c1.log", "conformer_c2.log"],
            energy_type="gibbs",
        )
        assert job.label == "co2"

    def test_custom_label_preserved(self, gaussian_co2_opt_outfile):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="my_boltzmann_job",
        )
        assert job.label == "my_boltzmann_job"

    def test_default_energy_type_is_gibbs(self, gaussian_co2_opt_outfile):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="x",
        )
        assert job.energy_type == "gibbs"

    def test_settings_class_returns_expected_type(self):
        assert (
            BoltzmannAverageThermochemistryJob.settings_class()
            is ThermochemistryJobSettings
        )


class TestBoltzmannJobPaths:
    def test_inputfile_is_absolute_path(self, gaussian_co2_opt_outfile):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="x",
        )
        assert job.inputfile == os.path.abspath(gaussian_co2_opt_outfile)

    def test_inputfile_none_when_no_filename(self):
        job = BoltzmannAverageThermochemistryJob.__new__(
            BoltzmannAverageThermochemistryJob
        )
        job.filename = None
        assert job.inputfile is None

    def test_outputfile_and_errfile_use_label(self, gaussian_co2_opt_outfile):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="my_boltzmann_job",
        )
        assert job.outputfile == os.path.join(
            job.folder, "my_boltzmann_job_boltzmann.dat"
        )
        assert job.errfile == os.path.join(
            job.folder, "my_boltzmann_job_boltzmann.err"
        )


class TestBoltzmannJobFromFiles:
    def test_from_files_requires_filename_workaround(self):
        """Demonstrates the underlying bug (see BUGS_FOUND.md #1):
        ``from_files`` alone (as used by the CLI) crashes because no
        ``filename`` is ever supplied. ``ThermochemistryJob.__init__``
        now guards against this explicitly, so the crash is a clear
        ``ValueError`` rather than the previous confusing
        ``AttributeError``, but the CLI still never passes ``filename``."""
        with pytest.raises(ValueError, match="'filename' must be provided"):
            BoltzmannAverageThermochemistryJob.from_files(
                files=["a.log", "b.log"]
            )

    def test_from_files_builds_job_with_explicit_filename(
        self, gaussian_co2_opt_outfile
    ):
        mock_jobrunner = MagicMock()
        job = BoltzmannAverageThermochemistryJob.from_files(
            files=["a.log", "b.log"],
            filename=gaussian_co2_opt_outfile,
            jobrunner=mock_jobrunner,
        )
        assert isinstance(job, BoltzmannAverageThermochemistryJob)
        assert job.files == ["a.log", "b.log"]
        assert job.jobrunner is mock_jobrunner

    def test_from_files_creates_jobrunner_when_not_given(
        self, gaussian_co2_opt_outfile
    ):
        mock_runner_instance = MagicMock()
        with patch(
            "chemsmart.jobs.runner.JobRunner.from_job",
            return_value=mock_runner_instance,
        ) as mock_from_job:
            job = BoltzmannAverageThermochemistryJob.from_files(
                files=["a.log", "b.log"],
                filename=gaussian_co2_opt_outfile,
            )

        mock_from_job.assert_called_once()
        assert job.jobrunner is mock_runner_instance


class TestBoltzmannJobCompute:
    def test_compute_requires_files(self, gaussian_co2_opt_outfile):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile, files=None, label="x"
        )
        with pytest.raises(ValueError, match="No input file provided"):
            job.compute_boltzmann_averages()

    def test_compute_calls_analysis_and_logs_results(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="x",
        )
        job.settings.outputfile = str(tmp_path / "out.dat")

        mock_thermo = MagicMock()
        mock_thermo.compute_boltzmann_averages.return_value = (
            "structure",
            -100.0,
            0.01,
            -99.9,
            -99.9,
            -0.02,
            -0.02,
            -99.92,
            -99.92,
        )
        with patch(
            "chemsmart.analysis.thermochemistry.BoltzmannAverageThermochemistry",
            return_value=mock_thermo,
        ) as mock_cls:
            job.compute_boltzmann_averages()

        mock_cls.assert_called_once()
        assert mock_cls.call_args.kwargs["files"] == ["a.log", "b.log"]
        mock_thermo.compute_boltzmann_averages.assert_called_once()
        mock_thermo.log_results_to_file.assert_called_once()

    def test_compute_defaults_outputfile_when_unset(
        self, gaussian_co2_opt_outfile
    ):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="x",
        )
        assert job.settings.outputfile is None

        mock_thermo = MagicMock()
        mock_thermo.compute_boltzmann_averages.return_value = (
            "structure",
            -100.0,
            0.01,
            -99.9,
            -99.9,
            -0.02,
            -0.02,
            -99.92,
            -99.92,
        )
        with patch(
            "chemsmart.analysis.thermochemistry.BoltzmannAverageThermochemistry",
            return_value=mock_thermo,
        ):
            job.compute_boltzmann_averages()

        assert job.settings.outputfile == job.outputfile

    def test_compute_reraises_on_failure(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        job = BoltzmannAverageThermochemistryJob(
            filename=gaussian_co2_opt_outfile,
            files=["a.log", "b.log"],
            label="x",
        )
        job.settings.outputfile = str(tmp_path / "out.dat")

        with patch(
            "chemsmart.analysis.thermochemistry.BoltzmannAverageThermochemistry",
            side_effect=RuntimeError("boom"),
        ):
            with pytest.raises(RuntimeError, match="boom"):
                job.compute_boltzmann_averages()


class TestMissingFrequencies:
    """Outputs that end normally, but have no frequencies."""

    def test_requested_but_missing(self, fe2_quintet_output, tmp_path):
        """ORCA was asked for ``Opt Freq``, but wrote no frequencies."""
        analysis = Thermochemistry(fe2_quintet_output, temperature=298.15)
        assert analysis.file_object.freq
        assert analysis.vibrational_frequencies is None
        assert analysis.zero_point_energy is None

        output = tmp_path / "fe2.dat"
        result = CliRunner().invoke(
            thermochemistry,
            ["-f", fe2_quintet_output, "-T", "298.15", "-o", str(output)],
            obj={},
        )
        assert result.exit_code == 0, result.output
        text = output.read_text(encoding="utf-8")
        assert "[NO FREQ INFO] Thermochemistry skipped" in text

    def test_single_atom_does_not_vibrate(self, gaussian_he_opt_outfile):
        analysis = Thermochemistry(gaussian_he_opt_outfile, temperature=298.15)
        assert analysis.vibrational_frequencies == []
        assert analysis.zero_point_energy == 0


class TestBoltzmannCommandErrors:
    """The command gives a plain message for files that it cannot use."""

    @staticmethod
    def run(*filenames, options=()):
        args = [arg for name in filenames for arg in ("-f", name)]
        return CliRunner().invoke(
            thermochemistry,
            [*args, "-T", "298.15", *options, "boltzmann"],
            obj={},
        )

    def test_imaginary_frequencies(
        self, gaussian_co2_opt_outfile, gaussian_co2_imaginary_outfile, caplog
    ):
        files = (gaussian_co2_opt_outfile, gaussian_co2_imaginary_outfile)
        result = self.run(*files)
        assert result.exit_code == 1
        assert isinstance(result.exception, SystemExit)  # no traceback
        assert "Error: Cannot average: 1 of 2 files has" in result.output
        assert "--no-check-imaginary-frequencies" in result.output
        # the good file, which comes first, is not blamed
        assert gaussian_co2_opt_outfile not in result.output
        assert "Error processing" not in caplog.text

    def test_imaginary_frequencies_can_be_allowed(
        self,
        gaussian_co2_opt_outfile,
        gaussian_co2_imaginary_outfile,
        tmp_path,
    ):
        output = tmp_path / "average.dat"
        result = self.run(
            gaussian_co2_opt_outfile,
            gaussian_co2_imaginary_outfile,
            options=["--no-check-imaginary-frequencies", "-o", str(output)],
        )
        assert result.exit_code == 0, result.output
        assert "_boltzmann_avg_by_gibbs" in output.read_text(encoding="utf-8")

    def test_electronic_degeneracy_is_used(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        """A degeneracy of 4 raises the entropy by R ln 4."""
        ts = {}
        for degeneracy in ("1", "4"):
            output = tmp_path / f"{degeneracy}.dat"
            result = self.run(
                gaussian_co2_opt_outfile,
                options=[
                    "--electronic-degeneracy",
                    degeneracy,
                    "-o",
                    str(output),
                ],
            )
            assert result.exit_code == 0, result.output
            line = [
                line
                for line in output.read_text(encoding="utf-8").splitlines()
                if "_boltzmann_avg_by_gibbs" in line
            ][-1]
            ts[degeneracy] = float(line.split()[4])
        expected = 8.314462618 * 298.15 * np.log(4) / 2625499.64
        assert ts["4"] - ts["1"] == pytest.approx(expected, abs=2e-6)

    def test_option_is_suggested_only_if_it_helps(
        self, gaussian_co2_opt_outfile, gaussian_co2_unfinished_outfile
    ):
        result = self.run(
            gaussian_co2_opt_outfile, gaussian_co2_unfinished_outfile
        )
        assert result.exit_code == 1
        assert "did not terminate normally" in result.output
        assert "--no-check-imaginary-frequencies" not in result.output

    def test_unexpected_errors_keep_their_traceback(
        self, gaussian_co2_opt_outfile
    ):
        with patch.object(
            BoltzmannAverageThermochemistry,
            "_compute_boltzmann_averages",
            side_effect=ValueError("a bug"),
        ):
            result = self.run(gaussian_co2_opt_outfile)
        assert str(result.exception) == "a bug"


class TestBoltzmannAverageThermochemistry:
    """BoltzmannAverageThermochemistry.__init__'s validation branches,
    compute_boltzmann_averages' check_imaginary_frequencies skip, the
    s/h freq cutoff combinations inside _compute_boltzmann_averages, and a
    few boltzmann_* properties/__str__ that no existing real-fixture test
    happens to exercise directly.
    """

    def test_empty_files_raises_value_error(self):
        with pytest.raises(ValueError, match="List of files cannot be empty"):
            BoltzmannAverageThermochemistry(files=[], temperature=298.15)

    def test_unparseable_molecule_raises_value_error(
        self, gaussian_singlet_opt_outfile, tmp_path, write_tmp_file
    ):
        empty_file = write_tmp_file("empty.log", "")
        with pytest.raises(
            ValueError,
            match="empty.log: could not be read",
        ):
            BoltzmannAverageThermochemistry(
                files=[gaussian_singlet_opt_outfile, empty_file],
                temperature=298.15,
            )

    def test_all_unusable_files_are_reported_together(
        self,
        gaussian_co2_opt_outfile,
        gaussian_co2_imaginary_outfile,
        gaussian_co2_miscounted_outfile,
        gaussian_co2_unfinished_outfile,
    ):
        miscounted = gaussian_co2_miscounted_outfile(3)
        files = [
            gaussian_co2_imaginary_outfile,
            gaussian_co2_opt_outfile,
            gaussian_co2_unfinished_outfile,
            miscounted,
        ]
        with pytest.raises(ThermochemistryError) as error:
            BoltzmannAverageThermochemistry(files, temperature=298.15)
        lines = str(error.value).splitlines()
        assert lines[0] == "Cannot average: 3 of 4 files have problems."
        assert lines[1].startswith(
            f"  {gaussian_co2_imaginary_outfile}: imaginary frequencies in a "
            "geometry optimization (-"
        )
        assert lines[2:] == [
            f"  {gaussian_co2_unfinished_outfile}: "
            "did not terminate normally",
            f"  {miscounted}: 12 frequencies for 3 atoms, but 4 are expected",
            "Fix or leave out these files.",
        ]
        assert error.value.has_imaginary_frequencies

    @pytest.mark.parametrize("energy_type", ["gibbs", "electronic"])
    def test_files_without_frequencies_are_reported(
        self,
        gaussian_acetone_opt_outfile,
        fe2_quintet_output,
        gaussian_co2_opt_outfile,
        gaussian_he_opt_outfile,
        energy_type,
    ):
        """Without a zero-point energy, a file would get all the weight.

        The first file did not ask for frequencies, and the second did.
        The different molecules are reported at the same time.
        """
        files = [
            gaussian_acetone_opt_outfile,
            fe2_quintet_output,
            gaussian_co2_opt_outfile,
            gaussian_he_opt_outfile,
        ]
        with pytest.raises(ThermochemistryError) as error:
            BoltzmannAverageThermochemistry(
                files, energy_type=energy_type, temperature=298.15
            )
        assert str(error.value) == (
            "Cannot average: 2 of 4 files have problems.\n"
            f"  {gaussian_acetone_opt_outfile}: has no frequencies\n"
            f"  {fe2_quintet_output}: has no frequencies\n"
            "All files must contain the same molecular structure, but there "
            f"is CO2 in {gaussian_co2_opt_outfile} and He in "
            f"{gaussian_he_opt_outfile}.\n"
            "Fix or leave out these files."
        )

    def test_single_atom_can_be_averaged(self, gaussian_he_opt_outfile):
        average = BoltzmannAverageThermochemistry(
            [gaussian_he_opt_outfile], temperature=298.15
        )
        single = Thermochemistry(gaussian_he_opt_outfile, temperature=298.15)
        average.compute_boltzmann_averages()
        assert average.boltzmann_gibbs_free_energy == pytest.approx(
            single.gibbs_free_energy
        )

    def test_transition_state_with_extra_imaginary_frequency(
        self, gaussian_conformer1_outfile
    ):
        """The reason gives the number, which should be one for a TS."""
        frequencies = [-500.0, -20.0, 100.0]
        with (
            patch.object(Gaussian16Output, "jobtype", "ts"),
            patch.object(
                Gaussian16Output, "vibrational_frequencies", frequencies
            ),
            pytest.raises(ThermochemistryError) as error,
        ):
            Thermochemistry(gaussian_conformer1_outfile, temperature=298.15)
        assert error.value.reason == (
            "2 imaginary frequencies in a transition state, which should have "
            "one (-500.0, -20.0 cm^-1)"
        )

    def test_mismatched_formulae_raises_value_error(
        self, gaussian_singlet_opt_outfile, gaussian_triplet_opt_outfile
    ):
        with pytest.raises(
            ValueError,
            match="All files must contain the same molecular structure",
        ):
            BoltzmannAverageThermochemistry(
                files=[
                    gaussian_singlet_opt_outfile,
                    gaussian_triplet_opt_outfile,
                ],
                temperature=298.15,
            )

    def test_invalid_energy_type_raises_value_error(
        self, gaussian_conformer1_outfile, gaussian_conformer2_outfile
    ):
        with pytest.raises(
            ValueError, match="energy_type must be 'electronic' or 'gibbs'"
        ):
            BoltzmannAverageThermochemistry(
                files=[
                    gaussian_conformer1_outfile,
                    gaussian_conformer2_outfile,
                ],
                temperature=298.15,
                energy_type="bogus",
            )

    def test_compute_boltzmann_averages_skips_check_when_disabled(
        self, gaussian_conformer1_outfile, gaussian_conformer2_outfile
    ):
        boltzmann = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
            check_imaginary_frequencies=False,
        )
        result = boltzmann.compute_boltzmann_averages()
        assert result[0].endswith("_boltzmann_avg_by_gibbs")

    def test_gibbs_weighting_h_freq_cutoff_only(
        self, gaussian_conformer1_outfile, gaussian_conformer2_outfile
    ):
        boltzmann = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
            h_freq_cutoff=100,
            energy_type="gibbs",
        )
        boltzmann.compute_boltzmann_averages()
        assert boltzmann.boltzmann_qrrho_gibbs_free_energy is not None

    def test_gibbs_weighting_no_cutoffs(
        self, gaussian_conformer1_outfile, gaussian_conformer2_outfile
    ):
        boltzmann = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
            energy_type="gibbs",
        )
        boltzmann.compute_boltzmann_averages()
        assert boltzmann.boltzmann_gibbs_free_energy is not None
        assert boltzmann.boltzmann_qrrho_gibbs_free_energy is None

    def test_compute_boltzmann_averages_raises_when_energy_missing(self):
        mock_thermo = MagicMock(spec=Thermochemistry)
        mock_thermo.gibbs_free_energy = None
        mock_thermo.filename = "bad.log"
        mock = MagicMock(spec=BoltzmannAverageThermochemistry)
        mock.temperature = 298.15
        mock.thermochemistries = [mock_thermo]
        mock.energy_type = "gibbs"
        mock.s_freq_cutoff = None
        mock.h_freq_cutoff = None
        with pytest.raises(ValueError, match="not available for file"):
            BoltzmannAverageThermochemistry._compute_boltzmann_averages(mock)

    def test_boltzmann_entropy_properties(
        self, gaussian_conformer1_outfile, gaussian_conformer2_outfile
    ):
        boltzmann = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
            s_freq_cutoff=100,
            entropy_method="grimme",
        )
        boltzmann.compute_boltzmann_averages()
        assert boltzmann.boltzmann_entropy is not None
        assert boltzmann.boltzmann_qrrho_entropy is not None

    def test_str_representation(
        self, gaussian_conformer1_outfile, gaussian_conformer2_outfile
    ):
        boltzmann = BoltzmannAverageThermochemistry(
            files=[gaussian_conformer1_outfile, gaussian_conformer2_outfile],
            temperature=298.15,
        )
        boltzmann.compute_boltzmann_averages()
        text = str(boltzmann)
        assert "Boltzmann-Averaged Thermochemistry" in text
        assert "Temperature: 298.15 K" in text
        assert "Gibbs Free Energy:" in text


class TestThermochemistryJobConstruction:
    def test_rejects_unsupported_file_extension(self):
        with pytest.raises(ValueError, match="Unsupported file extension"):
            ThermochemistryJob(filename="molecule.txt")

    def test_rejects_invalid_settings_type(self, gaussian_co2_opt_outfile):
        with pytest.raises(ValueError, match="Settings must be instance"):
            ThermochemistryJob(
                filename=gaussian_co2_opt_outfile, settings="not-a-settings"
            )

    def test_rejects_invalid_molecule_type(self, gaussian_co2_opt_outfile):
        with pytest.raises(ValueError, match="Molecule must be instance"):
            ThermochemistryJob(
                filename=gaussian_co2_opt_outfile, molecule="not-a-molecule"
            )

    def test_label_defaults_to_filename_stem(self, gaussian_co2_opt_outfile):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        assert job.label == "co2"

    def test_default_settings_used_when_none_given(
        self, gaussian_co2_opt_outfile
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        assert isinstance(job.settings, ThermochemistryJobSettings)

    def test_settings_from_dict_forwards_keys(self):
        settings = ThermochemistryJobSettings.from_dict(
            {"temperature": 350.0, "pressure": 2.0, "energy_units": "kcal/mol"}
        )
        assert isinstance(settings, ThermochemistryJobSettings)
        assert settings.temperature == 350.0
        assert settings.pressure == 2.0
        assert settings.energy_units == "kcal/mol"

    def test_settings_class_returns_expected_type(self):
        assert (
            ThermochemistryJob.settings_class() is ThermochemistryJobSettings
        )


class TestThermochemistryJobPaths:
    def test_inputfile_is_absolute_path(self, gaussian_co2_opt_outfile):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        assert job.inputfile == os.path.abspath(gaussian_co2_opt_outfile)

    def test_inputfile_none_when_no_filename(self):
        job = ThermochemistryJob.__new__(ThermochemistryJob)
        job.filename = None
        assert job.inputfile is None

    def test_outputfile_and_errfile_use_label_and_folder(
        self, gaussian_co2_opt_outfile
    ):
        job = ThermochemistryJob(
            filename=gaussian_co2_opt_outfile, label="my_label"
        )
        assert job.outputfile == os.path.join(job.folder, "my_label.dat")
        assert job.errfile == os.path.join(job.folder, "my_label.err")


class TestThermochemistryJobCompletion:
    def test_job_is_complete_false_when_missing(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        job.settings.outputfile = str(tmp_path / "does_not_exist.dat")
        assert job._job_is_complete() is False

    def test_job_is_complete_true_when_present(
        self, gaussian_co2_opt_outfile, tmp_path, write_tmp_file
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        outfile = write_tmp_file("exists.dat", "done")
        job.settings.outputfile = outfile
        assert job._job_is_complete() is True

    def test_output_returns_none_when_missing(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        job.settings.outputfile = str(tmp_path / "missing.dat")
        assert job._output() is None

    def test_output_returns_abspath_when_present(
        self, gaussian_co2_opt_outfile, tmp_path, write_tmp_file
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        outfile = write_tmp_file("present.dat", "done")
        job.settings.outputfile = outfile
        assert job._output() == os.path.abspath(outfile)


class TestThermochemistryJobRun:
    def test_run_delegates_to_jobrunner(self, gaussian_co2_opt_outfile):
        mock_runner = MagicMock()
        job = ThermochemistryJob(
            filename=gaussian_co2_opt_outfile, jobrunner=mock_runner
        )
        job._run()
        mock_runner.run.assert_called_once_with(job)


class TestThermochemistryJobBackupFiles:
    def test_backup_files_uses_backup_folder_and_outputfile(
        self, gaussian_co2_opt_outfile
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        with (
            patch.object(
                job, "_create_backup_folder_name", return_value="bk1"
            ) as mock_folder,
            patch.object(job, "backup_file") as mock_backup,
        ):
            job._backup_files()

        mock_folder.assert_called_once_with()
        mock_backup.assert_called_once_with(job.outputfile, folder="bk1")


class TestThermochemistryJobComputeAndShow:
    def test_compute_thermochemistry_requires_filename(self):
        """See BUGS_FOUND.md #36: compute_thermochemistry's docstring
        claims it raises ValueError for a missing filename, but that
        check now lives entirely in __init__ (filename is guaranteed
        non-None by the time compute_thermochemistry runs), so this
        exercises the real, reachable guard instead."""
        with pytest.raises(ValueError, match="'filename' must be provided"):
            ThermochemistryJob(filename=None)

    def test_compute_thermochemistry_calls_analysis_and_logs_results(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        job.settings.outputfile = str(tmp_path / "out.dat")

        mock_thermo = MagicMock()
        mock_thermo.compute_thermochemistry.return_value = (
            "structure",
            -100.0,
            0.01,
            -99.9,
            -99.9,
            -0.02,
            -0.02,
            -99.92,
            -99.92,
        )
        with patch(
            "chemsmart.jobs.thermochemistry.job.thermochemistry_from_file",
            return_value=mock_thermo,
        ) as mock_cls:
            job.compute_thermochemistry()

        mock_cls.assert_called_once()
        mock_thermo.compute_thermochemistry.assert_called_once()
        mock_thermo.log_results_to_file.assert_called_once()

    def test_compute_thermochemistry_defaults_outputfile_when_unset(
        self, gaussian_co2_opt_outfile
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        assert job.settings.outputfile is None

        mock_thermo = MagicMock()
        mock_thermo.compute_thermochemistry.return_value = (
            "structure",
            -100.0,
            0.01,
            -99.9,
            -99.9,
            -0.02,
            -0.02,
            -99.92,
            -99.92,
        )
        with patch(
            "chemsmart.jobs.thermochemistry.job.thermochemistry_from_file",
            return_value=mock_thermo,
        ):
            job.compute_thermochemistry()

        assert job.settings.outputfile == job.outputfile

    def test_compute_thermochemistry_reraises_on_failure(
        self, gaussian_co2_opt_outfile, tmp_path
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        job.settings.outputfile = str(tmp_path / "out.dat")

        with patch(
            "chemsmart.jobs.thermochemistry.job.thermochemistry_from_file",
            side_effect=RuntimeError("parse failed"),
        ):
            with pytest.raises(RuntimeError, match="parse failed"):
                job.compute_thermochemistry()

    def test_show_results_prints_output_file_contents(
        self, gaussian_co2_opt_outfile, tmp_path, capsys, write_tmp_file
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        outfile = write_tmp_file(
            "results.dat", "some thermochemistry results\n"
        )
        job.settings.outputfile = outfile

        job.show_results()

        captured = capsys.readouterr()
        assert "some thermochemistry results" in captured.out

    def test_show_results_no_op_when_outputfile_missing(
        self, gaussian_co2_opt_outfile, tmp_path, capsys
    ):
        job = ThermochemistryJob(filename=gaussian_co2_opt_outfile)
        job.settings.outputfile = str(tmp_path / "missing.dat")

        job.show_results()

        captured = capsys.readouterr()
        assert captured.out == ""


class TestThermochemistryJobFromFilename:
    def test_from_filename_reads_molecule_and_builds_job(
        self, gaussian_co2_opt_outfile
    ):
        mock_jobrunner = MagicMock()
        job = ThermochemistryJob.from_filename(
            filename=gaussian_co2_opt_outfile, jobrunner=mock_jobrunner
        )
        assert isinstance(job, ThermochemistryJob)
        assert job.filename == gaussian_co2_opt_outfile
        assert job.jobrunner is mock_jobrunner
        assert job.label == "co2"

    def test_from_filename_creates_jobrunner_when_not_given(
        self, gaussian_co2_opt_outfile
    ):
        mock_runner_instance = MagicMock()
        with patch(
            "chemsmart.jobs.runner.JobRunner.from_job",
            return_value=mock_runner_instance,
        ) as mock_from_job:
            job = ThermochemistryJob.from_filename(
                filename=gaussian_co2_opt_outfile
            )

        mock_from_job.assert_called_once()
        assert job.jobrunner is mock_runner_instance

    def test_from_filename_uses_explicit_settings(
        self, gaussian_co2_opt_outfile
    ):
        mock_jobrunner = MagicMock()
        settings = ThermochemistryJobSettings(temperature=350.0)
        job = ThermochemistryJob.from_filename(
            filename=gaussian_co2_opt_outfile,
            settings=settings,
            jobrunner=mock_jobrunner,
        )
        assert job.settings.temperature == 350.0

    def test_from_filename_uses_explicit_label(self, gaussian_co2_opt_outfile):
        mock_jobrunner = MagicMock()
        job = ThermochemistryJob.from_filename(
            filename=gaussian_co2_opt_outfile,
            label="custom_label",
            jobrunner=mock_jobrunner,
        )
        assert job.label == "custom_label"


class TestThermochemistryJobRunnerSetup:
    def test_defaults_scratch_to_false(self, pbs_server):
        runner = ThermochemistryJobRunner(server=pbs_server)
        assert runner.scratch is False

    def test_prerun_sets_up_job_directory_paths(
        self, thermo_job, thermochemistry_jobrunner
    ):
        runner = thermochemistry_jobrunner
        runner._prerun(thermo_job)

        assert runner.running_directory == thermo_job.folder
        assert runner.job_inputfile == os.path.abspath(thermo_job.inputfile)
        assert runner.job_outputfile == os.path.abspath(thermo_job.outputfile)
        assert runner.job_errfile == os.path.abspath(thermo_job.errfile)

    def test_prerun_sets_up_scratch_directory_paths(
        self, pbs_server, thermo_job, tmp_path
    ):
        scratch_dir = tmp_path / "scratch"
        runner = ThermochemistryJobRunner(
            server=pbs_server, scratch=True, scratch_dir=str(scratch_dir)
        )
        runner._prerun(thermo_job)

        expected_dir = os.path.join(
            str(scratch_dir), thermo_job.execution_name
        )
        assert runner.running_directory == expected_dir
        assert os.path.isdir(expected_dir)
        assert runner.job_inputfile.startswith(expected_dir)
        assert runner.job_outputfile.endswith("co2_thermo.dat")
        assert runner.job_errfile.endswith("co2_thermo.err")

    def test_get_command_and_executable_are_none(
        self, thermo_job, thermochemistry_jobrunner
    ):
        runner = thermochemistry_jobrunner
        assert runner._get_command(thermo_job) is None
        assert runner._get_executable() is None

    def test_run_is_a_no_op(self, thermochemistry_jobrunner):
        runner = thermochemistry_jobrunner
        # Should not raise regardless of the "process" passed in.
        runner._run(process=None)


class TestThermochemistryJobRunnerWriteInput:
    def test_write_input_copies_when_scratch_and_paths_differ(
        self, pbs_server, thermo_job, tmp_path
    ):
        scratch_dir = tmp_path / "scratch"
        runner = ThermochemistryJobRunner(
            server=pbs_server, scratch=True, scratch_dir=str(scratch_dir)
        )
        runner._prerun(thermo_job)

        with patch("chemsmart.jobs.thermochemistry.runner.copy") as mock_copy:
            runner._write_input(thermo_job)

        mock_copy.assert_called_once_with(
            thermo_job.inputfile, runner.job_inputfile
        )

    def test_write_input_no_op_without_scratch(
        self, thermo_job, thermochemistry_jobrunner
    ):
        runner = thermochemistry_jobrunner
        runner._prerun(thermo_job)

        with patch("chemsmart.jobs.thermochemistry.runner.copy") as mock_copy:
            runner._write_input(thermo_job)

        mock_copy.assert_not_called()


class TestThermochemistryJobRunnerCreateProcess:
    def test_create_process_returns_zero_on_success(
        self, thermo_job, thermochemistry_jobrunner
    ):
        runner = thermochemistry_jobrunner
        runner._prerun(thermo_job)
        thermo_job.compute_thermochemistry = MagicMock()

        exit_code = runner._create_process(thermo_job, None, None)

        assert exit_code == 0
        thermo_job.compute_thermochemistry.assert_called_once()

    def test_create_process_returns_one_and_writes_errfile_on_failure(
        self, thermo_job, thermochemistry_jobrunner
    ):
        runner = thermochemistry_jobrunner
        runner._prerun(thermo_job)
        thermo_job.compute_thermochemistry = MagicMock(
            side_effect=RuntimeError("boom")
        )

        exit_code = runner._create_process(thermo_job, None, None)

        assert exit_code == 1
        assert os.path.exists(runner.job_errfile)
        with open(runner.job_errfile, encoding="utf-8") as f:
            assert "boom" in f.read()


class TestThermochemistryJobRunnerPostrun:
    def test_postrun_no_op_without_scratch(
        self, thermo_job, thermochemistry_jobrunner
    ):
        runner = thermochemistry_jobrunner
        runner._prerun(thermo_job)
        # Should not raise even though output/err files don't exist.
        runner._postrun(thermo_job)

    def test_postrun_copies_files_still_missing_in_scratch(
        self, pbs_server, thermo_job, tmp_path
    ):
        """``_postrun`` copies whichever of outputfile/errfile is still
        absent at the scratch location (only the errfile here, since the
        outputfile was already produced there)."""
        scratch_dir = tmp_path / "scratch"
        runner = ThermochemistryJobRunner(
            server=pbs_server, scratch=True, scratch_dir=str(scratch_dir)
        )
        runner._prerun(thermo_job)

        # Simulate output produced in the scratch directory; errfile absent.
        os.makedirs(os.path.dirname(runner.job_outputfile), exist_ok=True)
        write_text_file(runner.job_outputfile, "result")

        with patch("chemsmart.jobs.thermochemistry.runner.copy") as mock_copy:
            runner._postrun(thermo_job)

        mock_copy.assert_called_once_with(
            runner.job_errfile, thermo_job.folder
        )


class TestThermochemistryBoltzmannCommand:
    """See BUGS_FOUND.md #1: the CLI now passes a real `filename` to
    BoltzmannAverageThermochemistryJob (previously omitted entirely,
    which crashed on every invocation)."""

    def test_single_file_passes_it_as_filename(self, gaussian_co2_opt_outfile):
        result, kwargs, instance = run_boltzmann_and_capture_kwargs(
            ["-f", gaussian_co2_opt_outfile, "-T", "298.15", "boltzmann"]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["files"] == (gaussian_co2_opt_outfile,)
        assert kwargs["filename"] == gaussian_co2_opt_outfile
        assert kwargs["energy_type"] == "gibbs"
        instance.compute_boltzmann_averages.assert_called_once()
        instance.show_results.assert_called_once()

    def test_multiple_files_uses_first_as_filename(
        self, gaussian_co2_opt_outfile
    ):
        result, kwargs, _ = run_boltzmann_and_capture_kwargs(
            [
                "-f",
                gaussian_co2_opt_outfile,
                "-f",
                gaussian_co2_opt_outfile,
                "-T",
                "298.15",
                "boltzmann",
            ]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["files"] == (
            gaussian_co2_opt_outfile,
            gaussian_co2_opt_outfile,
        )
        assert kwargs["filename"] == gaussian_co2_opt_outfile

    def test_energy_type_electronic_option(self, gaussian_co2_opt_outfile):
        result, kwargs, _ = run_boltzmann_and_capture_kwargs(
            [
                "-f",
                gaussian_co2_opt_outfile,
                "-T",
                "298.15",
                "boltzmann",
                "-w",
                "electronic",
            ]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["energy_type"] == "electronic"

    def test_rerun_completed_flag(self, gaussian_co2_opt_outfile):
        result, kwargs, _ = run_boltzmann_and_capture_kwargs(
            ["-f", gaussian_co2_opt_outfile, "-T", "298.15", "boltzmann", "-R"]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["skip_completed"] is False

    def test_no_files_leaves_filename_none(self):
        """No -f given at all: files is None, so the fixed
        `filename=files[0] if files else None` guard falls back to
        None rather than raising IndexError."""
        result, kwargs, _ = run_boltzmann_and_capture_kwargs(
            ["-T", "298.15", "boltzmann"]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["files"] is None
        assert kwargs["filename"] is None

    def test_no_files_real_job_class_raises(self):
        """Without the patched job class, a no-files invocation still
        surfaces the underlying ThermochemistryJob filename validation
        (since Boltzmann needs at least one real file to average)."""
        runner = CliRunner()
        result = runner.invoke(
            thermochemistry,
            ["-T", "298.15", "boltzmann"],
            obj={},
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert isinstance(result.exception, ValueError)
        assert "'filename' must be provided" in str(result.exception)

    def test_outputfile_parameter_is_always_none(
        self, gaussian_co2_opt_outfile
    ):
        """Regression test for BUGS_FOUND.md #39: -o/--outputfile is
        only defined at the thermochemistry group scope and is never
        forwarded into boltzmann()'s own (option-less) `outputfile`
        parameter."""
        result, kwargs, _ = run_boltzmann_and_capture_kwargs(
            [
                "-f",
                gaussian_co2_opt_outfile,
                "-T",
                "298.15",
                "-o",
                "custom_out.dat",
                "boltzmann",
            ]
        )
        assert result.exit_code == 0, result.output
        assert kwargs["outputfile"] is None

    def test_outputfile_option_not_recognized_on_subcommand(
        self, gaussian_co2_opt_outfile
    ):
        runner = CliRunner()
        result = runner.invoke(
            thermochemistry,
            [
                "-f",
                gaussian_co2_opt_outfile,
                "-T",
                "298.15",
                "boltzmann",
                "-o",
                "custom_out.dat",
            ],
            obj={},
            catch_exceptions=True,
        )
        assert result.exit_code != 0
        assert "No such option" in result.output


class TestResolveEntropyCutoff:
    """Direct unit tests for the pure resolve_entropy_cutoff helper."""

    def test_both_given_raises(self):
        import pytest

        with pytest.raises(ValueError, match="Cannot specify both"):
            resolve_entropy_cutoff(100.0, 100.0)

    def test_truhlar_only(self):
        assert resolve_entropy_cutoff(None, 100.0) == (100.0, "truhlar")

    def test_grimme_only(self):
        assert resolve_entropy_cutoff(100.0, None) == (100.0, "grimme")

    def test_neither_given(self):
        assert resolve_entropy_cutoff(None, None) == (None, None)


class TestThermochemistryGroupDirectoryMode:
    """Covers the `thermochemistry` group's own -d/--directory
    handling: xTB per-subdirectory discovery (valid/empty/invalid
    calculation dirs), program- and filetype-based file discovery, and
    the invalid-file skip-and-continue behavior."""

    def test_xtb_directory_discovers_valid_calculation_subdirs_only(
        self, tmp_path, xtb_water_outfolder, xtb_test_directory
    ):
        shutil.copytree(xtb_water_outfolder, tmp_path / "valid")
        (tmp_path / "empty").mkdir()
        (tmp_path / "multi").mkdir()
        shutil.copy(
            os.path.join(xtb_water_outfolder, "water_ohess.out"),
            tmp_path / "multi" / "water_ohess.out",
        )
        co2_out = os.path.join(
            xtb_test_directory, "outputs", "co2_ohess", "co2_ohess.out"
        )
        shutil.copy(co2_out, tmp_path / "multi" / "co2_ohess.out")

        result, obj = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-p", "xtb", "-T", "298.15"]
        )
        assert result.exit_code == 0, result.output
        assert obj["filenames"] == [
            str(tmp_path / "valid" / "water_ohess.out")
        ]

    def test_xtb_directory_with_no_valid_calculations_raises(self, tmp_path):
        (tmp_path / "empty").mkdir()
        result, _ = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-p", "xtb", "-T", "298.15"]
        )
        assert result.exit_code != 0
        assert "No xTB output files found" in str(result.exception)

    def test_directory_and_program_only(
        self, tmp_path, gaussian_co2_he_output_directory
    ):
        result, obj = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-p", "gaussian", "-T", "298.15"]
        )
        assert result.exit_code == 0, result.output
        assert len(obj["filenames"]) == 2

    def test_directory_and_filetype_only(
        self, tmp_path, gaussian_co2_opt_outfile
    ):
        shutil.copy(gaussian_co2_opt_outfile, tmp_path / "co2.log")
        result, obj = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-t", "log", "-T", "298.15"]
        )
        assert result.exit_code == 0, result.output
        assert len(obj["filenames"]) == 1

    def test_directory_and_program_and_filetype(
        self, tmp_path, gaussian_co2_opt_outfile
    ):
        shutil.copy(gaussian_co2_opt_outfile, tmp_path / "co2.log")
        result, obj = run_thermochemistry_directory_mode(
            [
                "-d",
                str(tmp_path),
                "-p",
                "gaussian",
                "-t",
                "log",
                "-T",
                "298.15",
            ]
        )
        assert result.exit_code == 0, result.output
        assert len(obj["filenames"]) == 1

    def test_directory_without_program_or_filetype_raises(self, tmp_path):
        result, _ = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-T", "298.15"]
        )
        assert result.exit_code != 0
        assert "Must specify --program or --filetype" in str(result.exception)

    def test_directory_filetype_no_matches_raises(
        self, tmp_path, gaussian_co2_opt_outfile
    ):
        shutil.copy(gaussian_co2_opt_outfile, tmp_path / "co2.log")
        result, _ = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-t", "xyz", "-T", "298.15"]
        )
        assert result.exit_code != 0
        assert "No output files matching" in str(result.exception)

    def test_unsupported_filetype_in_filenames_mode_raises(
        self, single_molecule_xyz_file
    ):
        result, _ = run_thermochemistry_directory_mode(
            ["-f", single_molecule_xyz_file, "-T", "298.15"]
        )
        assert result.exit_code != 0
        assert "Unsupported output file type" in str(result.exception)

    def test_invalid_file_in_directory_is_skipped_not_fatal(
        self, tmp_path, gaussian_co2_he_output_directory
    ):
        """One file in the directory fails ThermochemistryJob
        construction; it should be logged and skipped rather than
        aborting the whole directory scan."""
        orig_from_filename = ThermochemistryJob.from_filename.__func__

        def fake_from_filename(cls, filename, **kwargs):
            if "he" in filename:
                raise ValueError("simulated parse failure")
            return orig_from_filename(cls, filename, **kwargs)

        obj = {}
        with patch.object(
            ThermochemistryJob,
            "from_filename",
            classmethod(fake_from_filename),
        ):
            result, obj = run_thermochemistry_directory_mode(
                ["-d", str(tmp_path), "-t", "log", "-T", "298.15"], obj=obj
            )
        assert result.exit_code == 0, result.output
        assert len(obj["jobs"]) == 1
        assert obj["jobs"][0].label == "co2"

    def test_directory_and_filenames_both_given_raises(self, tmp_path):
        result, _ = run_thermochemistry_directory_mode(
            ["-d", str(tmp_path), "-f", "a.log", "-T", "298.15"]
        )
        assert result.exit_code != 0
        assert "Cannot specify both --directory and --filenames" in str(
            result.exception
        )


class TestThermochemistryResultCallback:
    """Covers thermochemistry_process_pipeline's no-subcommand path:
    running every created job's compute_thermochemistry(), then either
    each job's own show_results() (no --outputfile) or only the first
    job's show_results() (combined --outputfile)."""

    def test_no_outputfile_calls_show_results_on_every_job(
        self, tmp_path, gaussian_co2_he_output_directory
    ):
        runner = CliRunner()
        with (
            patch.object(
                ThermochemistryJob, "compute_thermochemistry"
            ) as mock_compute,
            patch.object(ThermochemistryJob, "show_results") as mock_show,
        ):
            result = runner.invoke(
                thermochemistry,
                ["-d", str(tmp_path), "-t", "log", "-T", "298.15"],
                obj={},
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        assert mock_compute.call_count == 2
        assert mock_show.call_count == 2

    def test_outputfile_calls_show_results_once_on_first_job(
        self, tmp_path, gaussian_co2_he_output_directory
    ):
        runner = CliRunner()
        with (
            patch.object(
                ThermochemistryJob, "compute_thermochemistry"
            ) as mock_compute,
            patch.object(ThermochemistryJob, "show_results") as mock_show,
        ):
            result = runner.invoke(
                thermochemistry,
                [
                    "-d",
                    str(tmp_path),
                    "-t",
                    "log",
                    "-T",
                    "298.15",
                    "-o",
                    "combined.dat",
                ],
                obj={},
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        assert mock_compute.call_count == 2
        assert mock_show.call_count == 1

    def test_compute_thermochemistry_failure_is_logged_not_fatal(
        self, tmp_path, gaussian_co2_he_output_directory
    ):
        runner = CliRunner()
        with (
            patch.object(
                ThermochemistryJob,
                "compute_thermochemistry",
                side_effect=RuntimeError("boom"),
            ),
            patch.object(ThermochemistryJob, "show_results") as mock_show,
        ):
            result = runner.invoke(
                thermochemistry,
                ["-d", str(tmp_path), "-t", "log", "-T", "298.15"],
                obj={},
                catch_exceptions=True,
            )
        assert result.exit_code == 0, result.output
        assert mock_show.call_count == 2


class TestMECPMergeCoverage:
    def test_factory_preserves_gaussian_analysis(
        self, gaussian_singlet_opt_outfile
    ):
        analysis = thermochemistry_from_file(
            gaussian_singlet_opt_outfile, temperature=298.15
        )
        original = Thermochemistry(
            gaussian_singlet_opt_outfile, temperature=298.15
        )
        assert type(analysis) is Thermochemistry
        assert (
            analysis.vibrational_frequencies
            == original.vibrational_frequencies
        )

    def test_mecp_projected_frequency_file_is_accepted(
        self,
        tmp_path,
        run_thermochemistry_and_capture_settings,
    ):
        frequency_file = tmp_path / "crossing_mecp_freq.log"
        frequency_file.write_text(
            "CHEMSMART MECP projected frequency analysis\n",
            encoding="utf-8",
        )

        result, settings = run_thermochemistry_and_capture_settings(
            filename=str(frequency_file),
            detected_program=None,
        )

        assert result.exit_code == 0, result.output
        assert settings is not None


class TestGaussianRepeatedFrequenciesThermochemistry:
    """Frequencies that are listed twice must be counted once."""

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
