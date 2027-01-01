"""Tests for the checks made on a structure before it is used."""

import logging
import os
import shutil
from importlib import import_module

import pytest
from click.testing import CliRunner

from chemsmart.analysis.checks import FrequencyCheck
from chemsmart.analysis.thermochemistry import (
    BoltzmannAverageThermochemistry,
    Thermochemistry,
)
from chemsmart.cli.database import database
from chemsmart.cli.gaussian import gaussian
from chemsmart.database.database import Database
from chemsmart.io.gaussian.output import Gaussian16Output
from chemsmart.io.gaussian.route import GaussianRoute
from chemsmart.io.molecules.structure import Molecule
from chemsmart.io.orca.output import ORCAOutput
from chemsmart.io.orca.route import ORCARoute
from tests.helpers import invoke_program_cli, make_cli_ctx_obj


class TestFrequencyCheck:
    @pytest.mark.parametrize(
        "jobtype, frequencies, passed",
        [
            ("opt", [600.0, 600.0, 1300.0, 2400.0], True),
            ("opt", [-20.0, 600.0, 1300.0, 2400.0], False),
            ("ts", [-900.0, 600.0, 1300.0, 2400.0], True),
            ("ts", [600.0, 600.0, 1300.0, 2400.0], False),
            ("ts", [-900.0, -20.0, 1300.0, 2400.0], False),
            ("modred", [-900.0, -20.0, 1300.0, 2400.0], True),
            ("opt", [], True),
            ("ts", None, True),
        ],
    )
    def test_number_of_imaginary_frequencies(
        self, gaussian_co2_molecule, jobtype, frequencies, passed
    ):
        check = FrequencyCheck(
            "a.log", jobtype, gaussian_co2_molecule, frequencies
        )
        assert check.passed is passed

    def test_message_lists_the_imaginary_frequencies(
        self, gaussian_co2_molecule
    ):
        check = FrequencyCheck(
            "a.log",
            "ts",
            gaussian_co2_molecule,
            [-900.0, -20.0, 1300.0, 2400.0],
        )
        assert check.number_of_frequencies == 4
        assert check.number_of_imaginary_frequencies == 2
        assert "has 2 (-900.0, -20.0 cm^-1)" in check.message
        assert "transition state with exactly 1 imaginary" in check.message

    def test_single_atom_is_not_checked(self):
        atom = Molecule(symbols=["He"], positions=[[0.0, 0.0, 0.0]])
        assert not FrequencyCheck("he.log", "opt", atom, []).applies

    def test_last_of_several_sets_is_used(
        self, gaussian_pd_insertion_ts_r_outfile
    ):
        """The frequency job repeats the frequencies of the TS search."""
        check = FrequencyCheck.from_file(
            gaussian_pd_insertion_ts_r_outfile,
            Molecule.from_filepath(gaussian_pd_insertion_ts_r_outfile),
        )
        assert len(check.frequencies) == 120
        assert check.imaginary_frequencies == [-112.2250]
        assert check.passed

    def test_orca_ts_output(self, orca_sn2_ts_output):
        check = FrequencyCheck.from_file(
            orca_sn2_ts_output, Molecule.from_filepath(orca_sn2_ts_output)
        )
        assert check.jobtype == "ts"
        assert len(check.imaginary_frequencies) == 1
        assert check.passed

    def test_earlier_structure_has_no_frequencies(
        self, gaussian_co2_opt_outfile
    ):
        first = Molecule.from_filepath(gaussian_co2_opt_outfile, index="1")
        first.positions = first.positions + [[0.1, 0, 0], [0, 0, 0], [0, 0, 0]]
        check = FrequencyCheck.from_file(gaussian_co2_opt_outfile, first)
        assert check.applies
        assert not check.has_frequencies

    def test_input_without_frequencies_does_not_apply(
        self, single_molecule_xyz_file
    ):
        molecule = Molecule.from_filepath(single_molecule_xyz_file)
        check = FrequencyCheck.from_file(single_molecule_xyz_file, molecule)
        assert not check.applies

    def test_constrained_optimization_is_not_checked(
        self, orca_fixed_bonds_and_angles
    ):
        check = FrequencyCheck.from_file(
            orca_fixed_bonds_and_angles,
            Molecule.from_filepath(orca_fixed_bonds_and_angles),
        )
        assert check.jobtype is None
        assert not check.applies

    def test_output_of_another_program_is_not_checked(
        self, gaussian_co2_molecule, crest_styrene_outfolder
    ):
        filename = os.path.join(
            crest_styrene_outfolder, "styrene_conformers.out"
        )
        assert not FrequencyCheck.from_file(
            filename, gaussian_co2_molecule
        ).applies

    def test_database_record_of_another_job_type_is_not_checked(
        self, tmp_path, water_sp_gas_path
    ):
        """A structure ID can belong to a record that is not an opt or ts."""
        shutil.copy(water_sp_gas_path, tmp_path)
        path = str(tmp_path / "sp.db")
        result = CliRunner().invoke(
            database, ["assemble", "-d", str(tmp_path), "-o", path], obj={}
        )
        assert result.exit_code == 0, result.output
        record = Database(path).get_record(record_index=1)
        assert record["meta"]["jobtype"] == "sp"
        check = FrequencyCheck.from_database(
            path,
            Molecule.from_filepath(water_sp_gas_path),
            structure_id=record["molecules"][-1]["structure_id"],
        )
        assert not check.applies

    def test_database_record_with_frequencies_is_found(
        self,
        tmp_path,
        gaussian_co2_no_freq_outfile,
        gaussian_co2_imaginary_outfile,
    ):
        """Two jobs gave this structure, but only one has frequencies."""
        molecule = Molecule.from_filepath(gaussian_co2_no_freq_outfile)
        for name, filenames in (
            ("one", [gaussian_co2_no_freq_outfile]),
            (
                "two",
                [gaussian_co2_no_freq_outfile, gaussian_co2_imaginary_outfile],
            ),
        ):
            folder = tmp_path / name
            folder.mkdir()
            for filename in filenames:
                shutil.copy(filename, folder)
            # another basis set, or the jobs would share one record
            copy = folder / os.path.basename(gaussian_co2_no_freq_outfile)
            copy.write_text(
                copy.read_text(encoding="utf-8").replace(
                    "def2svp", "def2tzvp"
                ),
                encoding="utf-8",
            )
            path = str(tmp_path / f"{name}.db")
            CliRunner().invoke(
                database, ["assemble", "-d", str(folder), "-o", path], obj={}
            )
            assert Database(path).count_records() == len(filenames)
            check = FrequencyCheck.from_database(
                path, molecule, structure_id=molecule.structure_id
            )
            assert check.applies
            assert check.has_frequencies is (name == "two")
            assert check.passed is (name == "one")


class TestTotalNumberOfFrequencies:
    """3N-6 frequencies are expected for N atoms, or 3N-5 if linear."""

    @pytest.mark.parametrize(
        "num_atoms, num_frozen_atoms, expected",
        [
            (1, 0, {0}),
            (2, 0, {1}),
            (3, 0, {4}),
            (14, 0, {37}),
            (14, 10, {12, 37}),
        ],
    )
    def test_linear_molecule(self, num_atoms, num_frozen_atoms, expected):
        positions = [[float(i), 0.0, 0.0] for i in range(num_atoms)]
        molecule = Molecule(symbols=["H"] * num_atoms, positions=positions)
        check = FrequencyCheck("a", "opt", molecule, [], num_frozen_atoms)
        assert check.possible_numbers == expected

    def test_bent_molecule(self, water_molecule):
        """3N-5 is only possible for a linear molecule."""
        three, four = (
            FrequencyCheck("a.log", "opt", water_molecule, [500.0] * n)
            for n in (3, 4)
        )
        assert three.passed
        assert four.has_too_many_frequencies
        assert four.message == (
            "a.log has 4 frequencies for 3 atoms, but 3 are expected."
        )

    def test_linear_and_quasi_linear_outputs(
        self,
        gaussian_koh_linear_outfile,
        gaussian_koh_quasi_linear_outfile,
        orca_koh_quasi_linear_output,
        orca_koh_linear_on_axis_output,
        orca_koh_linear_off_axis_output,
        orca_co2_output,
    ):
        """Programs give 3N-5 only if the final geometry is exactly linear."""
        for filename, linear, number, possible in (
            (gaussian_koh_linear_outfile, True, 4, {4}),
            (gaussian_koh_quasi_linear_outfile, False, 3, {3, 4}),
            (orca_co2_output, True, 4, {4}),
            (orca_koh_quasi_linear_output, False, 3, {3, 4}),
            (orca_koh_linear_on_axis_output, True, 4, {4}),
            (orca_koh_linear_off_axis_output, False, 3, {3, 4}),
        ):
            check = FrequencyCheck.from_file(
                filename, Molecule.from_filepath(filename)
            )
            assert check.molecule.is_linear == linear
            assert check.molecule.is_quasi_linear == (not linear)
            assert check.number_of_frequencies == number
            assert check.possible_numbers == possible
            assert check.passed

    def test_crystal(self, gaussian_co2_molecule):
        gaussian_co2_molecule.translation_vectors = [
            [5, 0, 0],
            [0, 5, 0],
            [0, 0, 5],
        ]
        assert FrequencyCheck(
            "a", "opt", gaussian_co2_molecule, [500.0] * 6
        ).passed

    @pytest.mark.parametrize(
        "number, complete, too_many",
        [(2, False, False), (3, False, False), (4, True, False)]
        + [(5, False, True), (8, False, True)],
    )
    def test_number_for_three_atoms(
        self, gaussian_co2_molecule, number, complete, too_many
    ):
        check = FrequencyCheck(
            "a.log", "opt", gaussian_co2_molecule, [500.0] * number
        )
        assert check.has_all_frequencies is complete
        assert check.has_too_many_frequencies is too_many
        assert check.passed is complete
        if not complete:
            assert check.message == (
                f"a.log has {number} frequencies for 3 atoms, but 4 are "
                f"expected."
            )

    def test_unknown_frozen_atoms_allow_fewer(self, gaussian_co2_molecule):
        """Databases do not always record which atoms were frozen."""
        few, many = (
            FrequencyCheck(
                "x.db", "opt", gaussian_co2_molecule, [500.0] * n, None
            )
            for n in (2, 8)
        )
        assert few.passed
        assert not many.passed

    @pytest.mark.parametrize(
        "parser, route, number",
        [
            (Gaussian16Output, "# opt freq b3lyp/6-31g(d)", 10),
            (Gaussian16Output, "# opt freq oniom(b3lyp/6-31g(d):uff)", None),
            (ORCAOutput, "! Opt Freq B3LYP def2-SVP", 0),
            (ORCAOutput, "! QM/MM Opt NumFreq B3LYP def2-SVP", None),
            (ORCAOutput, "! QMMM Opt Freq B3LYP def2-SVP", None),
        ],
    )
    def test_number_of_frozen_atoms(
        self,
        mocker,
        gaussian_frozen_opt_outfile,
        orca_sn2_ts_output,
        parser,
        route,
        number,
    ):
        """It is unknown for multilayer calculations."""
        mocker.patch.object(
            parser,
            "route_string",
            new_callable=mocker.PropertyMock,
            return_value=route,
        )
        filename = (
            gaussian_frozen_opt_outfile
            if parser is Gaussian16Output
            else orca_sn2_ts_output
        )
        assert parser(filename).num_frozen_atoms == number

    def test_gaussian_with_frozen_atoms(self, gaussian_frozen_opt_outfile):
        """Ten of 14 atoms are frozen, which leaves 3 x 4 frequencies."""
        check = FrequencyCheck.from_file(
            gaussian_frozen_opt_outfile,
            Molecule.from_filepath(gaussian_frozen_opt_outfile),
        )
        assert check.num_frozen_atoms == 10
        assert len(check.frequencies) == 12
        assert check.passed

    @pytest.mark.parametrize("program", FrequencyCheck.PROGRAMS)
    def test_output_of_every_program(
        self,
        program,
        gaussian_co2_opt_outfile,
        orca_sn2_ts_output,
        pyscf_outputs_directory,
        xtb_outputs_directory,
    ):
        filename = {
            "gaussian": gaussian_co2_opt_outfile,
            "orca": orca_sn2_ts_output,
            "pyscf": os.path.join(
                pyscf_outputs_directory,
                "water_opt_gas_phase",
                "water_opt_gas_phase.h5",
            ),
            "xtb": os.path.join(
                xtb_outputs_directory, "co2_ohess", "co2_ohess.out"
            ),
        }[program]
        check = FrequencyCheck.from_file(
            filename, Molecule.from_filepath(filename)
        )
        assert check.has_frequencies
        assert check.has_all_frequencies
        check.frequencies *= 2
        assert check.has_too_many_frequencies
        assert not check.passed

    @pytest.mark.parametrize("copies", [1, 3])
    def test_single_point_command(
        self,
        gaussian_co2_miscounted_outfile,
        gaussian_jobrunner_no_scratch,
        copies,
    ):
        result = invoke_program_cli(
            "gaussian",
            gaussian_co2_miscounted_outfile(copies),
            gaussian_jobrunner_no_scratch,
            "sp",
        )
        assert result.exit_code == (0 if copies == 1 else 1)
        if copies > 1:
            assert "frequencies for 3 atoms" in result.output
            assert "Check that the file is complete" in result.output

    def test_thermochemistry_refuses_too_many(
        self, gaussian_co2_miscounted_outfile
    ):
        thermochemistry = Thermochemistry(
            gaussian_co2_miscounted_outfile(3),
            temperature=298.15,
            pressure=1.0,
        )
        with pytest.raises(ValueError, match="frequencies for 3 atoms"):
            thermochemistry.compute_thermochemistry()

    def test_thermochemistry_only_warns_without_checks(
        self, gaussian_co2_miscounted_outfile, caplog
    ):
        thermochemistry = Thermochemistry(
            gaussian_co2_miscounted_outfile(3),
            temperature=298.15,
            pressure=1.0,
            check_imaginary_frequencies=False,
        )
        thermochemistry.compute_thermochemistry()
        assert "The results may be wrong" in caplog.text

    def test_boltzmann_average_checks_every_file(
        self, gaussian_co2_opt_outfile, gaussian_co2_miscounted_outfile
    ):
        average = BoltzmannAverageThermochemistry(
            [gaussian_co2_opt_outfile, gaussian_co2_miscounted_outfile(3)],
            temperature=298.15,
            pressure=1.0,
        )
        with pytest.raises(ValueError, match="frequencies for 3 atoms"):
            average.compute_boltzmann_averages()

    def test_database(
        self,
        tmp_path,
        gaussian_co2_miscounted_outfile,
        gaussian_jobrunner_no_scratch,
        caplog,
    ):
        """Assembling warns, and a single point from the record stops."""
        gaussian_co2_miscounted_outfile(3)
        path = str(tmp_path / "x.db")
        CliRunner().invoke(
            database, ["assemble", "-d", str(tmp_path), "-o", path], obj={}
        )
        assert "frequencies for 3 atoms" in caplog.text
        result = CliRunner().invoke(
            gaussian,
            ["-p", "gas_solv", "-f", path, "--ri", "1", "sp"],
            obj=make_cli_ctx_obj(gaussian_jobrunner_no_scratch),
        )
        assert result.exit_code == 1
        assert "Assemble the database again" in result.output


class TestTransitionStateJobType:
    @pytest.mark.parametrize("keyword", ["OptTS", "ScanTS"])
    def test_orca(self, keyword):
        assert ORCARoute(f"! {keyword} Freq B3LYP def2-SVP").jobtype == "ts"

    @pytest.mark.parametrize("keyword", ["qst2", "qst3"])
    def test_gaussian_qst(self, keyword):
        route = f"# opt=({keyword},calcfc) freq b3lyp/6-31g(d)"
        assert GaussianRoute(route).jobtype == "ts"

    def test_thermochemistry_accepts_orca_ts(self, orca_sn2_ts_output):
        thermochemistry = Thermochemistry(
            orca_sn2_ts_output, temperature=298.15, pressure=1.0
        )
        thermochemistry.check_frequencies()
        assert len(thermochemistry.cleaned_frequencies) == 11


class TestSinglePointCommand:
    def test_stops_on_wrong_number(
        self, gaussian_co2_imaginary_outfile, gaussian_jobrunner_no_scratch
    ):
        result = invoke_program_cli(
            "gaussian",
            gaussian_co2_imaginary_outfile,
            gaussian_jobrunner_no_scratch,
            "sp",
        )
        assert result.exit_code == 1
        assert "has 1 (-" in result.output
        assert "--no-checks-on-frequencies" in result.output

    @pytest.mark.parametrize("selector", ["record", "structure"])
    def test_database_structure(
        self,
        tmp_path,
        gaussian_co2_imaginary_outfile,
        gaussian_jobrunner_no_scratch,
        selector,
    ):
        path = str(tmp_path / "x.db")
        result = CliRunner().invoke(
            database, ["assemble", "-d", str(tmp_path), "-o", path], obj={}
        )
        assert result.exit_code == 0, result.output
        record = Database(path).get_record(record_index=1)
        selection = (
            ["--ri", "1"]
            if selector == "record"
            else ["--sid", record["molecules"][-1]["structure_id"]]
        )
        command = ["-p", "gas_solv", "-f", path, *selection, "sp"]
        obj = make_cli_ctx_obj(gaussian_jobrunner_no_scratch)
        result = CliRunner().invoke(gaussian, command, obj=obj)
        assert result.exit_code == 1
        assert "has 1 (-" in result.output

    def test_option_runs_anyway(
        self, gaussian_co2_imaginary_outfile, gaussian_jobrunner_no_scratch
    ):
        result = invoke_program_cli(
            "gaussian",
            gaussian_co2_imaginary_outfile,
            gaussian_jobrunner_no_scratch,
            "sp",
            "--no-checks-on-frequencies",
        )
        assert result.exit_code == 0, result.output

    def test_valid_minimum_runs(
        self, gaussian_co2_opt_outfile, gaussian_jobrunner_no_scratch
    ):
        result = invoke_program_cli(
            "gaussian",
            gaussian_co2_opt_outfile,
            gaussian_jobrunner_no_scratch,
            "sp",
        )
        assert result.exit_code == 0, result.output

    def test_missing_frequencies_only_warn(
        self,
        gaussian_co2_no_freq_outfile,
        gaussian_jobrunner_no_scratch,
        caplog,
    ):
        with caplog.at_level(logging.WARNING):
            result = invoke_program_cli(
                "gaussian",
                gaussian_co2_no_freq_outfile,
                gaussian_jobrunner_no_scratch,
                "sp",
            )
        assert result.exit_code == 0, result.output
        assert "No frequencies found" in caplog.text

    def test_every_selected_structure_is_checked(
        self, gaussian_co2_imaginary_outfile, gaussian_jobrunner_no_scratch
    ):
        """``-i`` runs several structures, so the last one is not enough."""
        molecules = Molecule.from_filepath(
            gaussian_co2_imaginary_outfile, index=":"
        )
        assert len(molecules) > 1
        last = len(molecules)
        for index, exit_code in ((f"{last},1", 1), ("1", 0)):
            result = CliRunner().invoke(
                gaussian,
                ["-p", "gas_solv", "-f", gaussian_co2_imaginary_outfile]
                + ["-i", index, "sp"],
                obj=make_cli_ctx_obj(gaussian_jobrunner_no_scratch),
            )
            assert result.exit_code == exit_code, result.output

    @pytest.mark.parametrize(
        "program, command",
        [
            ("gaussian", "sp"),
            ("gaussian", "link"),
            ("gaussian", "fragment"),
            ("gaussian", "traj"),
            ("gaussian", "td"),
            ("gaussian", "resp"),
            ("gaussian", "irc"),
            ("orca", "sp"),
            ("orca", "td"),
            ("orca", "irc"),
            ("pyscf", "sp"),
            ("pyscf", "irc"),
            ("xtb", "sp"),
        ],
    )
    def test_commands_with_the_option(self, program, command):
        group = getattr(import_module(f"chemsmart.cli.{program}"), program)
        option = next(
            param
            for param in group.commands[command].params
            if param.name == "checks_on_frequencies"
        )
        assert option.default is True
        assert option.opts == ["--checks-on-frequencies"]
        assert option.secondary_opts == ["--no-checks-on-frequencies"]


FRAGMENT = ["-fi", "[[1],[2,3]]", "-fc", "[0,0]", "-fm", "[1,1]"]


class TestOtherCommands:
    """Commands other than ``sp`` that run on a stationary point."""

    @pytest.mark.parametrize(
        "command",
        [
            ["link", "-j", "sp"],
            ["link", "-j", "SP"],
            ["fragment", "-j", "sp", *FRAGMENT],
            ["traj", "-j", "sp"],
            ["td"],
            ["resp"],
        ],
    )
    def test_gaussian_stops_on_wrong_number(
        self,
        gaussian_co2_imaginary_outfile,
        gaussian_jobrunner_no_scratch,
        command,
    ):
        args = (
            "gaussian",
            gaussian_co2_imaginary_outfile,
            gaussian_jobrunner_no_scratch,
        )
        result = invoke_program_cli(*args, *command)
        assert result.exit_code == 1
        assert "has 1 (-" in result.output

        if "SP" not in command:  # link labels accept lower case only
            result = invoke_program_cli(
                *args, *command, "--no-checks-on-frequencies"
            )
            assert result.exit_code == 0, result.output

    @pytest.mark.parametrize(
        "command", [["link", "-j", "opt"], ["traj", "-j", "opt"]]
    )
    def test_optimizations_are_not_checked(
        self,
        gaussian_co2_imaginary_outfile,
        gaussian_jobrunner_no_scratch,
        command,
    ):
        result = invoke_program_cli(
            "gaussian",
            gaussian_co2_imaginary_outfile,
            gaussian_jobrunner_no_scratch,
            *command,
        )
        assert result.exit_code == 0, result.output

    @pytest.mark.parametrize(
        "command",
        [["irc"], ["link", "-j", "irc"], ["fragment", "-j", "irc", *FRAGMENT]],
    )
    def test_irc_needs_a_transition_state(
        self, gaussian_co2_opt_outfile, gaussian_jobrunner_no_scratch, command
    ):
        """A valid minimum is still the wrong start for an IRC."""
        result = invoke_program_cli(
            "gaussian",
            gaussian_co2_opt_outfile,
            gaussian_jobrunner_no_scratch,
            *command,
        )
        assert result.exit_code == 1
        assert "should be a transition state" in result.output
        assert "has 0." in result.output

    def test_irc_accepts_a_transition_state(
        self, gaussian_pd_insertion_ts_r_outfile, gaussian_jobrunner_no_scratch
    ):
        result = invoke_program_cli(
            "gaussian",
            gaussian_pd_insertion_ts_r_outfile,
            gaussian_jobrunner_no_scratch,
            "irc",
        )
        assert result.exit_code == 0, result.output

    @pytest.mark.parametrize(
        "command, exit_code",
        [
            (["td"], 1),
            (["irc"], 0),
            (["irc", "-d", "down"], 0),
            (["td", "--no-checks-on-frequencies"], 0),
        ],
    )
    def test_orca_from_a_bad_minimum(
        self,
        gaussian_co2_imaginary_outfile,
        orca_jobrunner_no_scratch,
        command,
        exit_code,
    ):
        """One imaginary frequency is wrong for a minimum, right for IRC."""
        result = invoke_program_cli(
            "orca",
            gaussian_co2_imaginary_outfile,
            orca_jobrunner_no_scratch,
            *command,
        )
        assert result.exit_code == exit_code, result.output

    @pytest.mark.parametrize(
        "direction, exit_code", [("both", 1), ("down", 0)]
    )
    def test_orca_irc_from_a_minimum(
        self,
        gaussian_co2_opt_outfile,
        orca_jobrunner_no_scratch,
        direction,
        exit_code,
    ):
        """``down`` does not start from a transition state."""
        result = invoke_program_cli(
            "orca",
            gaussian_co2_opt_outfile,
            orca_jobrunner_no_scratch,
            "irc",
            "-d",
            direction,
        )
        assert result.exit_code == exit_code, result.output

    @pytest.mark.parametrize(
        "program, command",
        [
            ("gaussian", "irc"),
            ("orca", "sp"),
            ("pyscf", "sp"),
            ("pyscf", "irc"),
            ("xtb", "sp"),
        ],
    )
    def test_option_turns_off_the_check_in_every_program(
        self,
        request,
        gaussian_co2_imaginary_outfile,
        gaussian_co2_opt_outfile,
        program,
        command,
    ):
        """Each command stops on a wrong structure unless told not to."""
        filename = (
            gaussian_co2_opt_outfile
            if command == "irc"
            else gaussian_co2_imaginary_outfile
        )
        runner = request.getfixturevalue(f"{program}_jobrunner_no_scratch")
        args = (program, filename, runner, command)

        result = invoke_program_cli(*args)
        assert result.exit_code == 1
        assert "--no-checks-on-frequencies" in result.output

        result = invoke_program_cli(*args, "--no-checks-on-frequencies")
        assert result.exit_code == 0, result.output
