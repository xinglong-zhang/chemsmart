"""Tests for the checks made on a structure before it is used."""

import logging
import os
import shutil
from importlib import import_module
from types import SimpleNamespace

import pytest
from click.testing import CliRunner

from chemsmart.analysis.checks import FrequencyCheck
from chemsmart.analysis.thermochemistry import (
    BoltzmannAverageThermochemistry,
    Thermochemistry,
)
from chemsmart.cli.database import database
from chemsmart.cli.gaussian import gaussian
from chemsmart.cli.orca import orca
from chemsmart.database.database import Database
from chemsmart.io.gaussian.route import GaussianRoute
from chemsmart.io.molecules.structure import Molecule
from chemsmart.io.orca.route import ORCARoute
from tests.helpers import make_cli_ctx_obj


@pytest.fixture()
def co2(gaussian_co2_opt_outfile):
    return Molecule.from_filepath(gaussian_co2_opt_outfile)


@pytest.fixture()
def co2_miscounted_outfile(tmp_path, gaussian_co2_opt_outfile):
    """Write a CO2 output whose frequencies are listed ``copies`` times."""

    def write(copies):
        with open(gaussian_co2_opt_outfile, encoding="utf-8") as f:
            lines = f.readlines()
        path = tmp_path / f"co2_{copies}.log"
        path.write_text(
            "".join(
                line * copies if "Frequencies --" in line else line
                for line in lines
            ),
            encoding="utf-8",
        )
        return str(path)

    return write


@pytest.fixture()
def co2_imaginary_outfile(tmp_path, gaussian_co2_opt_outfile):
    """Output of a CO2 optimization whose first frequency is imaginary."""
    with open(gaussian_co2_opt_outfile, encoding="utf-8") as f:
        text = f.read()
    start, rest = text.split("Frequencies --", 1)
    value = rest.split()[0]
    path = tmp_path / "co2_bad.log"
    path.write_text(
        start + "Frequencies --" + rest.replace(value, f"-{value}", 1),
        encoding="utf-8",
    )
    return str(path)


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
        self, co2, jobtype, frequencies, passed
    ):
        check = FrequencyCheck("a.log", jobtype, co2, frequencies)
        assert check.passed is passed

    def test_message_lists_the_imaginary_frequencies(self, co2):
        check = FrequencyCheck(
            "a.log", "ts", co2, [-900.0, -20.0, 1300.0, 2400.0]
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
        self, co2, crest_styrene_outfolder
    ):
        filename = os.path.join(
            crest_styrene_outfolder, "styrene_conformers.out"
        )
        assert not FrequencyCheck.from_file(filename, co2).applies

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


class TestTotalNumberOfFrequencies:
    """3N-6 or 3N-5 frequencies are expected for N atoms."""

    @pytest.mark.parametrize(
        "num_atoms, num_frozen_atoms, expected",
        [
            (1, 0, {0}),
            (2, 0, {1}),
            (3, 0, {3, 4}),
            (14, 0, {36, 37}),
            (14, 10, {12, 36, 37}),
        ],
    )
    def test_possible_numbers(self, num_atoms, num_frozen_atoms, expected):
        positions = [[float(i), 0.0, 0.0] for i in range(num_atoms)]
        molecule = Molecule(symbols=["H"] * num_atoms, positions=positions)
        check = FrequencyCheck("a", "opt", molecule, [], num_frozen_atoms)
        assert check.possible_numbers == expected

    def test_crystal(self, co2):
        co2.translation_vectors = [[5, 0, 0], [0, 5, 0], [0, 0, 5]]
        assert FrequencyCheck("a", "opt", co2, [500.0] * 6).passed

    @pytest.mark.parametrize(
        "number, complete, too_many",
        [(2, False, False), (3, True, False), (4, True, False)]
        + [(5, False, True), (8, False, True)],
    )
    def test_number_for_three_atoms(self, co2, number, complete, too_many):
        check = FrequencyCheck("a.log", "opt", co2, [500.0] * number)
        assert check.has_all_frequencies is complete
        assert check.has_too_many_frequencies is too_many
        assert check.passed is complete
        if not complete:
            assert check.message == (
                f"a.log has {number} frequencies for 3 atoms, but 3 or 4 are "
                f"expected."
            )

    def test_unknown_frozen_atoms_allow_fewer(self, co2):
        """Databases do not always record which atoms were frozen."""
        few, many = (
            FrequencyCheck("x.db", "opt", co2, [500.0] * n, None)
            for n in (2, 8)
        )
        assert few.passed
        assert not many.passed

    @pytest.mark.parametrize(
        "route, number",
        [
            ("! QM/MM Opt NumFreq B3LYP def2-SVP", None),
            ("! QMMM Opt Freq", None),
            ("# opt freq oniom(b3lyp/6-31g(d):uff)", None),
            ("! Opt Freq B3LYP def2-SVP", 2),
        ],
    )
    def test_frozen_atoms_in_output(self, route, number):
        output = SimpleNamespace(route_string=route, frozen_atoms=[1, 2])
        assert FrequencyCheck.frozen_atoms_in(output) == number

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
        self, co2_miscounted_outfile, gaussian_jobrunner_no_scratch, copies
    ):
        result = CliRunner().invoke(
            gaussian,
            ["-p", "gas_solv", "-f", co2_miscounted_outfile(copies), "sp"],
            obj=make_cli_ctx_obj(gaussian_jobrunner_no_scratch),
        )
        assert result.exit_code == (0 if copies == 1 else 1)
        if copies > 1:
            assert "frequencies for 3 atoms" in result.output
            assert "Check that the file is complete" in result.output

    def test_thermochemistry_refuses_too_many(self, co2_miscounted_outfile):
        thermochemistry = Thermochemistry(
            co2_miscounted_outfile(3), temperature=298.15, pressure=1.0
        )
        with pytest.raises(ValueError, match="frequencies for 3 atoms"):
            thermochemistry.compute_thermochemistry()

    def test_thermochemistry_only_warns_without_checks(
        self, co2_miscounted_outfile, caplog
    ):
        thermochemistry = Thermochemistry(
            co2_miscounted_outfile(3),
            temperature=298.15,
            pressure=1.0,
            check_imaginary_frequencies=False,
        )
        thermochemistry.compute_thermochemistry()
        assert "The results may be wrong" in caplog.text

    def test_boltzmann_average_checks_every_file(
        self, gaussian_co2_opt_outfile, co2_miscounted_outfile
    ):
        average = BoltzmannAverageThermochemistry(
            [gaussian_co2_opt_outfile, co2_miscounted_outfile(3)],
            temperature=298.15,
            pressure=1.0,
        )
        with pytest.raises(ValueError, match="frequencies for 3 atoms"):
            average.compute_boltzmann_averages()

    def test_database(
        self,
        tmp_path,
        co2_miscounted_outfile,
        gaussian_jobrunner_no_scratch,
        caplog,
    ):
        """Assembling warns, and a single point from the record stops."""
        co2_miscounted_outfile(3)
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
    @staticmethod
    def run_sp(filename, runner, *options):
        return CliRunner().invoke(
            gaussian,
            ["-p", "gas_solv", "-f", filename, "sp", *options],
            obj=make_cli_ctx_obj(runner),
        )

    def test_stops_on_wrong_number(
        self, co2_imaginary_outfile, gaussian_jobrunner_no_scratch
    ):
        result = self.run_sp(
            co2_imaginary_outfile, gaussian_jobrunner_no_scratch
        )
        assert result.exit_code == 1
        assert "has 1 (-" in result.output
        assert "--no-checks-on-frequencies" in result.output

    @pytest.mark.parametrize("selector", ["record", "structure"])
    def test_database_structure(
        self,
        tmp_path,
        co2_imaginary_outfile,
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
        self, co2_imaginary_outfile, gaussian_jobrunner_no_scratch
    ):
        result = self.run_sp(
            co2_imaginary_outfile,
            gaussian_jobrunner_no_scratch,
            "--no-checks-on-frequencies",
        )
        assert result.exit_code == 0, result.output

    def test_valid_minimum_runs(
        self, gaussian_co2_opt_outfile, gaussian_jobrunner_no_scratch
    ):
        result = self.run_sp(
            gaussian_co2_opt_outfile, gaussian_jobrunner_no_scratch
        )
        assert result.exit_code == 0, result.output

    def test_missing_frequencies_only_warn(
        self,
        tmp_path,
        gaussian_co2_opt_outfile,
        gaussian_jobrunner_no_scratch,
        caplog,
    ):
        with open(gaussian_co2_opt_outfile, encoding="utf-8") as f:
            text = f.read().replace("Frequencies --", "Removed --")
        path = tmp_path / "co2_nofreq.log"
        path.write_text(text, encoding="utf-8")
        with caplog.at_level(logging.WARNING):
            result = self.run_sp(str(path), gaussian_jobrunner_no_scratch)
        assert result.exit_code == 0, result.output
        assert "No frequencies found" in caplog.text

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

    @staticmethod
    def run(group, filename, runner, *command):
        if command[0] == "td":  # needs a project with a td section
            project = "solv" if group is gaussian else "orca_td"
        else:
            project = "gas_solv" if group is gaussian else "orca"
        return CliRunner().invoke(
            group,
            ["-p", project, "-f", filename, *command],
            obj=make_cli_ctx_obj(runner),
        )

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
        self, co2_imaginary_outfile, gaussian_jobrunner_no_scratch, command
    ):
        args = (gaussian, co2_imaginary_outfile, gaussian_jobrunner_no_scratch)
        result = self.run(*args, *command)
        assert result.exit_code == 1
        assert "has 1 (-" in result.output

        if "SP" not in command:  # link labels accept lower case only
            result = self.run(*args, *command, "--no-checks-on-frequencies")
            assert result.exit_code == 0, result.output

    @pytest.mark.parametrize(
        "command", [["link", "-j", "opt"], ["traj", "-j", "opt"]]
    )
    def test_optimizations_are_not_checked(
        self, co2_imaginary_outfile, gaussian_jobrunner_no_scratch, command
    ):
        result = self.run(
            gaussian,
            co2_imaginary_outfile,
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
        result = self.run(
            gaussian,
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
        result = self.run(
            gaussian,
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
        co2_imaginary_outfile,
        orca_jobrunner_no_scratch,
        command,
        exit_code,
    ):
        """One imaginary frequency is wrong for a minimum, right for IRC."""
        result = self.run(
            orca, co2_imaginary_outfile, orca_jobrunner_no_scratch, *command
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
        result = self.run(
            orca,
            gaussian_co2_opt_outfile,
            orca_jobrunner_no_scratch,
            "irc",
            "-d",
            direction,
        )
        assert result.exit_code == exit_code, result.output

    @pytest.mark.parametrize(
        "program, project, command",
        [
            ("gaussian", "gas_solv", "irc"),
            ("orca", "orca", "sp"),
            ("pyscf", "test", "sp"),
            ("pyscf", "test", "irc"),
            ("xtb", "test", "sp"),
        ],
    )
    def test_option_turns_off_the_check_in_every_program(
        self,
        request,
        co2_imaginary_outfile,
        gaussian_co2_opt_outfile,
        program,
        project,
        command,
    ):
        """Each command stops on a wrong structure unless told not to."""
        filename = (
            gaussian_co2_opt_outfile
            if command == "irc"
            else co2_imaginary_outfile
        )
        group = getattr(import_module(f"chemsmart.cli.{program}"), program)
        runner = request.getfixturevalue(f"{program}_jobrunner_no_scratch")
        args = ["-p", project, "-f", filename, command]

        result = CliRunner().invoke(group, args, obj=make_cli_ctx_obj(runner))
        assert result.exit_code == 1
        assert "--no-checks-on-frequencies" in result.output

        result = CliRunner().invoke(
            group,
            [*args, "--no-checks-on-frequencies"],
            obj=make_cli_ctx_obj(runner),
        )
        assert result.exit_code == 0, result.output
