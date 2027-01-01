"""Tests for the checks made on a structure before a single point."""

import logging

import pytest
from click.testing import CliRunner

from chemsmart.analysis.checks import FrequencyCheck
from chemsmart.analysis.thermochemistry import Thermochemistry
from chemsmart.cli.database import database
from chemsmart.cli.gaussian import gaussian
from chemsmart.database.database import Database
from chemsmart.io.gaussian.route import GaussianRoute
from chemsmart.io.molecules.structure import Molecule
from chemsmart.io.orca.route import ORCARoute
from tests.helpers import make_cli_ctx_obj


@pytest.fixture()
def co2(gaussian_co2_opt_outfile):
    return Molecule.from_filepath(gaussian_co2_opt_outfile)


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
            ("opt", [600.0, 1300.0], True),
            ("opt", [-20.0, 1300.0], False),
            ("ts", [-900.0, 1300.0], True),
            ("ts", [600.0, 1300.0], False),
            ("ts", [-900.0, -20.0, 1300.0], False),
            ("modred", [-900.0, -20.0], True),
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
        check = FrequencyCheck("a.log", "ts", co2, [-900.0, -20.0, 1300.0])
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

    @pytest.mark.parametrize("program", ["gaussian", "orca", "pyscf", "xtb"])
    def test_every_program_has_the_option(self, program):
        from importlib import import_module

        group = getattr(import_module(f"chemsmart.cli.{program}"), program)
        option = next(
            param
            for param in group.commands["sp"].params
            if param.name == "checks_on_frequencies"
        )
        assert option.default is True
        assert option.opts == ["--checks-on-frequencies"]
        assert option.secondary_opts == ["--no-checks-on-frequencies"]
