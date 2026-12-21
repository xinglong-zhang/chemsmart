from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from click.testing import CliRunner

from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from chemsmart.jobs.batch import (
    BatchJob,
    make_batch_cli_rewriter,
    set_job_batch_entry,
)
from chemsmart.jobs.job import Job
from chemsmart.settings.server import Server
from tests.helpers import invoke_sub_process_pipeline_directly


class TestMultiStructureSubmission:
    @pytest.mark.parametrize("kind", ["npz", "xyz"])
    @pytest.mark.parametrize("program", ["xtb", "crest", "gaussian", "orca"])
    def test_multi_structure_submission_replays_one_structure(
        self,
        tmp_path,
        monkeypatch,
        kind,
        program,
        gaussian_yaml_settings_gas_solv_project_name,
        orca_yaml_settings_gas_solv_project_name,
    ):
        projects = {
            "xtb": "test",
            "crest": "test",
            "gaussian": gaussian_yaml_settings_gas_solv_project_name,
            "orca": orca_yaml_settings_gas_solv_project_name,
        }
        subcommand = "conformers" if program == "crest" else "sp"
        source = tmp_path / ("molecules." + kind)
        if kind == "npz":
            np.savez(
                source,
                coords=np.array([[[0.0, 0.0, 0.0]], [[1.0, 0.0, 0.0]]]),
                charges=np.array([[2], [2]]),
            )
        else:
            source.write_text("1\nfirst\nHe 0 0 0\n1\nsecond\nHe 1 0 0\n")
        server = Server(
            "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=24, NUM_GPUS=0
        )
        monkeypatch.chdir(tmp_path)
        with (
            patch("chemsmart.cli.sub.Server.current", return_value=server),
            patch.object(server, "submit") as submit,
            patch.object(server, "submit_array_job") as array,
        ):
            result = CliRunner().invoke(
                sub,
                [
                    "--test",
                    "--print-command",
                    program,
                    "-p",
                    projects[program],
                    "-f",
                    str(source),
                    "-i",
                    "1,2",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    subcommand,
                ],
            )
        assert result.exit_code == 0, (result.output, result.exception)
        if program in {"xtb", "crest"}:
            array.assert_not_called()
            tasks = [call.kwargs["cli_args"] for call in submit.call_args_list]
            jobs = [call.kwargs["job"] for call in submit.call_args_list]
        else:
            submit.assert_not_called()
            array.assert_called_once()
            tasks = array.call_args.kwargs["cli_args"]
            jobs = array.call_args.kwargs["jobs"]
        assert len(tasks) == len(jobs) == 2
        for index, (args, job) in enumerate(zip(tasks, jobs)):
            assert str(args) in result.output.splitlines()
            if program in {"xtb", "crest"}:
                prepared = Path(args[args.index("--filename") + 1])
                assert prepared != source and prepared.is_file()
                assert "--index" not in args
            with (
                patch.object(Server, "current", return_value=server),
                patch("chemsmart.cli.run.JobRunner.from_job"),
                patch.object(Job, "run", autospec=True) as execute,
            ):
                replay = CliRunner().invoke(run, args, catch_exceptions=False)
            assert replay.exit_code == 0, (replay.output, replay.exception)
            execute.assert_called_once()
            replayed = execute.call_args.args[0]
            assert replayed.label == job.label
            np.testing.assert_allclose(
                replayed.molecule.positions[0], [float(index), 0, 0]
            )

    def test_unsupported_multistructure_input_is_not_submitted(
        self, tmp_path, monkeypatch
    ):
        source = tmp_path / "structures.trj"
        source.write_text("1\nfirst\nHe 0 0 0\n1\nsecond\nHe 1 0 0\n")
        server = Server(
            "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=24, NUM_GPUS=0
        )
        monkeypatch.chdir(tmp_path)
        with (
            patch("chemsmart.cli.sub.Server.current", return_value=server),
            patch.object(server, "submit") as submit,
        ):
            result = CliRunner().invoke(
                sub,
                [
                    "--test",
                    "xtb",
                    "-p",
                    "test",
                    "-f",
                    str(source),
                    "-i",
                    ":",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "sp",
                ],
            )
        assert result.exit_code != 0
        assert "convert the input to XYZ" in result.output
        submit.assert_not_called()

    @pytest.mark.parametrize("count", [1, 2])
    def test_batch_label_requires_one_replayed_job(self, count):
        import click

        from chemsmart.utils.cli import MyCommand

        jobs = [
            Job(molecule=None, label=f"job_{i}", jobrunner=None)
            for i in range(count)
        ]

        @click.command("replay-test", cls=MyCommand)
        def replay_test():
            return jobs

        run.add_command(replay_test)
        try:
            with (
                patch("chemsmart.cli.run.JobRunner"),
                patch.object(Job, "run", autospec=True) as execute,
            ):
                result = CliRunner().invoke(
                    run, ["--batch-label", "selected", "replay-test"]
                )
            if count == 1:
                assert result.exit_code == 0, (result.output, result.exception)
                assert execute.call_args.args[0].label == "selected"
            else:
                assert isinstance(result.exception, ValueError)
                assert "exactly one job" in str(result.exception)
                execute.assert_not_called()
        finally:
            run.commands.pop("replay-test", None)

    def test_batch_label_rejects_multiple_molecules(self):
        from types import SimpleNamespace

        from chemsmart.cli.utils import build_jobs

        context = SimpleNamespace(
            obj={
                "jobrunner": None,
                "molecules": [object(), object()],
                "molecule_indices": [1, 2],
                "label": "original",
                "batch_label": "selected",
            }
        )
        with pytest.raises(ValueError, match="exactly one molecule"):
            build_jobs(context, object, None, True, {})

    def test_prepared_structure_arguments_require_input_filename(self):
        from chemsmart.cli.utils import prepared_structure_arguments

        with pytest.raises(ValueError, match="input filename"):
            prepared_structure_arguments(
                ["xtb", "sp"], "/tmp/structure.xyz", "molecule"
            )

    def test_prepare_structure_inputs_skips_single_job(self):
        from chemsmart.cli.utils import prepare_structure_inputs

        job = Job(molecule=None, label="single", jobrunner=None)
        result = list(
            prepare_structure_inputs([job], "molecules.npz", [{"name": "xtb"}])
        )
        assert result == [(job, None)]

    def test_prepared_inputs_preserve_existing_batch_entries(self):
        from chemsmart.cli.utils import prepare_structure_inputs

        first = Job(molecule=None, label="first", jobrunner=None)
        second = Job(molecule=None, label="second", jobrunner=None)
        set_job_batch_entry(second, {"molecule_index": 2})
        prepared = prepare_structure_inputs(
            [first, second], "molecules.npz", [{"name": "xtb"}]
        )
        assert list(prepared) == [(first, None), (second, None)]

    def test_print_command_uses_shared_args_for_batch_without_entries(
        self, capsys
    ):

        job = Job(molecule=None, label="child", jobrunner=None)
        batch = BatchJob(jobs=[job], rewrite_cli=make_batch_cli_rewriter("sp"))
        args = ["gaussian", "sp"]
        captured = {}
        invoke_sub_process_pipeline_directly(
            args, job=batch, captured=captured, print_command=True
        )

        assert captured["batch_cli_args"] == args
        assert str(args) in capsys.readouterr().out.splitlines()

    @pytest.mark.parametrize("program", ["xtb", "gaussian", "orca", "crest"])
    def test_pubchem_selection_submits_selected_structure(
        self,
        tmp_path,
        monkeypatch,
        program,
        gaussian_yaml_settings_gas_solv_project_name,
        orca_yaml_settings_gas_solv_project_name,
    ):
        from chemsmart.io.molecules.structure import Molecule

        projects = {
            "gaussian": gaussian_yaml_settings_gas_solv_project_name,
            "orca": orca_yaml_settings_gas_solv_project_name,
        }
        source = tmp_path / "molecules.xyz"
        source.write_text("1\nfirst\nHe 0 0 0\n1\nsecond\nHe 1 0 0\n")
        molecules = Molecule.from_filepath(
            str(source), index=":", return_list=True
        )
        server = Server(
            "test", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=24, NUM_GPUS=0
        )
        monkeypatch.chdir(tmp_path)
        with (
            patch.object(Molecule, "from_pubchem", return_value=molecules),
            patch.object(Server, "current", return_value=server),
            patch.object(server, "submit") as submit,
        ):
            result = CliRunner().invoke(
                sub,
                [
                    "--test",
                    program,
                    "-p",
                    projects.get(program, "test"),
                    "--pubchem",
                    "helium",
                    "-i",
                    "2",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "conformers" if program == "crest" else "sp",
                ],
            )
        assert result.exit_code == 0, (result.output, result.exception)
        submit.assert_called_once()
        submitted = submit.call_args.kwargs["job"].molecule
        np.testing.assert_allclose(submitted.positions, [[1.0, 0.0, 0.0]])
