import os
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest
from click.testing import CliRunner

from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from chemsmart.jobs.crest.runner import CRESTJobRunner, FakeCRESTJobRunner
from chemsmart.jobs.gaussian import runner as gaussian_runner_module
from chemsmart.jobs.gaussian.runner import (
    FakeGaussian,
    FakeGaussianJobRunner,
    GaussianJobRunner,
)
from chemsmart.jobs.iterate.runner import IterateJobRunner
from chemsmart.jobs.job import Job, JobFailedError
from chemsmart.jobs.orca.runner import FakeORCAJobRunner, ORCAJobRunner
from chemsmart.jobs.runner import (
    JobRunner,
    _executable_class_for_program,
    decide_phase_transition,
    get_configured_array_concurrency_limit,
    run_phase_jobs,
)
from chemsmart.jobs.thermochemistry.runner import ThermochemistryJobRunner
from chemsmart.jobs.xtb.runner import FakeXTBJobRunner, XTBJobRunner
from chemsmart.settings.server import Server
from chemsmart.utils.utils import quote_path
from tests.helpers import ConcreteJobRunner, dummy_job


class TestProgramAwareNames:
    @pytest.mark.parametrize(
        "program,label,expected",
        [
            ("ORCA", "molecule_opt", "orca_molecule_opt"),
            ("Gaussian", "molecule_opt", "gaussian_molecule_opt"),
            (None, "molecule_opt", "molecule_opt"),
            ("ORCA", None, None),
        ],
    )
    def test_execution_name(self, program, label, expected):
        """Derive a program prefix without mutating the calculation label.

        Missing program or label values retain the original label.
        """
        job = Job(molecule=None, label=label, jobrunner=None)
        job.PROGRAM = program

        assert job.execution_name == expected
        assert job.label == label

    @pytest.mark.parametrize(
        "runner_cls,program,input_attribute,expected_filename",
        [
            (
                GaussianJobRunner,
                "Gaussian",
                "job_inputfile",
                "molecule_opt.com",
            ),
            (
                FakeGaussianJobRunner,
                "Gaussian",
                "job_inputfile",
                "molecule_opt_fake.com",
            ),
            (ORCAJobRunner, "ORCA", "job_inputfile", "molecule_opt.inp"),
            (
                FakeORCAJobRunner,
                "ORCA",
                "job_inputfile",
                "molecule_opt_fake.inp",
            ),
            (XTBJobRunner, "xtb", "job_inputfile", "molecule_opt.inp"),
            (
                FakeXTBJobRunner,
                "xtb",
                "job_inputfile",
                "molecule_opt_fake.inp",
            ),
            (CRESTJobRunner, "crest", "job_xyzfile", "molecule_opt.xyz"),
            (
                FakeCRESTJobRunner,
                "crest",
                "job_xyzfile",
                "molecule_opt_fake.xyz",
            ),
            (
                ThermochemistryJobRunner,
                "Thermochemistry",
                "job_inputfile",
                "molecule_opt.log",
            ),
        ],
        ids=lambda value: value.__name__ if isinstance(value, type) else None,
    )
    def test_scratch_directory_uses_execution_name(
        self,
        runner_cls,
        program,
        input_attribute,
        expected_filename,
        pbs_server,
        tmp_path,
    ):
        """Prefix scratch directories while preserving calculation filenames.

        Only configure paths; no external program is executed. Fake runners
        keep their existing ``_fake`` label suffix inside the prefixed directory.
        """
        runner = runner_cls(
            server=pbs_server, scratch=True, scratch_dir=str(tmp_path)
        )
        job = Job(molecule=None, label="molecule_opt", jobrunner=runner)
        job.PROGRAM = program
        job.inputfile = str(tmp_path / "molecule_opt.log")
        job.outputfile = str(tmp_path / "molecule_opt.out")
        job.errfile = str(tmp_path / "molecule_opt.err")
        if program == "Gaussian":
            job.chkfile = str(tmp_path / "molecule_opt.chk")
            job.oldchkfile = None

        runner._set_up_variables_in_scratch(job)

        expected_dir = tmp_path / f"{program.lower()}_molecule_opt"
        assert expected_dir.is_dir()
        assert Path(runner.running_directory) == expected_dir
        assert (
            Path(getattr(runner, input_attribute))
            == expected_dir / expected_filename
        )
        assert job.label == Path(expected_filename).stem


class TestJobRunnerSelection:
    def test_fake_gaussian_runner_selected_when_fake_enabled(self, pbs_server):
        job = SimpleNamespace(TYPE="g16opt")
        runner = JobRunner.from_job(
            job=job, server=pbs_server, scratch=False, fake=True
        )
        assert isinstance(runner, FakeGaussianJobRunner)
        assert runner.fake is True

    def test_fake_orca_runner_selected_when_fake_enabled(self, pbs_server):
        job = SimpleNamespace(TYPE="orcasp")
        runner = JobRunner.from_job(
            job=job, server=pbs_server, scratch=False, fake=True
        )
        assert isinstance(runner, FakeORCAJobRunner)
        assert runner.fake is True

    def test_fake_xtb_runner_selected_when_fake_enabled(self, pbs_server):
        job = SimpleNamespace(TYPE="xtbhess")
        runner = JobRunner.from_job(
            job=job, server=pbs_server, scratch=False, fake=True
        )
        assert isinstance(runner, FakeXTBJobRunner)
        assert runner.fake is True

    def test_real_runner_selected_when_fake_disabled(self, pbs_server):
        gaussian_job = SimpleNamespace(TYPE="g16opt")
        gaussian_runner = JobRunner.from_job(
            job=gaussian_job, server=pbs_server, scratch=False, fake=False
        )
        assert isinstance(gaussian_runner, GaussianJobRunner)

        orca_job = SimpleNamespace(TYPE="orcasp")
        orca_runner = JobRunner.from_job(
            job=orca_job, server=pbs_server, scratch=False, fake=False
        )
        assert isinstance(orca_runner, ORCAJobRunner)

        xtb_job = SimpleNamespace(TYPE="xtbsp")
        xtb_runner = JobRunner.from_job(
            job=xtb_job, server=pbs_server, scratch=False, fake=False
        )
        assert isinstance(xtb_runner, XTBJobRunner)

    def test_fake_flag_propagates_when_no_fake_runner_exists(self, pbs_server):
        job = SimpleNamespace(TYPE="iterate")
        runner = JobRunner.from_job(
            job=job, server=pbs_server, scratch=False, fake=True
        )
        assert isinstance(runner, IterateJobRunner)
        assert runner.fake is True

    def test_fake_orca_appends_fake_suffix_in_job_directory(
        self, pbs_server, tmp_path
    ):
        runner = FakeORCAJobRunner(server=pbs_server, scratch=False, fake=True)
        job = dummy_job("orca", folder=tmp_path, label="orca_opt")

        runner._set_up_variables_in_job_directory(job)

        assert job.label == "orca_opt_fake"
        assert Path(runner.job_inputfile).name == "orca_opt_fake.inp"
        assert Path(runner.job_gbwfile).name == "orca_opt_fake.gbw"
        assert Path(runner.job_errfile).name == "orca_opt_fake.err"
        assert Path(runner.job_outputfile).name == "orca_opt_fake.out"

    def test_fake_orca_appends_fake_suffix_in_scratch(
        self, pbs_server, tmp_path
    ):
        runner = FakeORCAJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(tmp_path),
            fake=True,
        )
        job = dummy_job("orca", folder=tmp_path, label="orca_opt")

        runner._set_up_variables_in_scratch(job)

        assert Path(runner.running_directory) == tmp_path / "orca_orca_opt"
        assert job.label == "orca_opt_fake"
        assert Path(runner.job_inputfile).name == "orca_opt_fake.inp"
        assert Path(runner.job_gbwfile).name == "orca_opt_fake.gbw"
        assert Path(runner.job_errfile).name == "orca_opt_fake.err"
        assert Path(runner.job_outputfile).name == "orca_opt_fake.out"

    def test_fake_gaussian_does_not_duplicate_fake_suffix(
        self, pbs_server, tmp_path
    ):
        runner = FakeGaussianJobRunner(
            server=pbs_server, scratch=False, fake=True
        )
        job = dummy_job("gaussian", folder=tmp_path, label="gaussian_opt_fake")

        runner._set_up_variables_in_job_directory(job)

        assert job.label == "gaussian_opt_fake"
        assert Path(runner.job_inputfile).name == "gaussian_opt_fake.com"
        assert Path(runner.job_chkfile).name == "gaussian_opt_fake.chk"
        assert Path(runner.job_errfile).name == "gaussian_opt_fake.err"

    def test_fake_orca_does_not_duplicate_fake_suffix(
        self, pbs_server, tmp_path
    ):
        runner = FakeORCAJobRunner(server=pbs_server, scratch=False, fake=True)
        job = dummy_job("orca", folder=tmp_path, label="orca_opt_fake")

        runner._set_up_variables_in_job_directory(job)

        assert job.label == "orca_opt_fake"
        assert Path(runner.job_inputfile).name == "orca_opt_fake.inp"
        assert Path(runner.job_gbwfile).name == "orca_opt_fake.gbw"
        assert Path(runner.job_errfile).name == "orca_opt_fake.err"
        assert Path(runner.job_outputfile).name == "orca_opt_fake.out"


class TestScratchCLI:
    """Scratch CLI wiring: omit vs explicit flags."""

    def test_run_omitted_scratch_leaves_none_for_from_job(
        self, run_jobrunner_and_capture_results
    ):
        result, captured = run_jobrunner_and_capture_results()
        assert result.exit_code == 0, result.output
        assert captured["scratch"] is None

    def test_run_explicit_scratch_reaches_from_job(
        self, run_jobrunner_and_capture_results
    ):
        result, captured = run_jobrunner_and_capture_results(["--scratch"])
        assert result.exit_code == 0, result.output
        assert captured["scratch"] is True

    def test_sub_omitted_scratch_does_not_reconstruct_no_scratch(
        self, submit_job_and_capture_results
    ):
        result, _, captured = submit_job_and_capture_results()
        assert result.exit_code == 0, result.output
        assert "--no-scratch" not in captured["cli_args"]
        assert "--scratch" not in captured["cli_args"]

    def test_sub_time_hours_and_queue_override_server_settings(
        self, submit_job_and_capture_results
    ):
        result, server, _ = submit_job_and_capture_results(
            ["--time-hours", "48.0", "--queue", "gpu"]
        )
        assert result.exit_code == 0, result.output
        assert server.num_hours == 48.0
        assert server.queue_name == "gpu"

    @pytest.mark.parametrize("option", ("-v", "--verbose", "--no-verbose"))
    def test_sub_has_no_verbose_option(
        self, submit_job_and_capture_results, option
    ):
        """``--verbose`` belongs to ``chemsmart`` itself; ``sub`` uses
        ``--debug`` and ``--stream`` like ``run``."""
        result, _, captured = submit_job_and_capture_results([option])
        assert result.exit_code == 2
        assert "No such option" in result.output
        assert captured["cli_args"] is None

    def test_sub_debug_flag_enables_debug_logging(
        self, monkeypatch, submit_job_and_capture_results
    ):
        logger_kwargs = {}
        monkeypatch.setattr(
            "chemsmart.cli.sub.create_logger",
            lambda **kw: logger_kwargs.update(kw),
        )
        result, _, captured = submit_job_and_capture_results(["--debug"])
        assert result.exit_code == 0, result.output
        assert logger_kwargs == {"stream": True, "debug": True}
        assert "--debug" in captured["cli_args"]


def _write_server_yaml(
    path, *, gaussian_scratch, orca_scratch, xtb_scratch=None
):
    """Write a minimal server YAML with optional program SCRATCH keys."""
    gaussian_line = (
        f"    SCRATCH: {gaussian_scratch}\n"
        if gaussian_scratch is not None
        else ""
    )
    orca_line = (
        f"    SCRATCH: {orca_scratch}\n" if orca_scratch is not None else ""
    )
    xtb_line = (
        f"    SCRATCH: {xtb_scratch}\n" if xtb_scratch is not None else ""
    )
    path.write_text(
        "SERVER:\n"
        "    SCHEDULER: PBS\n"
        "    MEM_GB: 8\n"
        "    NUM_CORES: 2\n"
        "    NUM_GPUS: 0\n"
        "    NUM_THREADS: 2\n"
        "    SUBMIT_COMMAND: qsub\n"
        "    SCRATCH_DIR: null\n"
        "GAUSSIAN:\n"
        "    EXEFOLDER: ~/programs/g16\n"
        "    LOCAL_RUN: True\n"
        f"{gaussian_line}"
        "    ENVARS: |\n"
        "        export SCRATCH=~/scratch\n"
        "ORCA:\n"
        "    EXEFOLDER: ~/programs/orca\n"
        "    LOCAL_RUN: False\n"
        f"{orca_line}"
        "    ENVARS: |\n"
        "        export SCRATCH=~/scratch\n"
        "XTB:\n"
        "    EXEFOLDER: null\n"
        "    LOCAL_RUN: True\n"
        f"{xtb_line}"
        "    ENVARS: |\n"
        "        export SCRATCH=~/scratch\n",
        encoding="utf-8",
    )
    return path


class TestScratchYamlOverride:
    """CLI → YAML program SCRATCH → runner class SCRATCH."""

    def test_program_scratch_from_servername_reads_yaml(self, tmp_path):
        from chemsmart.settings.executable import (
            GaussianExecutable,
            ORCAExecutable,
            XTBExecutable,
        )

        yaml_path = _write_server_yaml(
            tmp_path / "mixed.yaml",
            gaussian_scratch=True,
            orca_scratch=False,
            xtb_scratch=True,
        )
        assert (
            GaussianExecutable.program_scratch_from_servername(str(yaml_path))
            is True
        )
        assert (
            ORCAExecutable.program_scratch_from_servername(str(yaml_path))
            is False
        )
        assert (
            XTBExecutable.program_scratch_from_servername(str(yaml_path))
            is True
        )

    def test_program_scratch_from_servername_missing_key_is_none(
        self, tmp_path
    ):
        from chemsmart.settings.executable import ORCAExecutable

        yaml_path = _write_server_yaml(
            tmp_path / "no_orca_scratch.yaml",
            gaussian_scratch=True,
            orca_scratch=None,
        )
        assert (
            ORCAExecutable.program_scratch_from_servername(str(yaml_path))
            is None
        )

    def test_omit_uses_yaml_false_over_orca_class_true(self, tmp_path):
        yaml_path = _write_server_yaml(
            tmp_path / "orca_off.yaml",
            gaussian_scratch=True,
            orca_scratch=False,
        )
        server = Server.from_yaml(str(yaml_path))
        runner = JobRunner.from_job(
            job=SimpleNamespace(TYPE="orcasp"),
            server=server,
            scratch=None,
            fake=True,
        )
        assert isinstance(runner, FakeORCAJobRunner)
        assert ORCAJobRunner.SCRATCH is True
        assert runner.scratch is False

    def test_omit_uses_yaml_true_for_gaussian(self, tmp_path):
        yaml_path = _write_server_yaml(
            tmp_path / "g16_on.yaml",
            gaussian_scratch=True,
            orca_scratch=False,
        )
        server = Server.from_yaml(str(yaml_path))
        scratch_dir = tmp_path / "scratch"
        scratch_dir.mkdir()
        runner = JobRunner.from_job(
            job=SimpleNamespace(TYPE="g16opt"),
            server=server,
            scratch=None,
            fake=True,
            scratch_dir=str(scratch_dir),
        )
        assert isinstance(runner, FakeGaussianJobRunner)
        assert runner.scratch is True

    def test_omit_falls_back_to_class_when_yaml_key_absent(self, tmp_path):
        yaml_path = _write_server_yaml(
            tmp_path / "orca_absent.yaml",
            gaussian_scratch=True,
            orca_scratch=None,
        )
        server = Server.from_yaml(str(yaml_path))
        scratch_dir = tmp_path / "scratch"
        scratch_dir.mkdir()
        runner = JobRunner.from_job(
            job=SimpleNamespace(TYPE="orcasp"),
            server=server,
            scratch=None,
            fake=True,
            scratch_dir=str(scratch_dir),
        )
        assert runner.scratch is ORCAJobRunner.SCRATCH

    def test_cli_scratch_true_overrides_yaml_false(self, tmp_path):
        yaml_path = _write_server_yaml(
            tmp_path / "orca_off.yaml",
            gaussian_scratch=True,
            orca_scratch=False,
        )
        server = Server.from_yaml(str(yaml_path))
        scratch_dir = tmp_path / "scratch"
        scratch_dir.mkdir()
        runner = JobRunner.from_job(
            job=SimpleNamespace(TYPE="orcasp"),
            server=server,
            scratch=True,
            fake=True,
            scratch_dir=str(scratch_dir),
        )
        assert runner.scratch is True

    def test_cli_scratch_false_overrides_yaml_true(self, tmp_path):
        yaml_path = _write_server_yaml(
            tmp_path / "g16_on.yaml",
            gaussian_scratch=True,
            orca_scratch=False,
        )
        server = Server.from_yaml(str(yaml_path))
        runner = JobRunner.from_job(
            job=SimpleNamespace(TYPE="g16opt"),
            server=server,
            scratch=False,
            fake=True,
        )
        assert runner.scratch is False

    def test_missing_scratch_dir_falls_back_to_job_folder(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = FakeGaussianJobRunner(
            server=pbs_server, scratch=False, fake=True
        )
        runner.scratch = True
        runner._scratch_dir = None
        runner._set_scratch.cache_clear()
        fake_exe = SimpleNamespace(
            scratch_dir=str(tmp_path / "does_not_exist"),
            local_run=None,
        )
        monkeypatch.setattr(
            type(runner),
            "executable",
            property(lambda self: fake_exe),
        )
        runner._set_scratch()
        job = dummy_job("gaussian", folder=tmp_path, label="gaussian_opt")
        runner._assign_variables(job)

        assert runner.scratch is False
        assert runner.running_directory == job.folder


class TestGaussianJobRunnerDirectHelpers:
    """Direct unit coverage for GaussianJobRunner's file-management and
    execution-plumbing helpers, which are otherwise only exercised
    indirectly (and incompletely) through full job-run integration
    tests elsewhere."""

    def test_init_defaults_scratch_to_class_attribute(
        self, pbs_server, tmp_path
    ):
        # An existing scratch_dir keeps scratch on; otherwise it depends on
        # whether the server's ~/scratch exists on this machine.
        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=None,
            scratch_dir=str(tmp_path),
            fake=True,
        )
        assert runner.scratch is GaussianJobRunner.SCRATCH

    def test_executable_property_wraps_filenotfounderror(
        self, pbs_server, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        runner.server = SimpleNamespace(name="no-such-server")

        def _raise(servername):
            raise FileNotFoundError(f"no config for {servername}")

        monkeypatch.setattr(
            gaussian_runner_module.GaussianExecutable,
            "from_servername",
            staticmethod(_raise),
        )
        with pytest.raises(FileNotFoundError):
            runner.executable

    def test_assign_variables_dispatches_to_scratch_setup(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(tmp_path),
            fake=True,
        )
        calls = []
        monkeypatch.setattr(
            runner,
            "_set_up_variables_in_scratch",
            lambda job: calls.append("scratch"),
        )
        monkeypatch.setattr(
            runner,
            "_set_up_variables_in_job_directory",
            lambda job: calls.append("job_directory"),
        )
        monkeypatch.setattr(
            type(runner),
            "executable",
            property(lambda self: SimpleNamespace(local_run=None)),
        )
        job = dummy_job("gaussian", folder=tmp_path, label="assign_test")
        runner._assign_variables(job)
        assert calls == ["scratch"]
        assert not hasattr(job, "local")

    def test_assign_variables_dispatches_to_job_directory_setup(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        calls = []
        monkeypatch.setattr(
            runner,
            "_set_up_variables_in_scratch",
            lambda job: calls.append("scratch"),
        )
        monkeypatch.setattr(
            runner,
            "_set_up_variables_in_job_directory",
            lambda job: calls.append("job_directory"),
        )
        monkeypatch.setattr(
            type(runner),
            "executable",
            property(lambda self: SimpleNamespace(local_run=True)),
        )
        job = dummy_job("gaussian", folder=tmp_path, label="assign_test")
        runner._assign_variables(job)
        assert calls == ["job_directory"]
        assert job.local is True

    def test_set_up_variables_in_scratch_creates_fresh_directory(
        self, pbs_server, tmp_path
    ):
        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(tmp_path / "scratch_root"),
            fake=True,
        )
        job = dummy_job(
            "gaussian", folder=tmp_path / "jobfolder", label="mytest_job"
        )
        runner._set_up_variables_in_scratch(job)

        expected_dir = os.path.join(
            str(tmp_path / "scratch_root"), job.execution_name
        )
        assert os.path.isdir(expected_dir)
        assert runner.running_directory == expected_dir
        assert runner.job_inputfile == os.path.abspath(
            os.path.join(expected_dir, f"{job.label}.com")
        )
        assert runner.job_chkfile == os.path.abspath(
            os.path.join(expected_dir, f"{job.label}.chk")
        )
        assert runner.job_errfile == os.path.abspath(
            os.path.join(expected_dir, f"{job.label}.err")
        )
        assert runner.job_outputfile == os.path.abspath(
            os.path.join(expected_dir, f"{job.label}.log")
        )

    def test_set_up_variables_in_scratch_reuses_existing_directory(
        self, pbs_server, tmp_path
    ):

        scratch_root = tmp_path / "scratch_root2"
        job = dummy_job(
            "gaussian", folder=tmp_path / "jobfolder2", label="existing_job"
        )
        os.makedirs(os.path.join(str(scratch_root), job.execution_name))

        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(scratch_root),
            fake=True,
        )
        runner._set_up_variables_in_scratch(job)
        assert runner.running_directory == os.path.join(
            str(scratch_root), job.execution_name
        )

    def test_set_up_variables_in_job_directory(self, pbs_server, tmp_path):

        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        job = dummy_job(
            "gaussian", folder=tmp_path / "jobdir", label="direct_job"
        )
        runner._set_up_variables_in_job_directory(job)

        assert runner.running_directory == job.folder
        assert runner.job_inputfile == os.path.abspath(job.inputfile)
        assert runner.job_chkfile == os.path.abspath(job.chkfile)
        assert runner.job_errfile == os.path.abspath(job.errfile)
        assert runner.job_outputfile == os.path.abspath(job.outputfile)

    def test_prerun_delegates_to_assign_variables(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        calls = []
        monkeypatch.setattr(
            runner, "_assign_variables", lambda job: calls.append(job)
        )
        job = dummy_job("gaussian", folder=tmp_path, label="prerun_job")
        runner._prerun(job)
        assert calls == [job]

    def test_write_input_uses_gaussian_input_writer(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        runner.running_directory = str(tmp_path)
        job = dummy_job("gaussian", folder=tmp_path, label="write_input_job")

        captured = {}

        class FakeInputWriter:
            def __init__(self, job):
                captured["job"] = job

            def write(self, target_directory):
                captured["target_directory"] = target_directory

        monkeypatch.setattr(
            "chemsmart.jobs.gaussian.writer.GaussianInputWriter",
            FakeInputWriter,
        )
        runner._write_input(job)
        assert captured["job"] is job
        assert captured["target_directory"] == str(tmp_path)

    def test_get_command_combines_executable_and_inputfile(
        self, pbs_server, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        monkeypatch.setattr(runner, "_get_executable", lambda: "/opt/g16")
        runner.job_inputfile = "/scratch/job/mytest.com"
        assert runner._get_command(job=None) == (
            f"{quote_path('/opt/g16')} {quote_path('/scratch/job/mytest.com')}"
        )

    def test_get_executable_delegates_to_executable_object(
        self, pbs_server, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        monkeypatch.setattr(
            type(runner),
            "executable",
            property(
                lambda self: SimpleNamespace(
                    get_executable=lambda: "/usr/bin/g16"
                )
            ),
        )
        assert runner._get_executable() == "/usr/bin/g16"

    def test_create_process_opens_files_and_spawns_popen(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        runner.running_directory = str(tmp_path)
        runner.job_outputfile = str(tmp_path / "job.log")
        runner.job_errfile = str(tmp_path / "job.err")
        monkeypatch.setattr(
            type(runner),
            "executable",
            property(lambda self: SimpleNamespace(env={"PATH": "/bin"})),
        )

        captured = {}

        class FakeProcess:
            pass

        def fake_popen(args, stdout, stderr, env, cwd):
            captured["args"] = args
            captured["env"] = env
            captured["cwd"] = cwd
            captured["stdout_closed"] = stdout.closed
            captured["stderr_closed"] = stderr.closed
            return FakeProcess()

        monkeypatch.setattr(
            gaussian_runner_module.subprocess, "Popen", fake_popen
        )

        result = runner._create_process(
            job=None, command="g16 job.com", env={"PATH": "/bin"}
        )

        assert isinstance(result, FakeProcess)
        assert captured["args"] == ["g16", "job.com"]
        assert captured["cwd"] == str(tmp_path)
        assert (tmp_path / "job.log").exists()
        assert (tmp_path / "job.err").exists()

    def test_postrun_noop_when_scratch_disabled(self, pbs_server, tmp_path):
        runner = GaussianJobRunner(server=pbs_server, scratch=False, fake=True)
        job = dummy_job("gaussian", folder=tmp_path, label="noop_job")
        runner._postrun(job)  # should not raise, nothing to copy

    def test_postrun_copies_matching_files_to_job_folder(
        self, pbs_server, tmp_path
    ):

        running_dir = tmp_path / "scratch_run"
        running_dir.mkdir()
        job_folder = tmp_path / "job_folder"
        job_folder.mkdir()

        (running_dir / "copy_job.log").write_text(
            "fake log contents", encoding="utf-8"
        )

        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(tmp_path),
            fake=True,
        )
        runner.running_directory = str(running_dir)
        runner.job_chkfile = str(running_dir / "copy_job.chk")
        job = dummy_job("gaussian", folder=job_folder, label="copy_job")

        runner._postrun(job)

        assert (job_folder / "copy_job.log").exists()
        assert (job_folder / "copy_job.log").read_text(encoding="utf-8") == (
            "fake log contents"
        )
        assert os.path.exists(str(running_dir / "copy_job.log"))

    def test_postrun_skips_files_whose_full_path_starts_with_gau_prefix(
        self, pbs_server, tmp_path, monkeypatch
    ):
        """Defensive branch: the "except files starting with Gau-" check
        tests the full glob'd path (not the basename), so it only ever
        skips a file when the running_directory string itself begins
        with "Gau-" (an edge case, not Gaussian's own scratch files,
        which never match the job.label* glob pattern in the first
        place)."""
        monkeypatch.chdir(tmp_path)

        os.makedirs("Gau-scratch")
        with open(
            os.path.join("Gau-scratch", "prefixed_job.log"),
            "w",
            encoding="utf-8",
        ) as f:
            f.write("should not be copied")
        job_folder = tmp_path / "job_folder"
        job_folder.mkdir()

        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(tmp_path),
            fake=True,
        )
        runner.running_directory = "Gau-scratch"
        runner.job_chkfile = os.path.join("Gau-scratch", "prefixed_job.chk")
        job = dummy_job("gaussian", folder=job_folder, label="prefixed_job")

        runner._postrun(job)

        assert not (job_folder / "prefixed_job.log").exists()

    def test_postrun_logs_and_continues_on_copy_failure(
        self, pbs_server, tmp_path, monkeypatch
    ):
        running_dir = tmp_path / "scratch_run2"
        running_dir.mkdir()
        job_folder = tmp_path / "job_folder2"
        job_folder.mkdir()
        (running_dir / "fail_job.log").write_text("contents", encoding="utf-8")

        def _raise_copy(src, dst):
            raise OSError("disk full")

        monkeypatch.setattr(gaussian_runner_module, "copy", _raise_copy)

        runner = GaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(tmp_path),
            fake=True,
        )
        runner.running_directory = str(running_dir)
        runner.job_chkfile = str(running_dir / "fail_job.chk")
        job = dummy_job("gaussian", folder=job_folder, label="fail_job")

        runner._postrun(job)  # should not raise; failure is logged

        assert not (job_folder / "fail_job.log").exists()


class TestFakeGaussianJobRunnerDirectHelpers:
    def test_set_up_variables_in_scratch_reuses_existing_directory(
        self, pbs_server, tmp_path
    ):

        scratch_root = tmp_path / "fake_scratch_root"
        job = dummy_job(
            "gaussian",
            folder=tmp_path / "jobfolder",
            label="fake_existing_job",
        )
        os.makedirs(os.path.join(str(scratch_root), job.execution_name))

        expected_dir = os.path.join(str(scratch_root), job.execution_name)
        runner = FakeGaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(scratch_root),
            fake=True,
        )
        # _set_up_variables_in_scratch appends "_fake" to job.label as a
        # side effect, so the expected directory must be captured first.
        runner._set_up_variables_in_scratch(job)
        assert runner.running_directory == expected_dir

    def test_set_up_variables_in_scratch_creates_fresh_directory(
        self, pbs_server, tmp_path
    ):

        scratch_root = tmp_path / "fake_scratch_root_fresh"
        job = dummy_job(
            "gaussian",
            folder=tmp_path / "jobfolder_fresh",
            label="fake_fresh_job",
        )
        expected_dir = os.path.join(str(scratch_root), job.execution_name)

        runner = FakeGaussianJobRunner(
            server=pbs_server,
            scratch=True,
            scratch_dir=str(scratch_root),
            fake=True,
        )
        runner._set_up_variables_in_scratch(job)
        assert os.path.isdir(expected_dir)
        assert runner.running_directory == expected_dir

    def test_run_executes_full_fake_pipeline_in_order(
        self, pbs_server, tmp_path, monkeypatch
    ):
        runner = FakeGaussianJobRunner(
            server=pbs_server, scratch=False, fake=True
        )
        calls = []
        monkeypatch.setattr(
            runner, "_prerun", lambda job: calls.append("prerun")
        )
        monkeypatch.setattr(
            runner, "_write_input", lambda job: calls.append("write_input")
        )
        monkeypatch.setattr(
            runner, "_postrun", lambda job: calls.append("postrun")
        )
        monkeypatch.setattr(
            runner,
            "_postrun_cleanup",
            lambda job: calls.append("postrun_cleanup"),
        )
        runner.job_inputfile = "unused.com"

        class FakeFakeGaussian:
            def __init__(self, file_to_run):
                calls.append(f"init:{file_to_run}")

            def run(self):
                calls.append("fake_run")
                return 0

        monkeypatch.setattr(
            gaussian_runner_module, "FakeGaussian", FakeFakeGaussian
        )

        job = dummy_job("gaussian", folder=tmp_path, label="pipeline_job")
        result = runner.run(job)

        assert result == 0
        assert calls == [
            "prerun",
            "write_input",
            "init:unused.com",
            "fake_run",
            "postrun",
            "postrun_cleanup",
        ]


class TestFakeGaussianDirect:
    """Direct unit coverage for the FakeGaussian simulator (used by
    FakeGaussianJobRunner.run) that isn't reached by the higher-level
    fake-job-run tests elsewhere: the missing-file error, odd-multiplicity
    spin, extra input blocks, and the semiempirical/ab-initio/unknown-method
    branches of the fake SCF-energy line."""

    def test_missing_input_file_raises_filenotfounderror(self):
        with pytest.raises(FileNotFoundError):
            FakeGaussian("/no/such/path/does_not_exist.com")

    def test_spin_is_u_for_non_singlet_multiplicity(
        self, make_gaussian_com_file
    ):
        path = make_gaussian_com_file(mult=2)
        fake = FakeGaussian(path)
        assert fake.spin == "U"

    def test_run_writes_additional_input_blocks(self, make_gaussian_com_file):
        path = make_gaussian_com_file(route="# opt freq b3lyp/gen")
        # append a gen/genecp-style basis-set block (content_groups[3:]),
        # separated from the coordinate block by a blank line.
        with open(path, "a", encoding="utf-8") as f:
            f.write("\nC 0\n6-31g(d)\n****\n\n")

        fake = FakeGaussian(path)
        assert len(fake.input_blocks) > 3
        fake.run()
        output = Path(fake.output_filepath).read_text(encoding="utf-8")
        assert "6-31g(d)" in output

    def test_run_uses_semiempirical_energy_line(self, make_gaussian_com_file):
        path = make_gaussian_com_file(route="# opt freq pm6")
        fake = FakeGaussian(path)
        fake.run()
        output = Path(fake.output_filepath).read_text(encoding="utf-8")
        assert "E(PM6)" in output

    def test_run_uses_ab_initio_energy_line(self, make_gaussian_com_file):
        # A bare ab initio method with no "/basis" suffix is required so
        # that .functional stays None (any "method/basis" token is always
        # parsed as a functional first, regardless of the method).
        path = make_gaussian_com_file(route="# opt freq hf")
        fake = FakeGaussian(path)
        assert fake.input_object.functional is None
        assert fake.input_object.ab_initio == "hf"
        fake.run()
        output = Path(fake.output_filepath).read_text(encoding="utf-8")
        assert "E(hf)" in output

    def test_run_uses_unknown_method_energy_line(self, make_gaussian_com_file):
        path = make_gaussian_com_file(route="# opt freq uff")
        fake = FakeGaussian(path)
        assert fake.input_object.functional is None
        assert fake.input_object.semiempirical is None
        assert fake.input_object.ab_initio is None
        fake.run()
        output = Path(fake.output_filepath).read_text(encoding="utf-8")
        assert "E(Unknow Method)" in output


class TestSubResourceOverrides:
    def test_cli_resources_reach_submission_server(
        self, monkeypatch, invoke_gaussian_opt_cli, captured
    ):
        fake_server = Server(
            name="dummy",
            NUM_CORES=2,
            NUM_GPUS=0,
            MEM_GB=8,
            NUM_HOURS=1,
            QUEUE_NAME="normal",
        )

        def _capture_script(self, job, cli_args, **kwargs):
            captured.update(
                server=self,
                num_cores=self.num_cores,
                num_gpus=self.num_gpus,
                mem_gb=self.mem_gb,
                num_hours=self.num_hours,
                queue_name=self.queue_name,
            )

        monkeypatch.setattr(
            Server,
            "check_running_jobs",
            lambda self, job: None,
        )
        monkeypatch.setattr(
            Server,
            "_write_submission_script",
            _capture_script,
        )
        monkeypatch.setattr(
            Server,
            "current",
            classmethod(lambda cls: fake_server),
        )

        result = invoke_gaussian_opt_cli(
            sub,
            [
                "--test",
                "--num-cores",
                "7",
                "--num-gpus",
                "2",
                "--mem-gb",
                "23",
                "--time-hours",
                "12.5",
                "--queue",
                "debug",
            ],
        )

        assert result.exit_code == 0, result.output
        assert captured["server"] is fake_server
        assert captured["num_cores"] == 7
        assert captured["num_gpus"] == 2
        assert captured["mem_gb"] == 23
        assert captured["num_hours"] == 12.5
        assert captured["queue_name"] == "debug"

    def test_cli_resources_reach_array_submission_server(
        self,
        monkeypatch,
        multiple_molecules_xyz_file,
        gaussian_project_config_dir,
    ):
        """Array (--run-in-parallel) batches must also submit through the
        configured server, so per-task scheduler directives honour CLI
        resource overrides like the single-job path does."""
        monkeypatch.setenv(
            "CHEMSMART_CONFIG_DIR", str(gaussian_project_config_dir)
        )
        configured = []

        def _fresh_server(name):
            # Like a YAML lookup: every call builds a new, unconfigured
            # Server, so only the instance sub() configured has overrides.
            server = Server(
                name=name,
                NUM_CORES=2,
                NUM_GPUS=0,
                MEM_GB=8,
                NUM_HOURS=1,
                QUEUE_NAME="normal",
            )
            configured.append(server)
            return server

        captured = {}

        def _capture_batch(self, batch_job, policy=None, **kwargs):
            captured.update(
                server=self,
                num_children=len(batch_job.jobs),
                num_cores=self.num_cores,
                mem_gb=self.mem_gb,
                num_hours=self.num_hours,
                queue_name=self.queue_name,
            )

        monkeypatch.setattr(Server, "submit_batch", _capture_batch)
        monkeypatch.setattr(
            Server, "from_servername", staticmethod(_fresh_server)
        )

        result = CliRunner().invoke(
            sub,
            [
                "--server",
                "dummy",
                "--test",
                "--run-in-parallel",
                "-M",
                "2",
                "--num-cores",
                "7",
                "--mem-gb",
                "23",
                "--time-hours",
                "12.5",
                "--queue",
                "debug",
                "gaussian",
                "-p",
                "test",
                "-f",
                multiple_molecules_xyz_file,
                "-i",
                "1,2",
                "-c",
                "0",
                "-m",
                "1",
                "opt",
            ],
        )

        assert result.exit_code == 0, result.output
        assert captured["server"] is configured[0]
        assert captured["num_children"] == 2
        assert captured["num_cores"] == 7
        assert captured["mem_gb"] == 23
        assert captured["num_hours"] == 12.5
        assert captured["queue_name"] == "debug"


class TestJobRunnerConstruction:
    def test_rejects_invalid_server_type(self, make_concrete_jobrunner):
        with pytest.raises(ValueError, match="server must be instance"):
            make_concrete_jobrunner(server=12345)

    def test_accepts_server_instance(
        self, pbs_server, make_concrete_jobrunner
    ):
        runner = make_concrete_jobrunner()
        assert runner.server is pbs_server

    def test_num_cores_defaults_from_server(
        self, pbs_server, make_concrete_jobrunner
    ):
        runner = make_concrete_jobrunner()
        assert runner.num_cores == pbs_server.num_cores

    def test_num_cores_explicit_override(self, make_concrete_jobrunner):
        runner = make_concrete_jobrunner(num_cores=99)
        assert runner.num_cores == 99

    def test_repr_contains_class_and_server(self, concrete_jobrunner):
        text = repr(concrete_jobrunner)
        assert ConcreteJobRunner.__name__ in text

    def test_server_as_string_resolves_via_from_servername(
        self, make_concrete_jobrunner
    ):
        fake_server = MagicMock(spec=Server)
        fake_server.num_cores = 8
        fake_server.num_gpus = 0
        fake_server.mem_gb = 32
        with patch.object(
            Server, "from_servername", return_value=fake_server
        ) as mock_from_servername:
            runner = make_concrete_jobrunner(server="myserver")
        mock_from_servername.assert_called_once_with("myserver")
        assert runner.server is fake_server

    def test_num_gpus_explicit_override(self, make_concrete_jobrunner):
        runner = make_concrete_jobrunner(num_gpus=3)
        assert runner.num_gpus == 3

    def test_mem_gb_explicit_override(self, make_concrete_jobrunner):
        runner = make_concrete_jobrunner(mem_gb=256)
        assert runner.mem_gb == 256

    def test_servername_property_delegates_to_server(self, concrete_jobrunner):
        assert concrete_jobrunner.servername == concrete_jobrunner.server.name


class TestJobRunnerScratchDirSetter:
    def test_setter_rejects_nonexistent_path(self, concrete_jobrunner):
        with pytest.raises(FileNotFoundError):
            concrete_jobrunner.scratch_dir = "/path/does/not/exist/anywhere"

    def test_setter_accepts_existing_path(self, concrete_jobrunner, tmp_path):
        concrete_jobrunner.scratch_dir = str(tmp_path)
        assert concrete_jobrunner._scratch_dir == str(tmp_path)

    def test_setter_expands_user_home(self, concrete_jobrunner):
        # Should not raise for a bare "~" (always exists) and should be
        # expanded to an absolute path.
        concrete_jobrunner.scratch_dir = "~"
        assert concrete_jobrunner._scratch_dir == os.path.expanduser("~")

    def test_setter_accepts_none_without_validation(self, concrete_jobrunner):
        """Covers the setter's `if value is not None:` False arm: a
        None value skips expanduser/exists-check entirely."""
        concrete_jobrunner._scratch_dir = "/some/previous/value"
        concrete_jobrunner.scratch_dir = None
        assert concrete_jobrunner._scratch_dir is None

    def test_getter_computes_and_caches_when_unset(
        self, pbs_server, tmp_path, make_concrete_jobrunner
    ):
        """Covers the getter's `if self._scratch_dir is None:` branch:
        the first access to .scratch_dir must resolve and cache it via
        _set_scratch(), rather than staying None forever."""
        with patch.object(type(pbs_server), "scratch_dir", new=str(tmp_path)):
            runner = make_concrete_jobrunner(scratch=True)
            assert runner._scratch_dir is None
            resolved = runner.scratch_dir
        assert resolved == str(tmp_path)
        assert runner._scratch_dir == str(tmp_path)


class TestJobRunnerSetScratch:
    def test_uses_explicit_scratch_dir_when_set(
        self, tmp_path, make_concrete_jobrunner
    ):
        runner = make_concrete_jobrunner(
            scratch=True, scratch_dir=str(tmp_path)
        )
        assert runner._scratch_dir == str(tmp_path)

    def test_disables_scratch_when_no_source_available(
        self, pbs_server, make_concrete_jobrunner
    ):
        with (
            patch.object(type(pbs_server), "scratch_dir", new=None),
            patch("chemsmart.jobs.runner.user_settings") as mock_user_settings,
        ):
            mock_user_settings.scratch = None
            runner = make_concrete_jobrunner(scratch=True)
        assert runner.scratch is False

    def test_disables_scratch_when_resolved_directory_missing(
        self, pbs_server, make_concrete_jobrunner
    ):
        with patch.object(
            type(pbs_server), "scratch_dir", new="/does/not/exist/at/all"
        ):
            runner = make_concrete_jobrunner(scratch=True)
        assert runner.scratch is False


class TestJobRunnerRunOrchestration:
    def test_run_calls_hooks_in_order(self, concrete_jobrunner):
        job = MagicMock()
        calls = []
        concrete_jobrunner._prerun = MagicMock(
            side_effect=lambda j: calls.append("prerun")
        )
        concrete_jobrunner._write_input = MagicMock(
            side_effect=lambda j: calls.append("write_input")
        )
        concrete_jobrunner._get_command = MagicMock(
            side_effect=lambda j: calls.append("get_command") or "cmd"
        )
        concrete_jobrunner._update_os_environ = MagicMock(
            side_effect=lambda j: calls.append("update_env") or {}
        )
        concrete_jobrunner._create_process = MagicMock(
            side_effect=lambda j, command, env: calls.append("create_process")
            or MagicMock()
        )
        concrete_jobrunner._run = MagicMock(
            side_effect=lambda p, **kw: calls.append("run")
        )
        concrete_jobrunner._postrun = MagicMock(
            side_effect=lambda j: calls.append("postrun")
        )
        concrete_jobrunner._postrun_cleanup = MagicMock(
            side_effect=lambda j: calls.append("postrun_cleanup")
        )

        concrete_jobrunner.run(job)

        assert calls == [
            "prerun",
            "write_input",
            "get_command",
            "update_env",
            "create_process",
            "run",
            "postrun",
            "postrun_cleanup",
        ]

    def test_default_run_communicates_and_polls_process(
        self, concrete_jobrunner
    ):
        process = MagicMock()
        process.poll.return_value = 0
        result = concrete_jobrunner._run(process)
        process.communicate.assert_called_once()
        process.poll.assert_called_once()
        assert result == 0

    def test_prerun_write_input_postrun_are_no_ops_by_default(
        self, concrete_jobrunner
    ):
        """The concrete runner doesn't override these optional hooks, so
        the base class's own pass-through bodies run for real."""
        job = MagicMock()
        assert concrete_jobrunner._prerun(job) is None
        assert concrete_jobrunner._write_input(job) is None
        assert concrete_jobrunner._postrun(job) is None

    def test_run_raises_job_failed_error_after_postrun_on_nonzero_exit(
        self, concrete_jobrunner
    ):
        job = MagicMock(label="orca_sp")
        job.is_complete.return_value = False
        calls = []
        concrete_jobrunner.job_errfile = "/tmp/orca_sp.err"
        concrete_jobrunner._run = MagicMock(return_value=1)
        concrete_jobrunner._postrun = MagicMock(
            side_effect=lambda j: calls.append("postrun")
        )
        concrete_jobrunner._postrun_cleanup = MagicMock(
            side_effect=lambda j: calls.append("cleanup")
        )

        with pytest.raises(
            JobFailedError,
            match="failed for job 'orca_sp' with exit code 1",
        ):
            concrete_jobrunner.run(job)

        assert calls == ["postrun", "cleanup"]

    def test_run_raises_job_failed_error_when_exit_zero_but_incomplete(
        self, concrete_jobrunner
    ):
        job = MagicMock(label="g16_opt")
        job.is_complete.return_value = False
        concrete_jobrunner._run = MagicMock(return_value=0)

        with pytest.raises(
            JobFailedError, match="job 'g16_opt' did not complete normally"
        ):
            concrete_jobrunner.run(job)

    def test_run_succeeds_when_exit_zero_and_complete(
        self, concrete_jobrunner
    ):
        job = MagicMock(label="xtb_sp")
        job.is_complete.return_value = True
        concrete_jobrunner._run = MagicMock(return_value=0)

        concrete_jobrunner.run(job)


class TestUpdateOsEnviron:
    def test_no_executable_returns_plain_environ_copy(
        self, concrete_jobrunner
    ):
        job = MagicMock()
        env = concrete_jobrunner._update_os_environ(job)
        assert env == dict(os.environ)

    def test_empty_executable_env_returns_plain_environ_copy(
        self, concrete_jobrunner
    ):
        job = MagicMock()
        with patch.object(
            ConcreteJobRunner,
            "executable",
            new=property(lambda self: MagicMock(env={})),
        ):
            env = concrete_jobrunner._update_os_environ(job)
        assert env == dict(os.environ)

    def test_executable_env_vars_are_applied_with_user_expansion(
        self, concrete_jobrunner
    ):
        job = MagicMock()
        with patch.object(
            ConcreteJobRunner,
            "executable",
            new=property(
                lambda self: MagicMock(
                    env={"MY_STR_VAR": "~/mydir", "MY_INT_VAR": 5}
                )
            ),
        ):
            env = concrete_jobrunner._update_os_environ(job)
        assert env["MY_STR_VAR"] == os.path.expanduser("~/mydir")
        assert env["MY_INT_VAR"] == "5"


class TestJobRunnerCopy:
    def test_copy_returns_shallow_copy(self, concrete_jobrunner):
        copied = concrete_jobrunner.copy()
        assert copied is not concrete_jobrunner
        assert copied.server is concrete_jobrunner.server


class TestJobRunnerFromJob:
    def test_from_job_dispatches_to_registered_runner(self, pbs_server):
        from chemsmart.jobs.thermochemistry.job import ThermochemistryJob
        from chemsmart.jobs.thermochemistry.runner import (
            ThermochemistryJobRunner,
        )

        job = MagicMock(spec=ThermochemistryJob)
        job.TYPE = "thermochemistry"

        result = JobRunner.from_job(job, server=pbs_server, fake=True)
        assert isinstance(result, ThermochemistryJobRunner)

    def test_from_job_raises_for_unknown_jobtype(self, pbs_server):
        job = MagicMock()
        job.TYPE = "totally_unregistered_jobtype_xyz"
        with pytest.raises(ValueError, match="Could not find any runners"):
            JobRunner.from_job(job, server=pbs_server)

    def test_from_job_treats_notimplemented_jobtypes_as_empty_list(
        self, pbs_server
    ):
        """A registered runner subclass that never overrides JOBTYPES
        (still NotImplemented) must be treated as supporting no
        jobtypes, not crash the `jobtype in runner_jobtypes` check."""

        class _RunnerWithoutJobtypes(JobRunner):
            PROGRAM = "concrete_no_jobtypes"
            FAKE = False
            SCRATCH = False

            @property
            def executable(self):
                return None

            def _get_command(self, job):
                return "echo hi"

            def _create_process(self, job, command, env):
                return MagicMock()

        job = MagicMock()
        job.TYPE = "concrete_runner_type"
        result = JobRunner.from_job(job, server=pbs_server, fake=True)
        assert isinstance(result, ConcreteJobRunner)


class TestJobRunnerErrFileCleanup:
    def test_remove_err_files_removes_existing_suffixes(
        self, concrete_jobrunner, tmp_path
    ):
        job = MagicMock()
        job.folder = str(tmp_path)
        job.label = "myjob"
        for suffix in [".err", ".pbserr", ".slurmerr"]:
            (tmp_path / f"myjob{suffix}").write_text("x", encoding="utf-8")

        concrete_jobrunner._remove_err_files(job)

        for suffix in [".err", ".pbserr", ".slurmerr"]:
            assert not (tmp_path / f"myjob{suffix}").exists()

    def test_remove_err_files_no_op_when_missing(
        self, concrete_jobrunner, tmp_path
    ):
        job = MagicMock()
        job.folder = str(tmp_path)
        job.label = "myjob"
        # Should not raise even though no err files exist.
        concrete_jobrunner._remove_err_files(job)

    def test_append_suffix_to_job_label_appends_once(self, concrete_jobrunner):
        job = MagicMock()
        job.label = "myjob"
        concrete_jobrunner._append_suffix_to_job_label(job, "_fake")
        assert job.label == "myjob_fake"
        concrete_jobrunner._append_suffix_to_job_label(job, "_fake")
        assert job.label == "myjob_fake"

    def test_append_suffix_no_op_for_falsy_suffix(self, concrete_jobrunner):
        job = MagicMock()
        job.label = "myjob"
        concrete_jobrunner._append_suffix_to_job_label(job, "")
        assert job.label == "myjob"


class TestJobRunnerPostrunCleanup:
    def test_cleanup_removes_err_files_when_complete(self, concrete_jobrunner):
        job = MagicMock()
        job.is_complete.return_value = True
        concrete_jobrunner._remove_err_files = MagicMock()
        concrete_jobrunner._delete_scratch_directory = MagicMock()
        concrete_jobrunner.scratch = False

        concrete_jobrunner._postrun_cleanup(job)

        concrete_jobrunner._remove_err_files.assert_called_once_with(job)
        concrete_jobrunner._delete_scratch_directory.assert_not_called()

    def test_cleanup_no_op_when_incomplete(self, concrete_jobrunner):
        job = MagicMock()
        job.is_complete.return_value = False
        concrete_jobrunner._remove_err_files = MagicMock()

        concrete_jobrunner._postrun_cleanup(job)

        concrete_jobrunner._remove_err_files.assert_not_called()

    def test_cleanup_deletes_scratch_when_enabled(self, concrete_jobrunner):
        job = MagicMock()
        job.is_complete.return_value = True
        concrete_jobrunner._remove_err_files = MagicMock()
        concrete_jobrunner._delete_scratch_directory = MagicMock()
        concrete_jobrunner.scratch = True
        concrete_jobrunner.delete_scratch = True

        concrete_jobrunner._postrun_cleanup(job)

        concrete_jobrunner._delete_scratch_directory.assert_called_once()


class TestJobRunnerDeleteScratchDirectory:
    def test_no_op_without_running_directory_attr(self, concrete_jobrunner):
        # concrete_jobrunner has no `running_directory` set at all.
        concrete_jobrunner._delete_scratch_directory()  # should not raise

    def test_refuses_when_running_directory_equals_scratch_root(
        self, concrete_jobrunner, tmp_path
    ):
        concrete_jobrunner.running_directory = str(tmp_path)
        concrete_jobrunner._scratch_dir = str(tmp_path)
        with patch("chemsmart.jobs.runner.rmtree") as mock_rmtree:
            concrete_jobrunner._delete_scratch_directory()
        mock_rmtree.assert_not_called()

    def test_refuses_when_running_directory_outside_scratch(
        self, concrete_jobrunner, tmp_path
    ):
        scratch_root = tmp_path / "scratch"
        scratch_root.mkdir()
        outside_dir = tmp_path / "outside"
        outside_dir.mkdir()

        concrete_jobrunner.running_directory = str(outside_dir)
        concrete_jobrunner._scratch_dir = str(scratch_root)
        with patch("chemsmart.jobs.runner.rmtree") as mock_rmtree:
            concrete_jobrunner._delete_scratch_directory()
        mock_rmtree.assert_not_called()
        assert outside_dir.exists()

    def test_deletes_when_running_directory_inside_scratch(
        self, concrete_jobrunner, tmp_path
    ):
        scratch_root = tmp_path / "scratch"
        job_dir = scratch_root / "myjob"
        job_dir.mkdir(parents=True)

        concrete_jobrunner.running_directory = str(job_dir)
        concrete_jobrunner._scratch_dir = str(scratch_root)

        concrete_jobrunner._delete_scratch_directory()

        assert not job_dir.exists()
        assert scratch_root.exists()

    def test_logs_error_when_scratch_dir_missing(
        self, concrete_jobrunner, tmp_path, caplog
    ):
        """Covers the `if not sd.exists() or not sd.is_dir():` branch:
        running_directory exists, but the resolved scratch_dir itself
        doesn't -- refuse to proceed instead of raising."""
        running_dir = tmp_path / "running"
        running_dir.mkdir()

        concrete_jobrunner.running_directory = str(running_dir)
        concrete_jobrunner._scratch_dir = str(
            tmp_path / "does_not_exist_scratch"
        )

        with (
            patch("chemsmart.jobs.runner.rmtree") as mock_rmtree,
            caplog.at_level("ERROR"),
        ):
            concrete_jobrunner._delete_scratch_directory()

        mock_rmtree.assert_not_called()
        assert "doesn't exist or is not a directory" in caplog.text

    def test_rmtree_failure_is_logged_not_raised(
        self, concrete_jobrunner, tmp_path
    ):
        scratch_root = tmp_path / "scratch"
        job_dir = scratch_root / "myjob"
        job_dir.mkdir(parents=True)

        concrete_jobrunner.running_directory = str(job_dir)
        concrete_jobrunner._scratch_dir = str(scratch_root)

        with patch(
            "chemsmart.jobs.runner.rmtree",
            side_effect=OSError("simulated rmtree failure"),
        ):
            concrete_jobrunner._delete_scratch_directory()  # should not raise


class TestModuleLevelHelpers:
    def test_array_concurrency_limit_from_env(self, monkeypatch):
        monkeypatch.setenv("CHEMSMART_MAX_SUBMITTERS", "7")
        assert get_configured_array_concurrency_limit(jobrunner=None) == 7

    def test_array_concurrency_limit_ignores_num_cores(self, monkeypatch):
        """Cores per task and array concurrency are unrelated."""
        monkeypatch.delenv("CHEMSMART_MAX_SUBMITTERS", raising=False)
        runner = MagicMock(spec=["num_cores"])
        runner.num_cores = 4
        assert get_configured_array_concurrency_limit(jobrunner=runner) is None

    def test_array_concurrency_limit_zero_env_falls_through(self, monkeypatch):
        """A non-positive env value is treated as unset (covers
        positive_int_or_none's `parsed <= 0` branch), falling through
        to the next resolution step instead of returning 0."""
        monkeypatch.setenv("CHEMSMART_MAX_SUBMITTERS", "0")
        runner = MagicMock(spec=["max_submitters"])
        runner.max_submitters = 5
        assert get_configured_array_concurrency_limit(jobrunner=runner) == 5

    def test_array_concurrency_limit_from_runner_max_submitters(
        self, monkeypatch
    ):
        monkeypatch.delenv("CHEMSMART_MAX_SUBMITTERS", raising=False)
        runner = MagicMock(spec=["max_submitters"])
        runner.max_submitters = 9
        assert get_configured_array_concurrency_limit(jobrunner=runner) == 9

    def test_array_concurrency_limit_from_server_max_submitters(
        self, monkeypatch, pbs_server
    ):
        monkeypatch.delenv("CHEMSMART_MAX_SUBMITTERS", raising=False)
        runner = JobRunner(server=pbs_server, fake=True)
        monkeypatch.setattr(
            type(pbs_server), "max_submitters", 6, raising=False
        )
        assert get_configured_array_concurrency_limit(jobrunner=runner) == 6

    def test_array_concurrency_limit_none_when_unset(self, monkeypatch):
        monkeypatch.delenv("CHEMSMART_MAX_SUBMITTERS", raising=False)
        with patch("os.cpu_count", return_value=16):
            assert (
                get_configured_array_concurrency_limit(jobrunner=None) is None
            )


class TestDecidePhaseTransition:
    def test_proceeds_with_no_failures(self):
        decision = decide_phase_transition(phase_name="opt")
        assert decision.proceed is True
        assert decision.should_raise is False

    def test_raises_on_failures(self):
        decision = decide_phase_transition(
            phase_name="opt", failures=["worker1 failed"]
        )
        assert decision.proceed is False
        assert decision.should_raise is True
        assert "worker1 failed" in decision.message

    def test_halts_without_raising_when_incomplete_required(self):
        decision = decide_phase_transition(
            phase_name="opt", require_complete=True, is_complete=False
        )
        assert decision.proceed is False
        assert decision.should_raise is False
        assert "incomplete" in decision.message


class TestExecutableClassForProgram:
    def test_falsy_program_returns_none(self):
        assert _executable_class_for_program(None) is None
        assert _executable_class_for_program("") is None

    def test_notimplemented_program_returns_none(self):
        assert _executable_class_for_program(NotImplemented) is None


class TestRunPhaseJobs:
    def test_delegates_to_job_execute_phase_jobs(self):
        with patch(
            "chemsmart.jobs.runner.Job._execute_phase_jobs"
        ) as mock_execute:
            run_phase_jobs(
                parent_runner="runner-sentinel",
                jobs=["job1"],
                stop_on_incomplete=True,
                phase_label="opt",
            )
        mock_execute.assert_called_once_with(
            parent_runner="runner-sentinel",
            jobs=["job1"],
            jobs_factory=None,
            stop_on_incomplete=True,
            before_run=None,
            logger_obj=None,
            phase_label="opt",
        )


@pytest.mark.parametrize("explicit_source", [False, True])
def test_orca_mecp_stages_orbital_guess(tmp_path, explicit_source):
    folder = tmp_path / "job"
    scratch = tmp_path / "scratch"
    folder.mkdir()
    scratch.mkdir()
    source = folder / "state.gbw"
    source.write_bytes(b"reference orbitals")
    inp = scratch / "crossing.inp"
    inp.write_text('%mecp\n moinp "state.gbw"\nend\n', encoding="utf-8")
    runner = object.__new__(ORCAJobRunner)
    runner.scratch = True
    runner.scratch_dir = str(scratch)
    runner.running_directory = str(scratch)
    runner.job_inputfile = str(inp)
    job = SimpleNamespace(
        folder=str(folder),
        inputfile=str(inp),
        settings=SimpleNamespace(
            moinp=str(source) if explicit_source else None
        ),
    )
    runner._copy_over_extra_files(job)
    assert (scratch / "state.gbw").read_bytes() == source.read_bytes()
    source.unlink()
    with pytest.raises(FileNotFoundError, match="orbital file does not exist"):
        runner._copy_over_extra_files(job)


def test_gaussian_analytic_hessian_requires_checkpoint(tmp_path):
    runner = object.__new__(GaussianJobRunner)
    job = SimpleNamespace(chkfile=str(tmp_path / "missing.chk"))
    with pytest.raises(RuntimeError, match="Missing analytic checkpoint"):
        runner.format_hessian_checkpoint(job)


@pytest.mark.parametrize(
    "error", [OSError("disk error"), ValueError("invalid report")]
)
def test_orca_postrun_logs_quality_report_failure(error, caplog):
    runner = object.__new__(ORCAJobRunner)
    runner.scratch = False
    job = SimpleNamespace(
        TYPE="orcamecp", log_results=MagicMock(side_effect=error)
    )
    runner._postrun(job)
    job.log_results.assert_called_once_with()
    assert "Failed to write ORCA MECP quality report" in caplog.text


def test_gaussian_postrun_preserves_custom_checkpoint_name(tmp_path):
    scratch = tmp_path / "scratch"
    folder = tmp_path / "job"
    scratch.mkdir()
    folder.mkdir()
    checkpoint = scratch / "shared_A.chk"
    checkpoint.write_bytes(b"analytic reference")
    runner = object.__new__(GaussianJobRunner)
    runner.scratch = True
    runner.running_directory = str(scratch)
    runner.job_chkfile = str(checkpoint)
    runner._postrun(
        SimpleNamespace(folder=str(folder), label="crossing_step1_A")
    )
    assert (folder / checkpoint.name).read_bytes() == checkpoint.read_bytes()


def test_gaussian_input_stages_reference_checkpoint(tmp_path, monkeypatch):
    from chemsmart.jobs.gaussian import writer as writer_module

    source = tmp_path / "reference.chk"
    source.write_bytes(b"reference wavefunction")
    target = tmp_path / "scratch"
    target.mkdir()
    runner = object.__new__(GaussianJobRunner)
    runner.scratch = True
    runner.running_directory = str(target)
    writer = MagicMock()
    monkeypatch.setattr(
        writer_module, "GaussianInputWriter", lambda job: writer
    )
    runner._write_input(SimpleNamespace(oldchkfile=str(source)))
    writer.write.assert_called_once_with(target_directory=str(target))
    assert (target / source.name).read_bytes() == source.read_bytes()
    monkeypatch.setattr(
        GaussianJobRunner, "scratch_dir", property(lambda self: None)
    )
    with pytest.raises(ValueError, match="scratch directory is required"):
        runner._scratch_job_directory(SimpleNamespace())


class TestParallelFlagHelpText:
    def test_run_help_describes_serial_batch_default(self):
        result = CliRunner().invoke(run, ["--help"])
        assert result.exit_code == 0
        help_text = " ".join(result.output.split())
        assert (
            "Batch children always run serially with full resources"
            in help_text
        )
        assert "use chemsmart sub for cluster concurrency" in help_text
        assert "Max concurrent SLURM array tasks" not in help_text

    def test_sub_help_describes_array_concurrency(self):
        result = CliRunner().invoke(sub, ["--help"])
        assert result.exit_code == 0
        help_text = " ".join(result.output.split())
        assert "cap concurrency with -M/--max-tasks" in help_text
        assert "Batch children always run serially" not in help_text


class TestJobrunnerOptionsDecorator:
    """``click_jobrunner_options`` works bare or with an entry point."""

    @staticmethod
    def _help_for(command):
        result = CliRunner().invoke(command, ["--help"])
        assert result.exit_code == 0, result.output
        return " ".join(result.output.split())

    def test_factory_without_entry_point_documents_both_commands(self):
        import click

        from chemsmart.cli.jobrunner import click_jobrunner_options

        @click.command()
        @click_jobrunner_options()
        def cmd(**kwargs):
            pass

        help_text = self._help_for(cmd)
        assert "cap concurrency with -M/--max-tasks" in help_text
        assert "Batch children always run serially" in help_text

    def test_bare_decorator_passes_options_through(self):
        import click

        from chemsmart.cli.jobrunner import click_jobrunner_options

        seen = {}

        @click.command()
        @click_jobrunner_options
        def cmd(**kwargs):
            seen.update(kwargs)

        result = CliRunner().invoke(cmd, ["-M", "3", "--run-in-parallel"])
        assert result.exit_code == 0, result.output
        assert seen["array_concurrency"] == 3


class TestMaxTasksCliOptions:
    def test_sub_cli_accepts_m_short_flag_without_warning(self, caplog):
        caplog.set_level("WARNING")
        result = CliRunner().invoke(
            sub,
            ["-M", "2", "gaussian", "--help"],
        )
        assert result.exit_code == 0
        assert not any(
            "deprecated" in record.message.lower() for record in caplog.records
        )

    def test_sub_cli_accepts_max_tasks_long_form_without_warning(self, caplog):
        caplog.set_level("WARNING")
        result = CliRunner().invoke(
            sub,
            ["--max-tasks", "2", "gaussian", "--help"],
        )
        assert result.exit_code == 0
        assert not any(
            "deprecated" in record.message.lower() for record in caplog.records
        )

    def test_sub_cli_accepts_max_concurrency_alias_without_warning(
        self, caplog
    ):
        caplog.set_level("WARNING")
        result = CliRunner().invoke(
            sub,
            ["--max-concurrency", "2", "gaussian", "--help"],
        )
        assert result.exit_code == 0
        assert not any(
            "deprecated" in record.message.lower() for record in caplog.records
        )
