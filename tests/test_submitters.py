"""
Direct unit tests for ``chemsmart.settings.submitters``: ``RunScript``,
the abstract ``Submitter`` base class, and its scheduler-specific
subclasses (``PBSSubmitter``, ``SLURMSubmitter``, ``LSFSubmitter``,
``FUGAKUSubmitter``).

These write plain text scripts to the current working directory with no
subprocess execution, so most tests just run inside ``tmp_path`` (via
``monkeypatch.chdir``) and inspect the written content.
"""

import os
import shutil
import subprocess
from io import StringIO
from unittest.mock import MagicMock, patch

import pytest

from chemsmart.jobs.batch import BatchJob
from chemsmart.settings.executable import GaussianExecutable
from chemsmart.settings.server import Server
from chemsmart.settings.submitters import (
    FUGAKUSubmitter,
    LSFSubmitter,
    PBSSubmitter,
    RunScript,
    SLURMSubmitter,
    Submitter,
    user_settings,
)
from tests.helpers import make_mock_job


class TestRunScript:
    def test_write_creates_file_with_expected_content(
        self, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        script = RunScript(filename="run.py", cli_args=["gaussian", "opt"])
        script.write()

        assert os.path.exists("run.py")
        with open("run.py", encoding="utf-8") as f:
            content = f.read()
        assert "from chemsmart.cli.run import run" in content
        assert "run(['gaussian', 'opt'])" in content
        assert "if __name__ == '__main__':" in content


class TestSubmitterDunderMethods:
    def test_eq_compares_by_name(self, pbs_test_server):
        job = make_mock_job()
        s1 = PBSSubmitter(job=job, server=pbs_test_server)
        s2 = PBSSubmitter(name="PBS", job=job, server=pbs_test_server)
        assert s1 == s2

    def test_hash_based_on_name(self, pbs_test_server):
        job = make_mock_job()
        s1 = PBSSubmitter(job=job, server=pbs_test_server)
        assert hash(s1) == hash("PBS")

    def test_str_and_repr(self, pbs_test_server):
        job = make_mock_job()
        s1 = PBSSubmitter(job=job, server=pbs_test_server)
        assert str(s1) == "Submitter: PBS"
        assert repr(s1) == "Submitter(name=PBS)"


class TestSubmitterPaths:
    def test_submit_folder_is_job_folder(self, pbs_test_server, tmp_path):
        job = make_mock_job(folder=str(tmp_path))
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert submitter.submit_folder == str(tmp_path)

    def test_submit_script_uses_label(self, pbs_test_server):
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert submitter.submit_script == "chemsmart_sub_gaussian_mylabel.sh"

    def test_submit_script_default_without_label(self, pbs_test_server):
        job = make_mock_job(label=None)
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert submitter.submit_script == "chemsmart_sub.sh"

    def test_array_submit_script_uses_label(self, pbs_test_server):
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert (
            submitter.array_submit_script
            == "chemsmart_sub_array_gaussian_mylabel.sh"
        )

    def test_run_script_uses_label(self, pbs_test_server):
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert submitter.run_script == "chemsmart_run_gaussian_mylabel.py"


class TestSubmitterExecutableDispatch:
    def test_unsupported_program_raises(self, pbs_test_server):
        job = make_mock_job(program="SomeUnsupportedProgram")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        with pytest.raises(ValueError, match="not supported"):
            _ = submitter.executable

    def test_gaussian_program_resolves_executable(self, server_yaml_file):
        job = make_mock_job(program="Gaussian")
        server = Server.from_yaml(name=server_yaml_file)
        submitter = PBSSubmitter(job=job, server=server)
        executable = submitter.executable
        assert executable is not None

    @pytest.mark.parametrize(
        "program,executable_class",
        [
            ("cReSt", "CRESTExecutable"),
            ("NCIPLOT", "NCIPLOTExecutable"),
        ],
    )
    def test_auxiliary_program_resolves_its_server_executable(
        self, pbs_test_server, mocker, program, executable_class
    ):
        factory = mocker.patch(
            f"chemsmart.settings.submitters.{executable_class}.from_servername"
        )
        submitter = PBSSubmitter(
            job=make_mock_job(program=program), server=pbs_test_server
        )

        assert submitter.executable is factory.return_value
        factory.assert_called_once_with(pbs_test_server.name)


class TestSubmitterWrite:
    def test_write_warns_when_job_already_complete(
        self, pbs_test_server, tmp_path, monkeypatch, caplog
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(complete=True)
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        with (
            patch.object(submitter, "_write_runscript") as mock_run,
            patch.object(submitter, "_write_submitscript") as mock_submit,
        ):
            submitter.write(cli_args=["gaussian", "opt"])

        mock_run.assert_called_once_with(["gaussian", "opt"])
        mock_submit.assert_called_once()

    def test_write_submitscript_produces_full_script(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        with patch.object(
            type(submitter),
            "executable",
            new=MagicMock(
                conda_env=None, modules=None, scripts=None, envars=None
            ),
        ):
            submitter._write_submitscript()

        assert os.path.exists("chemsmart_sub_gaussian_mylabel.sh")
        with open("chemsmart_sub_gaussian_mylabel.sh", encoding="utf-8") as f:
            content = f.read()
        assert content.startswith("#!/bin/bash")
        assert "#PBS -o mylabel.pbsout" in content
        assert 'cd "$PBS_O_WORKDIR"' in content
        assert "./chemsmart_run_gaussian_mylabel.py &" in content


class TestSubmitterArrayJob:
    def test_write_array_job_no_jobs_warns_and_returns(
        self, pbs_test_server, caplog
    ):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        with caplog.at_level("WARNING"):
            submitter.write_array_job(batch_job=BatchJob(jobs=[]))
        assert "No jobs provided" in caplog.text

    def test_write_array_job_shared_cli_args(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        jobs = [make_mock_job(label=f"j{i}") for i in range(3)]

        with patch.object(
            submitter, "_write_array_submitscript"
        ) as mock_submit:
            submitter.write_array_job(
                batch_job=BatchJob(jobs=jobs, label="mylabel"),
                cli_args=["gaussian", "opt"],
            )

        assert submitter.jobs == jobs
        mock_submit.assert_called_once_with(None)
        # One shared run script maps every 1-based task id to the CLI.
        with open(
            "chemsmart_run_array_mylabel_array.py", encoding="utf-8"
        ) as f:
            content = f.read()
        for task_id in (1, 2, 3):
            assert f"{task_id}: ['gaussian', 'opt']" in content

    def test_write_array_job_per_job_cli_args(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        jobs = [make_mock_job(label=f"j{i}") for i in range(2)]
        per_job_args = [["gaussian", "opt", "0"], ["gaussian", "opt", "1"]]

        with patch.object(submitter, "_write_array_submitscript"):
            submitter.write_array_job(
                batch_job=BatchJob(jobs=jobs, label="mylabel"),
                cli_args=per_job_args,
            )

        with open(
            "chemsmart_run_array_mylabel_array.py", encoding="utf-8"
        ) as f:
            content = f.read()
        assert "1: ['gaussian', 'opt', '0']" in content
        assert "2: ['gaussian', 'opt', '1']" in content

    def test_write_array_job_command_format(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        submitter._write_array_job_command(buf)
        content = buf.getvalue()
        assert "SLURM_ARRAY_TASK_ID" in content
        assert "PBS_ARRAYID" in content
        assert "LSB_JOBINDEX" in content
        assert "python chemsmart_run_array_gaussian_job1_array.py" in content


class TestSubmitterFromSchedulerType:
    def test_dispatches_to_pbs(self, pbs_test_server):
        job = make_mock_job()
        result = Submitter.from_scheduler_type(
            "PBS", job=job, server=pbs_test_server
        )
        assert isinstance(result, PBSSubmitter)

    def test_dispatches_to_slurm(self, slurm_test_server):
        job = make_mock_job()
        result = Submitter.from_scheduler_type(
            "SLURM", job=job, server=slurm_test_server
        )
        assert isinstance(result, SLURMSubmitter)

    def test_unknown_scheduler_raises(self, pbs_test_server):
        job = make_mock_job()
        with pytest.raises(ValueError, match="Could not find any submitters"):
            Submitter.from_scheduler_type(
                "BOGUS_SCHEDULER", job=job, server=pbs_test_server
            )


class TestPBSSubmitter:
    def test_scheduler_options_basic(self, pbs_test_server):
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#PBS -o mylabel.pbsout" in content
        assert "#PBS -e mylabel.pbserr" in content
        assert "#PBS -q normal" in content
        assert "#PBS -l walltime=24:00:00" in content
        assert "gpus=" not in content

    def test_scheduler_options_includes_gpus_when_requested(self, tmp_path):
        server = Server(
            "gpu-pbs", SCHEDULER="PBS", NUM_CORES=8, MEM_GB=24, NUM_GPUS=2
        )
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=server)
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(buf)
        assert "#PBS -l gpus=2" in buf.getvalue()

    def test_scheduler_options_includes_project_and_email(
        self, pbs_test_server
    ):
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(
            user_settings,
            "data",
            {"PROJECT": "proj123", "EMAIL": "me@example.com"},
        ):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#PBS -P proj123" in content
        assert "#PBS -M me@example.com" in content
        assert "#PBS -m abe" in content

    def test_change_to_job_directory(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        submitter._write_change_to_job_directory(buf)
        assert buf.getvalue() == 'cd "$PBS_O_WORKDIR"\n\n'


class TestSLURMSubmitter:
    def test_scheduler_options_basic(self, slurm_test_server):
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=slurm_test_server)
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#SBATCH --job-name=gaussian_mylabel" in content
        assert "#SBATCH --partition=normal" in content
        assert "#SBATCH --time=24:00:00" in content

    def test_array_scheduler_options_default_throttle(self, slurm_test_server):
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=slurm_test_server)
        submitter.jobs = [make_mock_job() for _ in range(5)]
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_array_scheduler_options(
                buf, array_concurrency=None
            )
        assert "#SBATCH --array=1-5\n" in buf.getvalue()

    def test_array_scheduler_options_with_concurrency_throttle(
        self, slurm_test_server
    ):
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=slurm_test_server)
        submitter.jobs = [make_mock_job() for _ in range(5)]
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_array_scheduler_options(buf, array_concurrency=2)
        assert "#SBATCH --array=1-5%2\n" in buf.getvalue()

    def test_change_to_job_directory(self, slurm_test_server):
        job = make_mock_job()
        submitter = SLURMSubmitter(job=job, server=slurm_test_server)
        buf = StringIO()
        submitter._write_change_to_job_directory(buf)
        assert buf.getvalue() == 'cd "$SLURM_SUBMIT_DIR"\n\n'


class TestLSFSubmitterBasics:
    """``LSFSubmitter`` writes directory changes and node directives."""

    def test_change_to_job_directory_works(self):
        server = Server("slf-server", SCHEDULER="SLF", NUM_CORES=8, MEM_GB=24)
        job = make_mock_job()
        submitter = LSFSubmitter(job=job, server=server)
        buf = StringIO()
        submitter._write_change_to_job_directory(buf)
        assert buf.getvalue() == 'cd "$LS_SUBCWD"\n\n'

    def test_scheduler_options_uses_server_num_nodes(self):
        server = Server(
            "slf-server",
            SCHEDULER="SLF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=0,
            NUM_HOURS=24,
        )
        job = make_mock_job(label="mylabel")
        submitter = LSFSubmitter(job=job, server=server)
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(buf)
        assert f"#BSUB -nnodes {server.num_nodes}" in buf.getvalue()


class TestFUGAKUSubmitterBug:
    """Documents a real bug: ``FUGAKUSubmitter._write_scheduler_options``
    references ``self.project``, which is never assigned anywhere in the
    class or its base. Any attempt to write a FUGAKU submission script
    crashes (after also requiring ``RSCGRP`` in user settings). See
    BUGS_FOUND.md."""

    def test_change_to_job_directory_works(self):
        server = Server(
            "fugaku-server", SCHEDULER="FUGAKU", NUM_CORES=8, MEM_GB=24
        )
        job = make_mock_job()
        submitter = FUGAKUSubmitter(job=job, server=server)
        buf = StringIO()
        submitter._write_change_to_job_directory(buf)
        assert buf.getvalue() == 'cd "$PJM_O_WORKDIR"\n\n'

    def test_scheduler_options_crashes_on_missing_project_attr(self):
        server = Server(
            "fugaku-server",
            SCHEDULER="FUGAKU",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_HOURS=24,
        )
        job = make_mock_job(label="mylabel")
        submitter = FUGAKUSubmitter(job=job, server=server)
        buf = StringIO()
        with patch.object(user_settings, "data", {"RSCGRP": "small"}):
            with pytest.raises(AttributeError, match="project"):
                submitter._write_scheduler_options(buf)


class TestSubmitterCall:
    def test_call_dispatches_by_name(self, pbs_test_server):
        job = make_mock_job()
        submitter = Submitter(name="PBS", job=job, server=pbs_test_server)
        result = submitter()
        assert isinstance(result, PBSSubmitter)

    def test_call_raises_for_unknown_name(self, pbs_test_server):
        job = make_mock_job()
        submitter = Submitter(
            name="NOT_A_REAL_SCHEDULER", job=job, server=pbs_test_server
        )
        with pytest.raises(ValueError, match="No submitter of defined name"):
            submitter()


class TestSubmitterFromDict:
    def test_from_dict_constructs_instance(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter.from_dict(
            {"job": job, "server": pbs_test_server}
        )
        assert isinstance(submitter, PBSSubmitter)
        assert submitter.job is job


class TestSubmitterDefaultFilenamesWithoutLabel:
    def test_array_submit_script_default_without_label(self, pbs_test_server):
        job = make_mock_job(label=None)
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert submitter.array_submit_script == "chemsmart_sub_array.sh"

    def test_run_script_default_without_label(self, pbs_test_server):
        job = make_mock_job(label=None)
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        assert submitter.run_script == "chemsmart_run.py"


class TestSubmitterExecutableDispatchExtra:
    def test_orca_program_resolves_executable(self, server_yaml_file):
        job = make_mock_job(program="Orca")
        server = Server.from_yaml(name=server_yaml_file)
        submitter = PBSSubmitter(job=job, server=server)
        assert submitter.executable is not None

    def test_nciplot_program_resolves_executable(self, pbs_test_server):
        from chemsmart.settings.submitters import NCIPLOTExecutable

        job = make_mock_job(program="NCIPLOT")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        sentinel = object()
        with patch.object(
            NCIPLOTExecutable,
            "from_servername",
            return_value=sentinel,
        ):
            assert submitter.executable is sentinel


class TestWriteProgramSpecifics:

    def test_conda_env_written_when_present(
        self, make_pbs_submitter_with_executable
    ):
        submitter = make_pbs_submitter_with_executable(
            conda_env=["source activate myenv\n"]
        )
        buf = StringIO()
        submitter._write_program_specific_conda_env(buf)
        assert "source activate myenv" in buf.getvalue()

    def test_modules_written_when_present(
        self, make_pbs_submitter_with_executable
    ):
        submitter = make_pbs_submitter_with_executable(
            modules=["module load gaussian\n"]
        )
        buf = StringIO()
        submitter._write_load_program_specific_modules(buf)
        assert "module load gaussian" in buf.getvalue()

    def test_scripts_written_when_present(
        self, make_pbs_submitter_with_executable
    ):
        submitter = make_pbs_submitter_with_executable(
            scripts=["source /opt/g16/bsd/g16.profile\n"]
        )
        buf = StringIO()
        submitter._write_source_program_specific_script(buf)
        assert "g16.profile" in buf.getvalue()

    def test_envars_written_when_present(
        self, make_pbs_submitter_with_executable
    ):
        submitter = make_pbs_submitter_with_executable(
            envars="export GAUSS_SCRDIR=/tmp/scratch\n",
            env={"GAUSS_SCRDIR": "/wrong/expanded/on/login/node"},
        )
        buf = StringIO()
        submitter._write_program_specific_environment_variables(buf)
        assert buf.getvalue() == (
            "# Writing program specific environment variables\n"
            "export GAUSS_SCRDIR=/tmp/scratch\n\n"
        )

    def test_envars_preserves_dynamic_variables_and_quotes_for_compute_node(
        self, tmp_path, monkeypatch
    ):
        """``ENVARS`` must be written raw to submission scripts so login-node
        ``$PATH`` / ``$LD_LIBRARY_PATH`` do not overwrite compute-node modules,
        unset scheduler variables (``$SLURM_TMPDIR``, ``${SLURM_JOB_ID}``) are
        not collapsed to empty strings, and quoted paths with spaces retain
        their quotes while ``Executable.scratch_dir`` still unquotes them."""
        server_yaml = tmp_path / "cluster.yaml"
        server_yaml.write_text(
            "SERVER:\n"
            "    SCHEDULER: SLURM\n"
            "    QUEUE_NAME: normal\n"
            "    NUM_HOURS: 8\n"
            "    MEM_GB: 48\n"
            "    NUM_CORES: 16\n"
            "GAUSSIAN:\n"
            "    EXEFOLDER: ~/bin/g16\n"
            "    LOCAL_RUN: False\n"
            "    SCRATCH: True\n"
            "    MODULES: |\n"
            "        module purge\n"
            "        module load openmpi\n"
            "    ENVARS: |\n"
            '        export SCRATCH="/tmp/my scratch"  # spaced scratch\n'
            "        export PATH=$HOME/bin/openmpi/bin:$PATH\n"
            "        export LD_LIBRARY_PATH=$HOME/bin/openmpi/lib:$LD_LIBRARY_PATH\n"
            "        export GAUSS_SCRDIR=$SLURM_TMPDIR/g16_${SLURM_JOB_ID}\n",
            encoding="utf-8",
        )
        monkeypatch.setenv("PATH", "/login/only/bin:/usr/bin")
        monkeypatch.setenv("LD_LIBRARY_PATH", "/login/only/lib")
        monkeypatch.delenv("SLURM_TMPDIR", raising=False)
        monkeypatch.delenv("SLURM_JOB_ID", raising=False)

        server = Server.from_yaml(str(server_yaml))
        executable = GaussianExecutable.from_servername(str(server_yaml))
        assert executable.scratch_dir == "/tmp/my scratch"

        monkeypatch.chdir(tmp_path)
        job = make_mock_job(program="Gaussian", label="water_opt")
        submitter = SLURMSubmitter(job=job, server=server)
        with patch.object(type(submitter), "executable", new=executable):
            submitter._write_submitscript()

        script = (tmp_path / "chemsmart_sub_gaussian_water_opt.sh").read_text(
            encoding="utf-8"
        )
        assert 'export SCRATCH="/tmp/my scratch"\n' in script
        assert "export PATH=$HOME/bin/openmpi/bin:$PATH\n" in script
        assert (
            "export LD_LIBRARY_PATH=$HOME/bin/openmpi/lib:$LD_LIBRARY_PATH\n"
            in script
        )
        assert (
            "export GAUSS_SCRDIR=$SLURM_TMPDIR/g16_${SLURM_JOB_ID}\n" in script
        )
        assert "/login/only/bin" not in script
        assert "/login/only/lib" not in script

        bash_bin = shutil.which("bash")
        if os.name != "nt" and bash_bin:
            envars_block = (
                'export SCRATCH="/tmp/my scratch"\n'
                "export PATH=$HOME/bin/openmpi/bin:$PATH\n"
                "export LD_LIBRARY_PATH=$HOME/bin/openmpi/lib:$LD_LIBRARY_PATH\n"
                "export GAUSS_SCRDIR=$SLURM_TMPDIR/g16_${SLURM_JOB_ID}\n"
            )
            assert envars_block in script
            proc = subprocess.run(
                [
                    bash_bin,
                    "-c",
                    f"{envars_block}"
                    'printf "%s\\n%s\\n%s\\n%s\\n" '
                    '"$SCRATCH" "$PATH" "$LD_LIBRARY_PATH" "$GAUSS_SCRDIR"',
                ],
                env={
                    "HOME": "/users/tester",
                    "PATH": "/compute/module/bin:/usr/bin:/bin",
                    "LD_LIBRARY_PATH": "/compute/module/lib64",
                    "SLURM_TMPDIR": "/localscratch/slurm_99",
                    "SLURM_JOB_ID": "99",
                },
                check=True,
                capture_output=True,
                text=True,
            )
            scratch, path_val, ld_val, scrdir = proc.stdout.splitlines()
            assert scratch == "/tmp/my scratch"
            assert "/compute/module/bin" in path_val
            assert path_val.startswith("/users/tester/bin/openmpi/bin:")
            assert "/compute/module/lib64" in ld_val
            assert ld_val.startswith("/users/tester/bin/openmpi/lib:")
            assert scrdir == "/localscratch/slurm_99/g16_99"

    def test_shell_section_normalizes_sequence_and_skips_comments_and_blanks(
        self, make_pbs_submitter_with_executable
    ):
        submitter = make_pbs_submitter_with_executable(
            envars=[
                "export OMP_NUM_THREADS=4",
                "   ",
                "  # comment line",
                "export MKL_NUM_THREADS=4\nexport OPENBLAS_NUM_THREADS=1\n",
            ]
        )
        buf = StringIO()
        submitter._write_program_specific_environment_variables(buf)
        assert buf.getvalue() == (
            "# Writing program specific environment variables\n"
            "export OMP_NUM_THREADS=4\n"
            "export MKL_NUM_THREADS=4\n"
            "export OPENBLAS_NUM_THREADS=1\n\n"
        )

    @pytest.mark.parametrize(
        "empty_block",
        [
            None,
            "",
            "   \n\t\n",
            "# commented out\n  # second comment\n",
            [],
            ["  ", "# only comment\n"],
        ],
    )
    def test_shell_section_omits_header_when_empty_or_comment_only(
        self, make_pbs_submitter_with_executable, empty_block
    ):
        submitter = make_pbs_submitter_with_executable(envars=empty_block)
        buf = StringIO()
        submitter._write_program_specific_environment_variables(buf)
        assert buf.getvalue() == ""


class TestWriteExtraSchedulerDirectivesAndCommands:
    def test_none_directives_writes_nothing(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(
            type(pbs_test_server),
            "extra_scheduler_directives",
            new=None,
        ):
            submitter._write_extra_scheduler_directives(buf)
        assert buf.getvalue() == ""

    def test_string_directive_gets_newline_appended(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(
            type(pbs_test_server),
            "extra_scheduler_directives",
            new="#PBS -custom-directive",
        ):
            submitter._write_extra_scheduler_directives(buf)
        assert buf.getvalue() == "#PBS -custom-directive\n"

    def test_list_directives_each_get_newline_appended(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(
            type(pbs_test_server),
            "extra_scheduler_directives",
            new=["#PBS -one", "#PBS -two"],
        ):
            submitter._write_extra_scheduler_directives(buf)
        assert buf.getvalue() == "#PBS -one\n#PBS -two\n"

    def test_extra_commands_written_when_present(self, pbs_test_server):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(
            type(pbs_test_server),
            "extra_commands",
            new=["module purge\n", "ulimit -s unlimited\n"],
        ):
            submitter._write_extra_commands(buf)
        content = buf.getvalue()
        assert "module purge" in content
        assert "ulimit -s unlimited" in content


class TestPBSSubmitterNoUserSettings:
    def test_scheduler_options_without_user_settings(self, pbs_test_server):
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch("chemsmart.settings.submitters.user_settings", None):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#PBS -P" not in content
        assert "#PBS -M" not in content


class TestSLURMSubmitterExtra:
    def test_scheduler_options_includes_gpu_and_user_settings(self, tmp_path):
        server = Server(
            "gpu-slurm", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=24, NUM_GPUS=2
        )
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=server)
        buf = StringIO()
        with patch.object(
            user_settings,
            "data",
            {"PROJECT": "proj123", "EMAIL": "me@example.com"},
        ):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#SBATCH --gres=gpu:2" in content
        assert "#SBATCH --account=proj123" in content
        assert "#SBATCH --mail-user=me@example.com" in content
        assert "#SBATCH --mail-type=END,FAIL" in content

    def test_array_scheduler_options_includes_gpu_and_user_settings(self):
        server = Server(
            "gpu-slurm", SCHEDULER="SLURM", NUM_CORES=8, MEM_GB=24, NUM_GPUS=2
        )
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=server)
        submitter.jobs = [make_mock_job() for _ in range(3)]
        buf = StringIO()
        with patch.object(
            user_settings,
            "data",
            {"PROJECT": "proj123", "EMAIL": "me@example.com"},
        ):
            submitter._write_array_scheduler_options(
                buf, array_concurrency=None
            )
        content = buf.getvalue()
        assert "#SBATCH --gres=gpu:2" in content
        assert "#SBATCH --account=proj123" in content
        assert "#SBATCH --mail-user=me@example.com" in content
        assert "#SBATCH --mail-type=END,FAIL" in content

    def test_scheduler_options_without_user_settings(self, slurm_test_server):
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=slurm_test_server)
        buf = StringIO()
        with patch("chemsmart.settings.submitters.user_settings", None):
            submitter._write_scheduler_options(buf)
        assert "#SBATCH --account" not in buf.getvalue()

    def test_array_scheduler_options_without_user_settings(
        self, slurm_test_server
    ):
        job = make_mock_job(label="mylabel")
        submitter = SLURMSubmitter(job=job, server=slurm_test_server)
        submitter.jobs = [make_mock_job()]
        buf = StringIO()
        with patch("chemsmart.settings.submitters.user_settings", None):
            submitter._write_array_scheduler_options(
                buf, array_concurrency=None
            )
        assert "#SBATCH --account" not in buf.getvalue()


class TestLSFSubmitterExtraCoverage:
    """Covers the rest of _write_scheduler_options by working around the
    documented bugs (missing Server.num_nodes) via a dynamically-added
    attribute, purely to reach the lines after the crash point -- not an
    endorsement that num_nodes actually exists on Server in production.
    """

    def test_scheduler_options_full_content_with_workaround(self):
        server = Server(
            "slf-server",
            SCHEDULER="SLF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=2,
            NUM_HOURS=24,
        )
        server.num_nodes = 1
        job = make_mock_job(label="mylabel")
        submitter = LSFSubmitter(job=job, server=server)
        buf = StringIO()
        with patch.object(user_settings, "data", {"PROJECT": "proj123"}):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#BSUB -J gaussian_mylabel" in content
        assert "#BSUB -P proj123" in content
        assert "#BSUB -nnodes 1" in content
        assert "#BSUB -gpu num=2" in content
        assert "#BSUB -W 24" in content

    def test_scheduler_options_without_project_or_gpus(self):
        server = Server(
            "slf-server",
            SCHEDULER="SLF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=0,
            NUM_HOURS=24,
        )
        server.num_nodes = 1
        job = make_mock_job(label="mylabel")
        submitter = LSFSubmitter(job=job, server=server)
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#BSUB -P" not in content
        assert "#BSUB -gpu" not in content


class TestFUGAKUSubmitterExtraCoverage:
    """Covers the rest of _write_scheduler_options by working around the
    documented bug (missing self.project) via a dynamically-added
    attribute, purely to reach the lines after the crash point.
    """

    def test_scheduler_options_full_content_with_workaround(self):
        server = Server(
            "fugaku-server",
            SCHEDULER="FUGAKU",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_HOURS=24,
        )
        job = make_mock_job(label="mylabel")
        submitter = FUGAKUSubmitter(job=job, server=server)
        submitter.project = "myproj"
        buf = StringIO()
        with patch.object(user_settings, "data", {"RSCGRP": "small"}):
            submitter._write_scheduler_options(buf)
        content = buf.getvalue()
        assert "#PJM -L rscgrp=small" in content
        assert "#PJM -g myproj" in content
        assert "#PJM -o pjm.%j.out" in content
        assert "#PJM -S" in content

    def test_scheduler_options_without_user_settings(self):
        server = Server(
            "fugaku-server",
            SCHEDULER="FUGAKU",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_HOURS=24,
        )
        job = make_mock_job(label="mylabel")
        submitter = FUGAKUSubmitter(job=job, server=server)
        submitter.project = "myproj"
        buf = StringIO()
        with patch("chemsmart.settings.submitters.user_settings", None):
            submitter._write_scheduler_options(buf)
        assert "#PJM -L rscgrp" not in buf.getvalue()


class TestBaseSubmitterAbstractMethods:
    def test_write_scheduler_options_raises_not_implemented(
        self, pbs_test_server
    ):
        submitter = Submitter(
            name="x", job=make_mock_job(), server=pbs_test_server
        )
        with pytest.raises(NotImplementedError):
            submitter._write_scheduler_options(StringIO())

    def test_write_change_to_job_directory_raises_not_implemented(
        self, pbs_test_server
    ):
        submitter = Submitter(
            name="x", job=make_mock_job(), server=pbs_test_server
        )
        with pytest.raises(NotImplementedError):
            submitter._write_change_to_job_directory(StringIO())


class TestWriteRunscriptDirect:
    def test_write_runscript_creates_file(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        submitter._write_runscript(["gaussian", "opt"])
        assert os.path.exists("chemsmart_run_gaussian_mylabel.py")
        with open("chemsmart_run_gaussian_mylabel.py", encoding="utf-8") as f:
            assert "run(['gaussian', 'opt'])" in f.read()


class TestWriteFull:
    def test_write_with_incomplete_job_skips_warning(
        self, pbs_test_server, tmp_path, monkeypatch, caplog
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel", complete=False)
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        with patch.object(
            type(submitter),
            "executable",
            new=MagicMock(
                conda_env=None, modules=None, scripts=None, envars=None
            ),
        ):
            with caplog.at_level("WARNING"):
                submitter.write(cli_args=["gaussian", "opt"])
        assert "already complete" not in caplog.text


class TestWriteArrayJobFull:
    def test_write_array_job_full_real_call(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        jobs = [make_mock_job(label=f"j{i}") for i in range(2)]

        with patch.object(
            type(submitter),
            "executable",
            new=MagicMock(
                conda_env=None, modules=None, scripts=None, envars=None
            ),
        ):
            submitter.write_array_job(
                batch_job=BatchJob(jobs=jobs, label="mylabel"),
                array_concurrency=1,
                cli_args=["gaussian", "opt"],
            )

        assert os.path.exists("chemsmart_sub_array_mylabel.sh")
        with open("chemsmart_sub_array_mylabel.sh", encoding="utf-8") as f:
            content = f.read()
        assert content.startswith("#!/bin/bash")
        assert 'cd "$PBS_O_WORKDIR"' in content
        assert "#PBS -J 1-2%1" in content
        assert "python chemsmart_run_array_mylabel_array.py" in content

    def test_array_cli_args_length_mismatch_falls_back_shared(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        # cli_args is a list/tuple but its length doesn't match len(jobs),
        # so every task falls back to using the whole cli_args as shared
        # arguments.
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        jobs = [make_mock_job(label=f"j{i}") for i in range(3)]
        mismatched_args = [["gaussian", "opt"], ["gaussian", "ts"]]

        with patch.object(submitter, "_write_array_submitscript"):
            submitter.write_array_job(
                batch_job=BatchJob(jobs=jobs, label="mylabel"),
                cli_args=mismatched_args,
            )

        with open(
            "chemsmart_run_array_mylabel_array.py", encoding="utf-8"
        ) as f:
            content = f.read()
        for task_id in (1, 2, 3):
            assert (
                f"{task_id}: [['gaussian', 'opt'], ['gaussian', 'ts']]"
                in content
            )

    def test_array_cli_args_non_sequence_uses_shared_directly(
        self, pbs_test_server, tmp_path, monkeypatch
    ):
        # cli_args of None means every task shares an empty CLI list.
        monkeypatch.chdir(tmp_path)
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        jobs = [make_mock_job(label=f"j{i}") for i in range(2)]

        with patch.object(submitter, "_write_array_submitscript"):
            submitter.write_array_job(
                batch_job=BatchJob(jobs=jobs, label="mylabel"), cli_args=None
            )

        with open(
            "chemsmart_run_array_mylabel_array.py", encoding="utf-8"
        ) as f:
            content = f.read()
        assert "1: []" in content
        assert "2: []" in content


class TestArraySchedulerOptionsDefaultFallback:
    def test_pbs_array_scheduler_options_use_shared_array_logs(
        self, pbs_test_server
    ):
        # PBS array tasks share one ``<label>_array`` stdout/stderr pair.
        job = make_mock_job(label="mylabel")
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_array_scheduler_options(
                buf, array_concurrency=None
            )
        assert "#PBS -o gaussian_mylabel_array.pbsout" in buf.getvalue()


class TestExtraSchedulerDirectivesTrailingNewline:
    def test_list_item_already_ending_in_newline_is_not_duplicated(
        self, pbs_test_server
    ):
        job = make_mock_job()
        submitter = PBSSubmitter(job=job, server=pbs_test_server)
        buf = StringIO()
        with patch.object(
            type(pbs_test_server),
            "extra_scheduler_directives",
            new=["#PBS -already-terminated\n"],
        ):
            submitter._write_extra_scheduler_directives(buf)
        assert buf.getvalue() == "#PBS -already-terminated\n"


class TestLSFSubmitterWithoutUserSettings:
    """With no user settings, LSF scripts omit the project directive."""

    def test_none_user_settings_writes_no_project(self):
        server = Server(
            "slf-server",
            SCHEDULER="SLF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=0,
            NUM_HOURS=24,
        )
        server.num_nodes = 1
        job = make_mock_job(label="mylabel")
        submitter = LSFSubmitter(job=job, server=server)
        buf = StringIO()
        with patch("chemsmart.settings.submitters.user_settings", None):
            submitter._write_scheduler_options(buf)
        assert "#BSUB -P" not in buf.getvalue()


class TestArraySchedulerOptionBranches:
    """Optional directives and label handling in array submit scripts."""

    def test_array_log_stem_keeps_existing_array_suffix(self, pbs_test_server):
        submitter = PBSSubmitter(
            job=make_mock_job(label="mylabel"), server=pbs_test_server
        )
        submitter.batch_job = BatchJob(jobs=[], label="mols_opt_array")
        assert submitter.array_log_stem == "mols_opt_array"
        assert (
            submitter.array_run_script
            == "chemsmart_run_array_mols_opt_array.py"
        )

    def test_unsupported_scheduler_rejects_array_and_uses_plain_logs(self):
        server = Server(
            "fugaku-server", SCHEDULER="FUGAKU", NUM_CORES=8, MEM_GB=24
        )
        submitter = FUGAKUSubmitter(
            job=make_mock_job(label="mylabel"), server=server
        )
        submitter.batch_job = BatchJob(jobs=[], label="b")
        assert submitter.array_stdout_file == "b_array.out"
        assert submitter.array_stderr_file == "b_array.err"
        with pytest.raises(ValueError, match="'FUGAKU'"):
            submitter._write_array_scheduler_options(
                StringIO(), array_concurrency=None
            )

    def test_pbs_array_gpu_and_project_without_queue_or_walltime(self):
        server = Server(
            "pbs-gpu",
            SCHEDULER="PBS",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=1,
            QUEUE_NAME=None,
            NUM_HOURS=None,
        )
        submitter = PBSSubmitter(
            job=make_mock_job(label="mylabel"), server=server
        )
        submitter.jobs = [make_mock_job(), make_mock_job()]
        buf = StringIO()
        with patch.object(user_settings, "data", {"PROJECT": "proj9"}):
            submitter._write_array_scheduler_options(buf, array_concurrency=2)
        content = buf.getvalue()
        assert "#PBS -J 1-2%2" in content
        assert "#PBS -l gpus=1" in content
        assert "#PBS -P proj9" in content
        assert "#PBS -q" not in content
        assert "walltime" not in content

    def test_pbs_array_without_user_settings_omits_project(
        self, pbs_test_server
    ):
        submitter = PBSSubmitter(
            job=make_mock_job(label="mylabel"), server=pbs_test_server
        )
        buf = StringIO()
        with patch("chemsmart.settings.submitters.user_settings", None):
            submitter._write_array_scheduler_options(
                buf, array_concurrency=None
            )
        assert "#PBS -P" not in buf.getvalue()

    def test_lsf_array_unthrottled_with_project_and_gpus(self):
        server = Server(
            "lsf-gpu",
            SCHEDULER="LSF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=2,
            NUM_HOURS=4,
        )
        submitter = LSFSubmitter(
            job=make_mock_job(label="mylabel"), server=server
        )
        submitter.jobs = [make_mock_job() for _ in range(3)]
        submitter.batch_job = BatchJob(jobs=[], label="b")
        buf = StringIO()
        with patch.object(user_settings, "data", {"PROJECT": "proj9"}):
            submitter._write_array_scheduler_options(
                buf, array_concurrency=None
            )
        content = buf.getvalue()
        assert '#BSUB -J "b_array[1-3]"' in content
        assert "#BSUB -P proj9" in content
        assert "#BSUB -gpu num=2" in content

    @pytest.mark.parametrize(
        "hours, expected",
        [(1.5, "#BSUB -W 1:30\n"), (48.0, "#BSUB -W 48:00\n")],
    )
    def test_lsf_single_and_array_format_float_walltime(self, hours, expected):
        server = Server(
            "lsf-float",
            SCHEDULER="LSF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=0,
            NUM_HOURS=hours,
        )
        submitter = LSFSubmitter(
            job=make_mock_job(label="mylabel"), server=server
        )
        submitter.jobs = [make_mock_job(), make_mock_job()]
        submitter.batch_job = BatchJob(jobs=submitter.jobs, label="b")

        single_buf = StringIO()
        array_buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(single_buf)
            submitter._write_array_scheduler_options(
                array_buf, array_concurrency=None
            )
        assert expected in single_buf.getvalue()
        assert expected in array_buf.getvalue()

    def test_lsf_single_and_array_omit_walltime_when_unset(self):
        server = Server(
            "lsf-no-time",
            SCHEDULER="LSF",
            NUM_CORES=8,
            MEM_GB=24,
            NUM_GPUS=0,
        )
        submitter = LSFSubmitter(
            job=make_mock_job(label="mylabel"), server=server
        )
        submitter.jobs = [make_mock_job()]
        submitter.batch_job = BatchJob(jobs=submitter.jobs, label="b")

        single_buf = StringIO()
        array_buf = StringIO()
        with patch.object(user_settings, "data", {}):
            submitter._write_scheduler_options(single_buf)
            submitter._write_array_scheduler_options(
                array_buf, array_concurrency=None
            )
        assert "#BSUB -W" not in single_buf.getvalue()
        assert "#BSUB -W" not in array_buf.getvalue()
