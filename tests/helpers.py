"""Plain test helpers: stub/fake classes and builder functions that need
no pytest fixtures. Import them directly, e.g.
``from tests.helpers import ConcreteJobRunner``.

Fixtures live in ``tests/fixtures/`` (loaded by ``tests/conftest.py``).
"""

import ast
import importlib
import itertools
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import zipfile
from contextlib import contextmanager
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from textwrap import dedent
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import click
import numpy as np
import pytest
import yaml
from click.testing import CliRunner
from rdkit import Chem
from rdkit.Chem import AllChem
from requests.exceptions import HTTPError as RequestsHTTPError

from chemsmart.cli.gaussian.gaussian import gaussian
from chemsmart.cli.job import click_folder_options
from chemsmart.cli.nciplot.nciplot import nciplot
from chemsmart.cli.pyscf import pyscf
from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from chemsmart.cli.thermochemistry.thermochemistry import thermochemistry
from chemsmart.io.mecp import (
    SEAM_CURVATURE_CRITERION,
    ProjectedFrequencyAnalysis,
    SeamAnalysis,
)
from chemsmart.io.molecules.structure import Molecule
from chemsmart.io.pyscf.driver import write_pyscf_h5
from chemsmart.io.pyscf.output import PySCFH5File, PySCFOutput
from chemsmart.jobs import SHELL_LAUNCHERS
from chemsmart.jobs.batch import BatchJob
from chemsmart.jobs.crest.settings import CRESTJobSettings
from chemsmart.jobs.gaussian.mecp import GaussianMECPJob
from chemsmart.jobs.gaussian.settings import (
    GaussianJobSettings,
    GaussianpKaJobSettings,
)
from chemsmart.jobs.grouper.base import MatrixGrouper, MoleculeGrouper
from chemsmart.jobs.job import Job
from chemsmart.jobs.nodes import NodeBatch
from chemsmart.jobs.orca.settings import ORCAMECPJobSettings
from chemsmart.jobs.pyscf.settings import PySCFJobSettings
from chemsmart.jobs.runner import JobRunner
from chemsmart.jobs.xtb.settings import XTBJobSettings
from chemsmart.settings.gaussian import GaussianProjectSettings
from chemsmart.settings.server import Server
from chemsmart.settings.xtb import XTBProjectSettings
from chemsmart.utils.mixins import RegistryMixin, ThermochemistryMixin
from chemsmart.utils.utils import quote_path

_UNSET = object()
mol_cli_module = importlib.import_module("chemsmart.cli.mol.mol")
# ``chemsmart.cli.nciplot`` re-exports the ``nciplot`` Click command under
# the submodule's own name, so look the submodule up explicitly to patch
# ``NCIPLOTJob`` on it.
nciplot_cli_module = importlib.import_module("chemsmart.cli.nciplot.nciplot")
thermochemistry_cli_module = importlib.import_module(
    "chemsmart.cli.thermochemistry.thermochemistry"
)


class FakePKaSettings(GaussianpKaJobSettings):
    """Settings double with deterministic sub-job wiring.

    Overrides the pair/settings-generation methods to return plain
    sentinel strings instead of doing real molecule-copying or
    basis/functional resolution, since ``GaussianOptJob`` and
    ``GaussianSinglePointJob`` are mocked out in these tests and never
    actually inspect these values.
    """

    def conjugate_pair_molecules(self, molecule):
        return "PROT_MOL", "CONJ_MOL"

    def _create_gas_phase_job_settings(self, molecule):
        return "PROT_OPT_SETTINGS", "CONJ_OPT_SETTINGS"

    def reference_pair_molecules(self):
        return "REF_ACID_MOL", "REF_CONJ_MOL"

    def reference_pair_job_settings(self):
        return "REF_ACID_OPT_SETTINGS", "REF_CONJ_OPT_SETTINGS"

    def _create_solution_phase_sp_settings(self, molecule):
        return "PROT_SP_SETTINGS", "CONJ_SP_SETTINGS"

    def reference_pair_sp_job_settings(self):
        return "REF_ACID_SP_SETTINGS", "REF_CONJ_SP_SETTINGS"


def make_pka_sub_job_factory():
    """Return a side_effect factory for GaussianOptJob/GaussianSinglePointJob.

    Records every created mock job in ``factory.created`` (in creation
    order) so tests can reach in and configure ``is_complete``/
    ``_output``/``outputfile`` per job.
    """

    created = []

    def factory(*, molecule, settings, label, jobrunner, skip_completed):
        job = MagicMock()
        job.molecule = molecule
        job.settings = settings
        job.label = label
        job.jobrunner = jobrunner
        job.skip_completed = skip_completed
        job.is_complete.return_value = False
        job._output.return_value = None
        job.outputfile = f"{label}.log"

        # By default, simulate a successful run: once `.run()` is
        # called the job reports itself complete. Tests that need to
        # simulate a job staying incomplete after running should clear
        # this with `job.run.side_effect = None`.
        def _mark_complete_on_run():
            job.is_complete.return_value = True

        job.run.side_effect = _mark_complete_on_run
        created.append(job)
        return job

    factory.created = created
    return factory


class DummyJob:
    """Minimal stand-in for a Job, exposing only the attributes the job
    runners read. File paths are derived from the *current* label, so
    runners that rename the job (e.g. appending ``_fake``) see the
    updated paths."""

    execution_name = Job.execution_name

    def __init__(self, program, input_ext, folder, label, settings, molecule):
        self.PROGRAM = program
        self._input_ext = input_ext
        self.folder = str(folder)
        self.label = label
        self.settings = settings
        self.molecule = molecule if molecule is not None else MagicMock()
        # InputWriter.__init__ reads job.jobrunner; runners never do.
        self.jobrunner = None
        # Job's default: scratch directories are not grouped by a parent.
        self.scratch_parent_folder = None

    def _path(self, ext):
        return str(Path(self.folder) / f"{self.label}{ext}")

    @property
    def inputfile(self):
        return self._path(self._input_ext)

    @property
    def outputfile(self):
        return self._path(".out")

    @property
    def errfile(self):
        return self._path(".err")

    @property
    def xyzfile(self):
        return self._path(".xyz")

    @property
    def chkfile(self):
        return self._path(".chk")

    @property
    def gbwfile(self):
        return self._path(".gbw")

    def is_complete(self):
        return False


# program key -> (Job.PROGRAM, input file extension, default settings)
DUMMY_JOB_SPECS = {
    "gaussian": ("Gaussian", ".com", lambda: None),
    "orca": ("ORCA", ".inp", lambda: None),
    "crest": (
        "crest",
        ".inp",
        lambda: CRESTJobSettings(charge=0, multiplicity=1),
    ),
    "xtb": (
        "xtb",
        ".inp",
        lambda: XTBJobSettings(charge=0, multiplicity=1),
    ),
}


class ConcreteJobRunner(JobRunner):
    """Minimal concrete :class:`JobRunner` for exercising base-class
    behavior. Defining it registers it as the runner for the
    ``concrete_runner_type`` jobtype (used by ``JobRunner.from_job`` tests).
    """

    JOBTYPES = ["concrete_runner_type"]
    PROGRAM = "concrete"
    FAKE = False
    SCRATCH = False

    @property
    def executable(self):
        return None

    def _get_command(self, job):
        return "echo hi"

    def _create_process(self, job, command, env):
        return MagicMock()


class ConcreteMatrixGrouper(MatrixGrouper):
    """Matrix-capable concrete grouper so ``center``/``top3`` are allowed.

    ``group()`` just returns singleton groups; tests use it to exercise
    the shared ``MatrixGrouper``/``MoleculeGrouper`` helpers directly.
    """

    def group(self):
        return self._build_singleton_groups()


class ConcreteMoleculeGrouper(MoleculeGrouper):
    """Minimal concrete subclass so the abstract base can be instantiated.

    ``group()`` returns every molecule in a single group.
    """

    def group(self):
        indices = list(range(len(self.molecules)))
        return [self.molecules], [indices]


def cleanup_pymol_grouper(grouper):
    """Neutralise a ``PymolRMSDGrouper`` so ``__del__`` can't call a real
    ``cmd.quit()``: PyMOL's embedded session is process-wide, and quitting
    it hangs every later PyMOL test."""
    if getattr(grouper, "_temp_dir", None):
        shutil.rmtree(grouper._temp_dir, ignore_errors=True)
        grouper._temp_dir = None
    grouper.cmd = None


class BaseRegistry(RegistryMixin):
    pass


class SubRegistry1(BaseRegistry):
    pass


class SubRegistry2(BaseRegistry):
    pass


class ConcreteJob(Job):
    """Minimal concrete subclass for exercising base ``Job`` behavior.

    Overrides every hook, with ``complete``/``output`` controlling
    ``_job_is_complete()``/``_output()`` and ``ran`` recording ``_run()``.
    """

    TYPE = "concrete"

    def __init__(self, complete=False, output=None, **kwargs):
        super().__init__(**kwargs)
        self._complete = complete
        self._output_obj = output
        self.ran = False

    def _run(self, **kwargs):
        self.ran = True

    def _job_is_complete(self):
        return self._complete

    def _output(self):
        return self._output_obj

    def _backup_files(self, **kwargs):
        pass


class DefaultBehaviorJob(Job):
    """Job subclass that keeps the base class's default ``_run``,
    ``_backup_files`` and ``_job_is_complete``, overriding only ``_output``
    (returns ``output``)."""

    TYPE = "default_behavior"

    def __init__(self, output=None, **kwargs):
        super().__init__(**kwargs)
        self._output_obj = output

    def _run(self, **kwargs):
        return super()._run(**kwargs)

    def _output(self):
        return self._output_obj


# ── Factories and CLI-invocation helpers (formerly fixtures) ──
def make_cli_ctx_obj(jobrunner, **extra):
    """Factory for the minimal Click context object.

    Extra keyword arguments (e.g. ``molecules``, ``label``) are merged
    into the returned dict.
    """
    return {"jobrunner": jobrunner, **extra}


def make_cli_ctx(
    molecules, molecule_indices, label, jobrunner=None, info_name=None
):
    """Factory for a lightweight stand-in for a Click context.

    Returns an object exposing ``.obj`` and ``.info_name`` (the invoked
    command's name), which is sufficient for helpers such as
    ``chemsmart.cli.utils.build_jobs`` that read state from ``ctx.obj``.
    A ``MagicMock`` jobrunner is used when none is given. *label* may be a
    :class:`~chemsmart.utils.labels.JobLabel`, which is stored with its
    text as the group commands do, so an index goes after its base.
    """
    from types import SimpleNamespace

    from chemsmart.utils.labels import JobLabel

    if jobrunner is None:
        jobrunner = MagicMock(name="jobrunner")
    obj = make_cli_ctx_obj(
        jobrunner,
        molecules=molecules,
        molecule_indices=molecule_indices,
        label=str(label) if isinstance(label, JobLabel) else label,
    )
    if isinstance(label, JobLabel):
        obj["job_label"] = label
    # An engine subcommand: its -f/-i/-l/-a belong to the group before it.
    command = SimpleNamespace(params=[])
    return SimpleNamespace(obj=obj, info_name=info_name, command=command)


def invoke_config_server(args=None):
    """Invoke ``chemsmart config server`` via Click's CliRunner::

    result = invoke_config_server()
    assert result.exit_code == 0
    """
    from chemsmart.cli.config import config

    runner = CliRunner()
    return runner.invoke(config, ["server"] + (args or []))


def write_server_yaml(config_root, name, content):
    """Write a server YAML file at ``<config_root>/server/<name>``.

    The content is dedented and left-stripped before being written, so
    callers can pass indented triple-quoted strings::

        path = write_server_yaml(
            tmp_path, "A.yaml", "SERVER:\n    USER_VALUE: preserved\n"
        )
    """
    server_dir = Path(config_root) / "server"
    server_dir.mkdir(parents=True, exist_ok=True)
    path = server_dir / name
    path.write_text(dedent(content).lstrip(), encoding="utf-8")
    return path


def invoke_update_server(config_root, args=None, command="server"):
    """Invoke ``chemsmart update server`` against ``config_root`` via
    Click's CliRunner; ``command="configs"`` runs the deprecated alias::

        result = invoke_update_server(tmp_path, ["-s", "A"])
        assert result.exit_code == 0
    """
    from chemsmart.cli.update import update

    return CliRunner().invoke(
        update,
        [command] + (args or []),
        env={"CHEMSMART_CONFIG_DIR": str(config_root)},
    )


def read_yaml_file(path):
    """Read and parse the YAML file at ``path``."""
    return yaml.safe_load(Path(path).read_text(encoding="utf-8"))


def write_text_file(path, content):
    """Write ``content`` to ``path`` (creating parent directories as needed)
    and return the path as a :class:`~pathlib.Path`::

        path = write_text_file(tmp_path / "a" / "b.yaml", "content\n")
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def invoke_update_projects(config_root):
    """Invoke ``chemsmart update projects`` against ``config_root`` via
    Click's CliRunner::

        result = invoke_update_projects(tmp_path)
        assert result.exit_code == 0
    """
    from chemsmart.cli.update import update

    return CliRunner().invoke(
        update,
        ["projects"],
        env={"CHEMSMART_CONFIG_DIR": str(config_root)},
    )


@click.command()
@click_folder_options
@click.pass_context
def _invoke_folder_command_folder_cmd(ctx, directory, filetype, program):
    """Minimal command used only to inspect registered options."""
    ctx.ensure_object(dict)
    ctx.obj["directory"] = directory
    ctx.obj["filetype"] = filetype
    ctx.obj["program"] = program


def invoke_folder_command(args=None):
    """Invoke a minimal Click command decorated with ``click_folder_options``
    with ``args``; the parsed options are left in the result's context
    ``obj`` (``directory``, ``filetype``, ``program``)."""
    runner = CliRunner()
    result = runner.invoke(_invoke_folder_command_folder_cmd, args or [])
    return result


def run_thermochemistry_and_capture_settings(
    extra_args=None,
    ctx_obj=None,
    filename="dummy.log",
    detected_program="gaussian",
):
    """Run the thermochemistry CLI with mocked job construction."""
    runner = CliRunner()
    captured_settings = None
    mock_job = MagicMock()

    base_args = ["-f", filename, "-T", "298.15"]
    cli_args = base_args + (extra_args or [])

    with (
        patch.object(
            thermochemistry_cli_module,
            "get_program_type_from_file",
            return_value=detected_program,
        ),
        patch.object(
            thermochemistry_cli_module.ThermochemistryJob,
            "from_filename",
            return_value=mock_job,
        ) as mock_from_filename,
    ):
        result = runner.invoke(
            thermochemistry,
            cli_args,
            obj=ctx_obj or {},
            catch_exceptions=False,
        )
        if mock_from_filename.call_args is not None:
            captured_settings = mock_from_filename.call_args[1].get("settings")

    return result, captured_settings


def run_thermochemistry_with_directory(extra_args, mock_files=None):
    """Invoke the thermochemistry CLI with directory options and a mocked
    folder.

    Patches ``BaseFolder`` so that
    ``get_all_output_files_in_current_folder_by_program``,
    ``get_all_files_in_current_folder_by_suffix``, and
    ``get_all_files_in_current_folder_by_program_and_suffix`` all return
    ``mock_files``.  Also patches ``ThermochemistryJob.from_filename`` to
    avoid real job execution::

        result, mock_from_filename = run_thermochemistry_with_directory(
            ["-d", str(tmp_path), "-p", "gaussian", "-T", "298.15"],
            mock_files=["/fake/a.log", "/fake/b.log"],
        )
        assert result.exit_code == 0
        assert mock_from_filename.call_count == 2
    """
    if mock_files is None:
        mock_files = ["/fake/dir/mol1.log"]

    runner = CliRunner()
    mock_job = MagicMock()
    mock_job.label = "mol1"

    with (
        patch.object(
            thermochemistry_cli_module, "BaseFolder"
        ) as mock_folder_cls,
        patch.object(
            thermochemistry_cli_module.ThermochemistryJob, "from_filename"
        ) as mock_from_filename,
    ):
        mock_folder = MagicMock()
        # Configure every discovery method to return the caller-supplied list
        mock_folder.get_all_output_files_in_current_folder_by_program.return_value = (
            mock_files
        )
        mock_folder.get_all_output_files_in_current_folder_and_subfolders_by_program.return_value = (
            mock_files
        )
        mock_folder.get_all_files_in_current_folder_by_suffix.return_value = (
            mock_files
        )
        mock_folder.get_all_files_in_current_folder_by_program_and_suffix.return_value = (
            mock_files
        )
        mock_folder_cls.return_value = mock_folder
        mock_from_filename.return_value = mock_job

        result = runner.invoke(thermochemistry, extra_args)
        return result, mock_from_filename


def run_gaussian_and_capture_settings(
    job_class_path,
    cli_args,
    ctx_obj,
    *,
    job_cls=None,
    catch_exceptions=False,
):
    """Run the gaussian CLI with a patched job class and capture settings.

    ``job_class_path`` is either a dotted path for :func:`patch` or a
    ``(target, attribute)`` tuple for :func:`patch.object` (needed when
    the dotted path is shadowed, e.g. ``chemsmart.cli.gaussian.traj``).

    Pass ``job_cls`` to supply the mock yourself and inspect its calls
    (labels, molecules, call counts) afterwards. Pass
    ``catch_exceptions=True`` to assert on ``result.exception`` instead
    of letting errors propagate.
    """
    runner = CliRunner()
    captured_settings = None
    if job_cls is None:
        job_cls = MagicMock(name="job_cls")
        job_cls.return_value = MagicMock()

    if isinstance(job_class_path, tuple):
        patcher = patch.object(*job_class_path, new=job_cls)
    else:
        patcher = patch(job_class_path, new=job_cls)

    with patcher as mock_job_cls:
        result = runner.invoke(
            gaussian,
            cli_args,
            obj=ctx_obj,
            catch_exceptions=catch_exceptions,
        )
        if mock_job_cls.call_args is not None:
            captured_settings = mock_job_cls.call_args[1].get("settings")

    return result, captured_settings


def invoke_engine_multi_index_batch(
    group, job_class_path, batch_class_path, cli_args, ctx_obj=None
):
    """Invoke an engine CLI group (``gaussian`` / ``orca``) with several
    ``-i`` indices, patching the job and batch classes.

    Each job-class call returns a ``MagicMock`` carrying the ``label`` it
    was given, so tests can check per-index labels. Returns
    ``(result, job_cls, batch_cls)``.
    """

    def _job_factory(*args, **kwargs):
        return MagicMock(label=kwargs.get("label"))

    job_cls = MagicMock(name="job_cls", side_effect=_job_factory)
    batch_cls = MagicMock(name="batch_cls")
    with (
        patch(job_class_path, new=job_cls),
        patch(batch_class_path, new=batch_cls),
    ):
        result = CliRunner().invoke(
            group,
            cli_args,
            obj={} if ctx_obj is None else ctx_obj,
            catch_exceptions=False,
        )
    return result, job_cls, batch_cls


def assert_batch_rewriter_bound_to(
    rewrite_cli, job_token, options_follow_token=False
):
    """Assert a ``BatchJob.rewrite_cli`` is the shared batch rewriter bound
    to the job token ``job_token`` (e.g. ``opt``/``sp``), whose options
    come before it unless *options_follow_token* (e.g. ``nciplot``)."""
    from chemsmart.jobs.batch import rewrite_batch_cli_args

    assert rewrite_cli.func is rewrite_batch_cli_args
    assert rewrite_cli.keywords == {
        "job_token": job_token,
        "options_follow_token": options_follow_token,
    }


def replay_array_task_cli(task_cli, server, job_cls):
    """Replay one array task's CLI under ``chemsmart run`` on ``server``.

    ``job_cls.run`` is replaced so nothing executes; returns the labels of
    the jobs it was called on, which a correct task narrows to one.
    """
    from chemsmart.cli.run import run

    run_labels = []

    def _fake_run(self, **kwargs):
        run_labels.append(self.label)

    with (
        patch("chemsmart.cli.run.Server.from_servername", return_value=server),
        patch.object(job_cls, "run", _fake_run),
    ):
        result = CliRunner().invoke(
            run, ["--no-scratch", "--fake"] + list(task_cli)
        )
    assert result.exit_code == 0, result.output
    assert run_labels, f"expected {job_cls.__name__}.run to be invoked"
    return run_labels


def run_pyscf_and_capture_settings(cli_args, jobtype="sp", num_gpus=0):
    """Run the pyscf CLI with a patched job class and capture its settings."""
    job_class_paths = {
        "sp": "chemsmart.jobs.pyscf.singlepoint.PySCFSinglePointJob",
        "opt": "chemsmart.jobs.pyscf.opt.PySCFOptJob",
        "hess": "chemsmart.jobs.pyscf.hess.PySCFHessJob",
        "ts": "chemsmart.jobs.pyscf.ts.PySCFTSJob",
        "irc": "chemsmart.jobs.pyscf.irc.PySCFIRCJob",
    }
    with patch(job_class_paths[jobtype]) as job_cls:
        job_cls.return_value = MagicMock()
        result = CliRunner().invoke(
            pyscf,
            cli_args,
            obj={"jobrunner": MagicMock(num_gpus=num_gpus)},
            catch_exceptions=False,
        )
    settings = None
    if job_cls.call_args is not None:
        settings = job_cls.call_args.kwargs.get("settings")
    return result, settings


def run_gaussian_qmmm_callback(**ctx_obj_overrides):
    """Invoke the ``opt qmmm`` callback directly and return the job mock.

    Bypasses the real "opt"/"ts"/... parent commands: every real parent
    unconditionally sets ``ctx.obj["parent_settings"]`` to a real settings
    object (see e.g. ``chemsmart/cli/gaussian/opt.py``), so
    ``parent_settings`` being None, ``jobtype`` being None (no
    ``ctx.parent``), and absent ``parent_jobtype``/``high_level_atoms``
    are branches no genuine CLI invocation reaches. Building ``ctx.obj``
    by hand reaches them directly. Keyword arguments override entries in
    the default ``ctx.obj``.
    """
    opt_mod = importlib.import_module("chemsmart.cli.gaussian.opt")
    qmmm_cmd = opt_mod.opt.commands["qmmm"]

    project_settings = MagicMock()
    project_settings.qmmm_settings.return_value = None
    molecule = MagicMock()
    molecule.frozen_atoms = None

    ctx_obj = {
        "jobrunner": MagicMock(),
        "project_settings": project_settings,
        "label": "test",
        "molecules": [molecule],
    }
    ctx_obj.update(ctx_obj_overrides)

    ctx = click.Context(qmmm_cmd)
    ctx.obj = ctx_obj

    kwargs = dict(
        high_level_functional="b3lyp",
        high_level_basis="6-31g",
        high_level_force_field=None,
        medium_level_functional=None,
        medium_level_basis=None,
        medium_level_force_field=None,
        low_level_functional=None,
        low_level_basis=None,
        low_level_force_field=None,
        charge_total=None,
        mult_total=None,
        charge_intermediate=None,
        mult_intermediate=None,
        charge_high=None,
        mult_high=None,
        high_level_atoms=None,
        medium_level_atoms=None,
        low_level_atoms=None,
        bonded_atoms=None,
        scale_factors=None,
        mm_atom_info=None,
        mm_parameters_file=None,
    )

    with patch("chemsmart.jobs.gaussian.qmmm.GaussianQMMMJob") as mock_job:
        mock_job.return_value = MagicMock()
        with ctx:
            qmmm_cmd.callback(**kwargs)
        return mock_job


def make_gaussian_writer(settings, molecule=None, label="testjob"):
    """Factory for a ``GaussianInputWriter`` around a lightweight fake job.

    Bypasses full Job construction so private writer methods can be
    tested directly. The fake job exposes only ``settings``,
    ``jobrunner`` (``num_cores=4``, ``mem_gb=8``), ``label``,
    ``molecule`` and ``chkfile`` (``<label>.chk``, as
    ``GaussianJob.chkfile`` gives without a checkpoint filename).
    """
    from types import SimpleNamespace

    from chemsmart.jobs.gaussian.writer import GaussianInputWriter

    job = SimpleNamespace(
        settings=settings,
        jobrunner=SimpleNamespace(num_cores=4, mem_gb=8),
        label=label,
        molecule=molecule,
        chkfile=f"{label}.chk",
    )
    return GaussianInputWriter(job=job)


def make_orca_writer(settings, molecule=None):
    """Factory for an ``ORCAInputWriter`` around a lightweight fake job.

    Bypasses full Job construction so individual writer methods can be
    tested directly. The fake job exposes ``settings``, ``molecule``
    (default: a ``MagicMock`` with ``frozen_atoms=None``), ``jobrunner``
    (``num_cores=4``, ``mem_gb=8``), ``label`` and ``folder``.
    """
    from types import SimpleNamespace

    from chemsmart.jobs.orca.writer import ORCAInputWriter

    job = SimpleNamespace(
        settings=settings,
        molecule=(
            molecule if molecule is not None else MagicMock(frozen_atoms=None)
        ),
        jobrunner=MagicMock(num_cores=4, mem_gb=8),
        label="test_job",
        folder="/tmp",
    )
    return ORCAInputWriter(job=job)


def make_bare(cls, **attributes):
    """Instance of ``cls`` built without ``__init__``, with ``attributes`` set.

    Use it to test one method in isolation when the constructor would read
    files, start jobs or validate more than the test needs::

        job = make_bare(GaussianMECPJob, label="crossing", folder=tmp_path)

    Values are assigned with :func:`setattr` in the given order, so property
    setters run; a ``cached_property`` value is seeded directly.
    """
    instance = object.__new__(cls)
    for name, value in attributes.items():
        setattr(instance, name, value)
    return instance


def make_uvvis_job(settings=None):
    """Factory for a ``GaussianUVVISJob`` built without ``__init__``.

    ``GaussianUVVISJob.__init__`` always raises (BUGS_FOUND.md #11), so
    the instance is created with ``__new__`` and its attributes are set
    by hand.
    """
    from chemsmart.jobs.gaussian.uvvis import GaussianUVVISJob

    return make_bare(
        GaussianUVVISJob,
        folder="/tmp/uvvis_job",
        molecule=MagicMock(name="molecule"),
        settings=settings or GaussianJobSettings.default(),
    )


def make_matrix_grouper(molecules, **kwargs):
    """Build a minimal concrete :class:`MatrixGrouper`::

    grouper = make_matrix_grouper(
        methanol_molecules, representative_strategy="center"
    )
    """
    return ConcreteMatrixGrouper(molecules, **kwargs)


def make_molecule_grouper(molecules, **kwargs):
    """Factory for a minimal concrete :class:`MoleculeGrouper`, e.g.
    ``make_molecule_grouper(molecules=[water_molecule], num_procs=2)``.
    """
    return ConcreteMoleculeGrouper(molecules=molecules, **kwargs)


def make_formaldehyde_molecule(x_offset=0.0, swap_hydrogens=False):
    """Factory for planar formaldehyde (H₂CO), optionally translated along
    x, or with its two symmetric H atoms swapped (``swap_hydrogens``) to
    force an atom-assignment search.

    One C, one O, two H: exercises the Hungarian assignment's
    single-atom-per-element shortcut (C and O) alongside the real
    ``linear_sum_assignment`` path (the two H atoms).
    """
    positions = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.2, 0.0, 0.0],
            [-0.6, 0.9, 0.0],
            [-0.6, -0.9, 0.0],
        ]
    ) + np.array([x_offset, 0.0, 0.0])
    if swap_hydrogens:
        positions = positions[[0, 1, 3, 2]]
    return Molecule(symbols=["C", "O", "H", "H"], positions=positions)


def make_mock_molecules(n=3):
    """Factory for ``n`` distinct ``MagicMock`` molecules, for job/runner
    tests that never inspect the molecules themselves.
    """
    return [MagicMock(name=f"molecule{i}") for i in range(n)]


def make_thermo_with_output(**output_attrs):
    """Factory for a mock thermochemistry object whose ``file_object``
    carries the given attributes, e.g.
    ``make_thermo_with_output(energies=[1.0, 2.0])``.
    """
    thermo = MagicMock()
    output = MagicMock()
    for key, value in output_attrs.items():
        setattr(output, key, value)
    thermo.file_object = output
    return thermo


def dummy_job(program, folder, label, settings=None, molecule=None):
    """Factory for lightweight jobs used to unit-test job runners, e.g.
    ``dummy_job("xtb", folder=tmp_path, label="myjob")``.
    """
    program_name, input_ext, default_settings = DUMMY_JOB_SPECS[program]
    return DummyJob(
        program=program_name,
        input_ext=input_ext,
        folder=folder,
        label=label,
        settings=settings if settings is not None else default_settings(),
        molecule=molecule,
    )


def make_concrete_job(label="x", molecule=None, jobrunner=None, **kwargs):
    """Factory for :class:`ConcreteJob` with no molecule or jobrunner, e.g.
    ``make_concrete_job(label="j1", complete=True)``.
    """
    return ConcreteJob(
        molecule=molecule, label=label, jobrunner=jobrunner, **kwargs
    )


def make_default_behavior_job(
    label="myjob", molecule=None, jobrunner=None, **kwargs
):
    """Factory for :class:`DefaultBehaviorJob` with no molecule or
    jobrunner, e.g. ``make_default_behavior_job(output=fake_output)``.
    """
    return DefaultBehaviorJob(
        molecule=molecule, label=label, jobrunner=jobrunner, **kwargs
    )


def make_log_record(msg, args=None):
    """Build an INFO-level :class:`logging.LogRecord` for ``msg``/``args``."""
    return logging.LogRecord(
        name="test",
        level=logging.INFO,
        pathname="",
        lineno=0,
        msg=msg,
        args=args,
        exc_info=None,
    )


def make_mixin_instance(
    mixin_cls, *, contents=_UNSET, route_string=_UNSET, **attrs
):
    """Factory for a stand-alone instance of a mixin class, for testing
    the mixin without a real parser behind it.

    ``contents`` and ``route_string`` (if given, ``None`` included) are
    overridden as fixed read-only properties on a throwaway subclass; all
    other keyword arguments become instance attributes. The mixin's own
    ``__init__`` (if any) is not run::

        stub = make_mixin_instance(
            ORCAFileMixin, contents=["%cpcm", "%end"], filename="cpcm.inp"
        )
    """
    namespace = {}
    if contents is not _UNSET:
        namespace["contents"] = property(lambda self: contents)
    if route_string is not _UNSET:
        namespace["route_string"] = property(lambda self: route_string)
    stub_cls = type(f"_Stub{mixin_cls.__name__}", (mixin_cls,), namespace)
    return make_bare(stub_cls, **attrs)


def make_dummy_file(filename, **attrs):
    """Factory for a :class:`FileMixin` reading ``filename`` from disk, with
    two energies, no forces and no input coordinates block (overridable
    by keyword).
    """
    from chemsmart.utils.mixins import FileMixin

    defaults = dict(
        forces=None, energies=[1.0, 2.0], input_coordinates_block=None
    )
    defaults.update(attrs)
    return make_mixin_instance(FileMixin, filename=filename, **defaults)


def make_dummy_gaussian_file(
    route_string="modred", filename="test.gjf", **attrs
):
    """Factory for a :class:`GaussianFileMixin` with ``%chk``/``%mem=32GB``/
    ``%nproc=8`` link-0 lines, a modredundant group mixing a frozen and a
    scan coordinate, and the given ``route_string`` (default ``"modred"``).
    """
    from chemsmart.utils.mixins import GaussianFileMixin

    return make_mixin_instance(
        GaussianFileMixin,
        contents=[
            "%chk=test.chk",
            "%mem=32GB",
            "%nproc=8",
            "#p opt freq",
            "modred",
        ],
        route_string=route_string,
        filename=filename,
        modredundant_group=["B 2 12 F", "B 9 2 S 10 0.05"],
        **attrs,
    )


def make_dummy_folder(folder):
    """Factory for a :class:`FolderMixin` over ``folder``."""
    from chemsmart.utils.mixins import FolderMixin

    return make_mixin_instance(FolderMixin, folder=folder)


def make_dummy_folder_output(main_out=None, secondary_out=None):
    """Factory for a :class:`FolderOutputMixin` delegating, in order, to
    the ``main_out`` and ``secondary_out`` parsers (either may be
    ``None``).
    """
    from chemsmart.utils.mixins import FolderOutputMixin

    return make_mixin_instance(
        FolderOutputMixin,
        FILE_PARSERS=("main_out", "secondary_out"),
        main_out=main_out,
        secondary_out=secondary_out,
    )


def invoke_orca_cli(cli_args, ctx_obj=None, *, catch_exceptions=False):
    """Invoke the ``orca`` CLI group with ``cli_args`` (``ctx_obj``
    defaults to ``{}``) and return the Click result. Pass
    ``catch_exceptions=True`` to assert on ``result.exception`` /
    ``result.output`` instead of letting errors propagate."""
    from chemsmart.cli.orca.orca import orca as orca_cli

    return CliRunner().invoke(
        orca_cli,
        cli_args,
        obj={} if ctx_obj is None else ctx_obj,
        catch_exceptions=catch_exceptions,
    )


def run_orca_and_capture_settings(
    job_class_path,
    cli_args,
    ctx_obj=None,
    *,
    job_cls=None,
    catch_exceptions=False,
    autospec=False,
):
    """Run the orca CLI with a patched job class and capture settings.

    Returns ``(result, settings)``; ``settings`` is ``None`` when the job
    class was never instantiated (e.g. the CLI rejected the arguments).

    Pass ``autospec=True`` to patch with a signature-checked mock, so the
    test fails if the CLI calls the job with arguments its constructor
    doesn't accept. Pass ``job_cls`` to supply the mock yourself and
    inspect its calls (labels, call counts) afterwards. Pass
    ``catch_exceptions=True`` to assert on error exits instead of letting
    exceptions propagate.
    """
    captured_settings = None

    if job_cls is not None:
        patcher = patch(job_class_path, new=job_cls)
    else:
        patcher = patch(job_class_path, autospec=autospec)

    with patcher as mock_job_cls:
        if job_cls is None:
            mock_job_cls.return_value = MagicMock()
        result = invoke_orca_cli(
            cli_args, ctx_obj, catch_exceptions=catch_exceptions
        )
        if mock_job_cls.call_args is not None:
            captured_settings = mock_job_cls.call_args[1].get("settings")

    return result, captured_settings


def run_grouper_and_capture_job_kwargs(
    cli_args, *, job_cls=None, catch_exceptions=False
):
    """Run the grouper CLI with a patched ``GrouperJob`` and capture the
    keyword arguments it was constructed with.

    Grouper jobs have no settings object, so the grouper analogue of
    ``run_gaussian_and_capture_settings`` captures the ``GrouperJob``
    constructor kwargs instead. Returns ``(result, job_kwargs)``;
    ``job_kwargs`` is ``None`` when ``GrouperJob`` was never instantiated
    (e.g. the CLI rejected the arguments).

    Pass ``job_cls`` to supply the mock yourself and inspect its calls
    (e.g. call counts) afterwards. Pass ``catch_exceptions=True`` to
    assert on ``result.exception`` instead of letting errors propagate.
    """
    from chemsmart.cli.grouper import grouper as grouper_cli

    captured_kwargs = None
    if job_cls is None:
        job_cls = MagicMock(name="grouper_job_cls")

    with patch("chemsmart.jobs.grouper.GrouperJob", new=job_cls):
        result = CliRunner().invoke(
            grouper_cli, cli_args, catch_exceptions=catch_exceptions
        )
    if job_cls.call_args is not None:
        captured_kwargs = job_cls.call_args.kwargs

    return result, captured_kwargs


def run_crest_and_capture_settings(job_class_path, cli_args, ctx_obj=None):
    """Run the crest CLI with a patched job class and capture settings.

    Unlike the other ``run_*_and_capture_settings`` helpers, this also
    returns the mock job class itself, since several crest CLI tests need
    to inspect other constructor kwargs (e.g. ``label``) in addition to
    ``settings``::

        result, settings, mock_job_cls = run_crest_and_capture_settings(
            "chemsmart.jobs.crest.conformers.CRESTConformerSearchJob",
            ["-p", "test", "-f", filename, "-c", "0", "-m", "1",
             "conformers"],
        )
        assert result.exit_code == 0
    """
    from chemsmart.cli.crest.crest import crest as crest_cli

    if ctx_obj is None:
        ctx_obj = {"jobrunner": MagicMock()}
    runner = CliRunner()
    captured_settings = None

    with patch(job_class_path) as mock_job_cls:
        mock_job_cls.return_value = MagicMock()
        result = runner.invoke(
            crest_cli,
            cli_args,
            obj=ctx_obj,
            catch_exceptions=False,
        )
        if mock_job_cls.call_args is not None:
            captured_settings = mock_job_cls.call_args[1].get("settings")

    return result, captured_settings, mock_job_cls


def invoke_mol_with_visualize(cli_args, ctx_obj=None):
    """Invoke ``mol … visualize`` with all PyMOL job execution mocked out."""
    from chemsmart.cli.mol.mol import mol as mol_group

    runner = CliRunner()
    if ctx_obj is None:
        ctx_obj = {}

    @mol_group.command("_test_noop")
    @click.pass_context
    def _noop(ctx):
        pass

    try:
        with (
            patch.object(
                mol_cli_module,
                "Molecule",
                MagicMock(),
            ) as mock_molecule_cls,
            patch.object(
                mol_cli_module,
                "BaseFolder",
                MagicMock(),
            ) as mock_folder_cls,
        ):
            # Setup folder mock to return mock files
            mock_folder_instance = MagicMock()
            mock_folder_instance.get_all_output_files_in_current_folder_by_program.return_value = [
                "/fake/dir/mol.log"
            ]
            mock_folder_cls.return_value = mock_folder_instance

            # Setup molecule mock
            mock_molecule_cls.from_filepath.return_value = MagicMock()

            result = runner.invoke(
                mol_group,
                cli_args + ["_test_noop"],
                obj=ctx_obj,
                catch_exceptions=False,
            )
    finally:
        mol_group.commands.pop("_test_noop", None)

    return result


def write_hybrid_palette_file(path, schemes=None):
    """Write a hybrid palette JSON file and return its path."""
    if schemes is None:
        from chemsmart.jobs.mol.visualize import PyMOLHybridVisualizationJob

        schemes = PyMOLHybridVisualizationJob.load_palette_schemes(
            PyMOLHybridVisualizationJob.builtin_palette_file()
        )
    Path(path).write_text(json.dumps({"schemes": schemes}), encoding="utf-8")
    return str(path)


def invoke_mol_cli(cli_args, ctx_obj=None):
    """Invoke ``mol`` CLI with provided args."""
    from chemsmart.cli.mol.mol import mol as mol_group

    runner = CliRunner()
    if ctx_obj is None:
        ctx_obj = {}
    return runner.invoke(
        mol_group, cli_args, obj=ctx_obj, catch_exceptions=False
    )


def run_mol_and_capture_kwargs(job_class_path, cli_args):
    """Run the ``mol`` CLI with ``job_class_path`` patched and capture the
    keyword arguments the job class was constructed with (``None`` if it
    never was)::

        result, kwargs = run_mol_and_capture_kwargs(
            "chemsmart.jobs.mol.nci.PyMOLNCIJob",
            ["-f", xyz_file, "nci"],
        )
    """
    with patch(job_class_path) as mock_job_cls:
        mock_job_cls.return_value = MagicMock()
        result = invoke_mol_cli(cli_args)
        call_kwargs = None
        if mock_job_cls.call_args is not None:
            call_kwargs = mock_job_cls.call_args.kwargs
    return result, call_kwargs


def run_nciplot_and_capture_kwargs(cli_args):
    """Run the ``nciplot`` CLI with ``NCIPLOTJob`` patched and capture the
    keyword arguments it was constructed with (``None`` if it never was)::

        result, kwargs = run_nciplot_and_capture_kwargs(["-f", xyz_file])
    """
    with patch.object(nciplot_cli_module, "NCIPLOTJob") as mock_job_cls:
        mock_job_cls.return_value = MagicMock()
        result = CliRunner().invoke(nciplot, cli_args, catch_exceptions=False)
        call_kwargs = None
        if mock_job_cls.call_args is not None:
            call_kwargs = mock_job_cls.call_args.kwargs
    return result, call_kwargs


def make_thermochemistry_mock(
    vibrational_frequencies,
    jobtype="opt",
    check_imaginary_frequencies=True,
    s_freq_cutoff_cm=None,
    h_freq_cutoff_cm=None,
    rotational_mode="gaussian",
):
    """Build a ``MagicMock`` mimicking a :class:`Thermochemistry` instance,
    configured with the attributes ``Thermochemistry.cleaned_frequencies``
    reads, so tests stay free of direct ``MagicMock`` construction::

        mock = make_thermochemistry_mock(
            vibrational_frequencies=[-50.0, 100.0],
            jobtype="opt",
            check_imaginary_frequencies=False,
        )
        result = Thermochemistry.cleaned_frequencies.fget(mock)
        assert result == [100.0, 100.0]
    """
    from chemsmart.analysis.thermochemistry import Thermochemistry

    mock = MagicMock(spec=Thermochemistry)
    mock.vibrational_frequencies = vibrational_frequencies
    mock.jobtype = jobtype
    mock.check_imaginary_frequencies = check_imaginary_frequencies
    mock.s_freq_cutoff_cm = s_freq_cutoff_cm
    mock.h_freq_cutoff_cm = h_freq_cutoff_cm
    mock.rotational_mode = rotational_mode
    mock.filename = "dummy.log"
    mock.target = "dummy.log"
    return mock


# ── pKa CLI helpers ──
def write_program_signature_file(path: Path, program: str):
    signatures = {
        "gaussian": "Gaussian, Inc.\n",
        "orca": "* O   R   C   A *\n",
        "unknown": "Some random text\n",
    }
    path.write_text(signatures[program], encoding="utf-8")


def build_pka_outputs(tmp_path: Path, program: str):
    names = [
        "ha.log",
        "a.log",
        "hb.log",
        "b.log",
        "has.log",
        "as.log",
        "hbs.log",
        "bs.log",
    ]
    files = {}
    for n in names:
        p = tmp_path / n
        write_program_signature_file(p, program)
        files[n] = str(p)
    return files


def invoke_pka_direct(runner, files, delta_g_proton=-265.9):
    return runner.invoke(
        run,
        [
            "pka",
            "-s",
            "direct",
            "-dG",
            str(delta_g_proton),
            "analyze",
            "-ha",
            files["ha.log"],
            "-a",
            files["a.log"],
            "-has",
            files["has.log"],
            "-as",
            files["as.log"],
        ],
    )


def invoke_pka(runner, files):
    return runner.invoke(
        run,
        [
            "pka",
            "analyze",
            "-ha",
            files["ha.log"],
            "-a",
            files["a.log"],
            "-hr",
            files["hb.log"],
            "-r",
            files["b.log"],
            "-has",
            files["has.log"],
            "-as",
            files["as.log"],
            "--href-solv",
            files["hbs.log"],
            "--ref-solv",
            files["bs.log"],
            "-rp",
            "6.75",
        ],
    )


def require_backend_pka_subcommand(command_group, backend):
    runner = CliRunner()
    result = runner.invoke(command_group, [backend, "--help"])
    assert result.exit_code == 0, result.output
    if "\n  pka" not in result.output:
        pytest.skip(
            f"{backend} backend pka subcommand is not registered in this build."
        )


class FakeThermochemistry:
    def __init__(self, filename, **kwargs):
        self.filename = filename
        self.electronic_energy = -627.0
        self.qrrho_gibbs_free_energy = -628.0


def write_test_backend_project(tmp_path, backend):
    config_root = tmp_path / "chemsmart_cfg"
    backend_cfg_dir = config_root / backend
    backend_cfg_dir.mkdir(parents=True)
    (backend_cfg_dir / "test.yaml").write_text(
        "gas:\n"
        "  functional: B3LYP\n"
        "  basis: def2-SVP\n"
        "solv:\n"
        "  functional: B3LYP\n"
        "  basis: def2-SVP\n"
        "  freq: false\n"
        "  solvent_model: smd\n"
        "  solvent_id: water\n",
        encoding="utf-8",
    )
    return config_root


def build_pka_batch_table(tmp_path):
    acid1 = tmp_path / "acid1.xyz"
    acid1.write_text(
        "2\nacid1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n", encoding="utf-8"
    )
    acid2 = tmp_path / "acid2.xyz"
    acid2.write_text(
        "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n", encoding="utf-8"
    )

    table = tmp_path / "pka_scale.csv"
    table.write_text(
        "filepath,proton_index,charge,multiplicity\n"
        f"{acid1},2,0,1\n"
        f"{acid2},2,1,2\n",
        encoding="utf-8",
    )
    return table


def _record_array_submission(
    captured, jobs, test, cli_args, batch_job, array_concurrency
):
    captured["submissions"].append(
        {
            "jobs": list(jobs),
            "test": test,
            "cli_args": cli_args,
            "batch_job": batch_job,
            "array_concurrency": array_concurrency,
        }
    )


def attach_fake_array_server(monkeypatch, tmp_path, captured=None):
    """Patch ``Server.from_servername`` with a fake ``dummy`` server whose
    ``submit_array_job`` and ``submit`` record a dict per call in
    ``captured["submissions"]`` (``jobs``, ``test``, ``cli_args``,
    ``batch_job``, ``array_concurrency``). Changes into ``tmp_path``.
    Returns ``(fake_server, captured)``."""
    from chemsmart.settings.server import Server

    monkeypatch.chdir(tmp_path)
    if captured is None:
        captured = {}
    captured["submissions"] = []
    fake_server = Server(name="dummy")

    def _fake_submit_array(
        batch_job,
        array_concurrency=None,
        test=False,
        cli_args=None,
        **kw,
    ):
        _record_array_submission(
            captured,
            batch_job.jobs,
            test,
            cli_args,
            batch_job,
            array_concurrency,
        )

    def _fake_submit(job, test=False, cli_args=None, **kw):
        _record_array_submission(captured, [job], test, cli_args, None, None)

    fake_server.submit_array_job = _fake_submit_array
    fake_server.submit = _fake_submit
    monkeypatch.setattr(
        "chemsmart.settings.server.Server.from_servername",
        lambda _name: fake_server,
    )
    return fake_server, captured


def submitted_jobs(captured):
    """Return job objects recorded by fake submit handlers."""
    jobs = []
    for entry in captured["submissions"]:
        if isinstance(entry, dict):
            jobs.extend(entry["jobs"])
        else:
            jobs.append(entry[0])
    return jobs


def assert_pka_analysis_finds_job_outputs(directory, outputs, program):
    """Check that ``pka analyze`` discovers the outputs a pKa job writes.

    ``outputs`` maps each discovery role to the label a real pKa job gave
    that output: ``ha_gas``, ``a``, ``ha_solv``, ``a_solv`` and, with a
    reference, ``href_gas``, ``ref``, ``href_solv``, ``ref_solv``. An
    empty file is written for each, then auto-discovery starts from the
    ``ha_gas`` (and ``href_gas``) file as ``-ha`` (``-hr``) would. The jobs
    and the analysis name these files in different modules, so this is
    what catches a naming change on one side only.
    """
    from chemsmart.utils.datasets import (
        discover_pka_reference_companion_outputs,
    )
    from chemsmart.utils.io import (
        discover_pka_target_companion_outputs,
        get_program_output_extensions,
    )

    extension = get_program_output_extensions(program)[0]
    paths = {
        role: os.path.join(directory, f"{label}{extension}")
        for role, label in outputs.items()
    }
    for path in paths.values():
        open(path, "w").close()

    found = discover_pka_target_companion_outputs(
        paths["ha_gas"], program=program
    )
    if "href_gas" in paths:
        found.update(
            discover_pka_reference_companion_outputs(
                paths["href_gas"], program=program
            )
        )
    expected = {
        role: path
        for role, path in paths.items()
        if role not in ("ha_gas", "href_gas")
    }
    missed = {
        role: (os.path.basename(found[role]), os.path.basename(path))
        for role, path in expected.items()
        if found.get(role) != path
    }
    assert not missed, f"analysis looked for (found, written): {missed}"


def submitted_pka_child_jobs(captured):
    """Unwrap a submitted pKa batch container into its child jobs."""
    from chemsmart.jobs.batch import BatchJob

    if not captured["submissions"]:
        return []
    first = captured["submissions"][0]
    if isinstance(first, dict):
        return list(first["jobs"])
    job = first[0]
    if isinstance(job, BatchJob):
        return list(job.jobs)
    if isinstance(job, list):
        return job
    return [job]


def submitted_cli_args(captured):
    """Return cli_args from the first captured array/single submission."""
    if not captured["submissions"]:
        return None
    first = captured["submissions"][0]
    if isinstance(first, dict):
        return first["cli_args"]
    return first[2]


def build_pka_shared(**overrides):
    """Minimal 'pka_shared' dict matching the keys the `pka` group builds."""
    shared = dict(
        scheme="direct",
        reference=None,
        reference_proton_index=None,
        reference_color_code=None,
        reference_charge=None,
        reference_multiplicity=None,
        reference_conjugate_base_charge=None,
        reference_conjugate_base_multiplicity=None,
        delta_g_proton=None,
        conjugate_base_charge=None,
        conjugate_base_multiplicity=None,
        solvent_model=None,
        solvent_id=None,
        temperature=None,
        concentration=None,
        pressure=None,
        cutoff_entropy_grimme=None,
        cutoff_enthalpy=None,
        entropy_method=None,
        skip_completed=False,
    )
    shared.update(overrides)
    return shared


def invoke_sub_process_pipeline_directly(
    cli_tokens,
    batch_entry=None,
    subcommand_list=None,
    _omit_subcommand_key=False,
    job=None,
    captured=None,
    jobrunner_attrs=None,
    ctx_obj=None,
    **result_kwargs,
):
    """Directly invoke ``sub``'s result callback with a stubbed
    ``CtxObjArguments.reconstruct_command_line`` output.

    This bypasses the need to build a fully realistic
    ``ctx.obj["subcommand"]`` chain (which only ``MyGroup``/``MyCommand``
    invocation normally populates) so that ``_replace_batch_table_tokens``
    can be driven with exact, hand-picked token lists to reach its less
    common rewrite branches.

    Pass ``job`` to submit something other than a bare stand-in (a list,
    a ``BatchJob`` or a nestable parent), ``jobrunner_attrs`` to set
    attributes on the mock jobrunner, ``ctx_obj`` for extra ``ctx.obj``
    entries (e.g. ``num_nodes``), and a ``captured`` dict to receive
    ``cli_args`` plus, for batch submissions, ``batch_job``,
    ``batch_cli_args`` and ``policy``.
    """
    from types import SimpleNamespace
    from unittest.mock import MagicMock, patch

    import click

    import chemsmart.cli.sub as sub_module
    from chemsmart.settings.server import Server

    class _StubArgs:
        def __init__(self, commands, entry_point):
            pass

        def reconstruct_command_line(self):
            return ["placeholder"] + list(cli_tokens)

    fake_server = Server(name="dummy")
    if captured is None:
        captured = {}
    captured.setdefault("cli_args", None)
    fake_server.submit = (
        lambda job, test=False, cli_args=None, **kw: captured.update(
            cli_args=cli_args
        )
    )
    fake_server.submit_batch = (
        lambda batch_job, policy=None, test=False, cli_args=None: (
            captured.update(
                batch_job=batch_job, batch_cli_args=cli_args, policy=policy
            )
        )
    )

    if job is None:
        job = SimpleNamespace()
        if batch_entry is not None:
            job._batch_entry = batch_entry

    if subcommand_list is None:
        subcommand_list = [{"name": "sub", "kwargs": {}}]

    kwargs = {"test": False, "print_command": False, "server": "dummy"}
    kwargs.update(result_kwargs)

    with (
        patch.object(sub_module, "CtxObjArguments", _StubArgs),
        patch(
            "chemsmart.settings.server.Server.from_servername",
            lambda _name: fake_server,
        ),
    ):
        ctx = click.Context(sub_module.sub)
        mock_jobrunner = MagicMock()
        mock_jobrunner.server = fake_server
        for name, value in (jobrunner_attrs or {}).items():
            setattr(mock_jobrunner, name, value)
        ctx.obj = {"jobrunner": mock_jobrunner, **(ctx_obj or {})}
        if not _omit_subcommand_key:
            ctx.obj["subcommand"] = subcommand_list
        with ctx:
            sub_module.sub._result_callback(job, **kwargs)

    return captured["cli_args"]


# ── pubchem HTTP fakes ──
class MockHTTPResponse:
    def __init__(self, text=None, status_code=200):
        self.text = text
        self.status_code = status_code

    def raise_for_status(self):
        pass


def make_http_response(text=None, status_code=200, raise_exc=None):
    response = MockHTTPResponse(text=text, status_code=status_code)
    if raise_exc is not None:
        response.raise_for_status = lambda: (_ for _ in ()).throw(raise_exc)
    return response


def make_http_error(status_code):
    error = RequestsHTTPError(f"HTTP {status_code}")
    error.response = MockHTTPResponse(status_code=status_code)
    return error


# ── Gaussian project-settings stub ──
class ConcreteGaussianProjectSettings(GaussianProjectSettings):
    """A hardcoded (non-YAML) project settings subclass, exercising
    the base class's own default method implementations."""

    PROJECT_NAME = "concrete_test_project"
    functional = "b3lyp"
    small_basis = "sto-3g"
    large_basis = "def2tzvp"


# ── xTB project-settings stub ──
class MyXTBProjectSettings(XTBProjectSettings):
    PROJECT_NAME = "my_project"
    gfn_version = "gfnff"


# ── CtxObjArguments option kwargs ──
def make_ctx_option_kwargs(
    value,
    nargs=1,
    is_multiple=False,
    type_name="string",
    is_flag=False,
    secondary_opts=None,
):
    return {
        "value": value,
        "nargs": nargs,
        "is_multiple": is_multiple,
        "type": MagicMock(name=type_name),
        "is_flag": is_flag,
        "secondary_opts": secondary_opts or [],
    }


# ── script-analysis mocks ──
def make_fukui_output(shift):
    output = MagicMock()
    output.energies = [-100.0 + shift]
    output.mulliken_atomic_charges = {"1C": 0.1 + shift}
    output.natural_charges = {"1C": 0.2 + shift}
    output.hirshfeld_charges = {"1C": 0.3 + shift}
    output.hirshfeld_cm5_charges = {"1C": 0.4 + shift}
    return output


def make_thermochemistry_results_mock():
    thermo = MagicMock()
    thermo.electronic_energy = -100.0
    thermo.zero_point_energy = 0.05
    thermo.enthalpy = -99.9
    thermo.qrrho_enthalpy = -99.9
    thermo.entropy_times_temperature = -0.02
    thermo.qrrho_entropy_times_temperature = -0.02
    thermo.gibbs_free_energy = -99.92
    thermo.qrrho_gibbs_free_energy = -99.92
    thermo.qrrho_gibbs_free_energy_qh = -99.92
    thermo.qrrho_gibbs_free_energy_qs = -99.92
    thermo.imaginary_frequencies = []
    thermo.jobtype = "opt"
    thermo.vibrational_frequencies = [100.0]
    return thermo


# ── mock job for submitter tests ──
def make_mock_job(
    label="job1", program="Gaussian", complete=False, folder="."
):
    job = MagicMock()
    job.label = label
    job.PROGRAM = program
    job.execution_name = Job.execution_name.fget(job)
    job.folder = folder
    job.is_complete.return_value = complete
    return job


# ── structure (InChI / CXSMILES) test helpers ──
def load_last_molecule(filepath):
    """Read ``filepath`` with ``Molecule.from_filepath``; if it yields a list
    (multi-structure file), return its last molecule."""
    mol = Molecule.from_filepath(filepath)
    if isinstance(mol, list):
        mol = mol[-1]
    return mol


def cxsmiles_core(cxsmiles):
    """Extract the SMILES part before the CX coordinate extension."""
    return cxsmiles.split(" |")[0]


def read_stripped_text(filepath):
    """Return the contents of ``filepath`` with surrounding whitespace
    stripped (e.g. an expected-output reference file)."""
    with open(filepath, "r", encoding="utf-8") as f:
        return f.read().strip()


# ── thermochemistry / Boltzmann CLI helpers ──
BOLTZMANN_JOB = "chemsmart.jobs.thermochemistry.boltzmann.BoltzmannAverageThermochemistryJob"


def run_boltzmann_and_capture_kwargs(cli_args, obj=None):
    """Run the ``thermochemistry ... boltzmann`` CLI with a patched job class
    and capture the constructor call kwargs, plus the mock job instance (to
    check whether ``compute_boltzmann_averages``/``show_results`` were
    invoked). ``obj`` (default ``{}``) is the Click context object.
    Returns ``(result, call_kwargs, mock_instance)``."""
    obj = {} if obj is None else obj
    with patch(BOLTZMANN_JOB) as mock_job_cls:
        mock_instance = MagicMock()
        mock_job_cls.return_value = mock_instance
        result = CliRunner().invoke(
            thermochemistry,
            cli_args,
            obj=obj,
            catch_exceptions=True,
        )
        call_kwargs = None
        if mock_job_cls.call_args is not None:
            call_kwargs = mock_job_cls.call_args.kwargs
    return result, call_kwargs, mock_instance


def run_thermochemistry_directory_mode(cli_args, obj=None):
    """Invoke ``thermochemistry <cli_args> boltzmann`` with a patched
    Boltzmann job class, so the group's own directory/filename-resolution
    logic runs (populating ``obj``, the context object) without reaching
    the real per-job computation. Returns ``(result, obj)``."""
    obj = {} if obj is None else obj
    result, _, _ = run_boltzmann_and_capture_kwargs(
        [*cli_args, "boltzmann"], obj
    )
    return result, obj


def make_spec_thermochemistry_mock(**attrs):
    """Build a ``MagicMock(spec=Thermochemistry)`` with the given attributes,
    for calling ``Thermochemistry`` property/method implementations on a
    controlled stand-in."""
    from chemsmart.analysis.thermochemistry import Thermochemistry

    mock = MagicMock(spec=Thermochemistry)
    for key, value in attrs.items():
        setattr(mock, key, value)
    return mock


def thermochemistry_cached_value(name, mock):
    """Evaluate ``Thermochemistry``'s cached property ``name`` on ``mock``
    (calls the underlying function, bypassing the cache)."""
    from chemsmart.analysis.thermochemistry import Thermochemistry

    return Thermochemistry.__dict__[name].func(mock)


# ── update / configuration-updater helpers ──
class FakeYamlParser:
    """Stand-in for the real ruamel.yaml.YAML() parser instance returned
    by ServerUpdater._yaml(), for exercising load()'s error and
    not-a-Mapping branches without needing malformed real files."""

    def __init__(self, load_result=None, load_error=None):
        self._result = load_result
        self._error = load_error

    def load(self, text):
        if self._error is not None:
            raise self._error
        return self._result


# ── utils test helpers ──
def make_executable_file(path):
    """Write a minimal ``#!/bin/sh`` script at ``path`` and mark it
    executable (``0o755``), e.g. a stand-in for an external program on
    ``PATH``."""
    write_text_file(path, "#!/bin/sh\n")
    os.chmod(str(path), 0o755)


# ── xTB CLI helpers ──
def invoke_xtb_cli(cli_args, ctx_obj=None, *, catch_exceptions=False):
    """Invoke the ``xtb`` CLI group with ``cli_args`` and return the Click
    result. ``ctx_obj`` defaults to ``{"jobrunner": MagicMock()}``; pass
    ``catch_exceptions=True`` to assert on ``result.exception`` /
    ``result.output`` instead of letting errors propagate."""
    from chemsmart.cli.xtb.xtb import xtb as xtb_cli

    return CliRunner().invoke(
        xtb_cli,
        cli_args,
        obj={"jobrunner": MagicMock()} if ctx_obj is None else ctx_obj,
        catch_exceptions=catch_exceptions,
    )


def run_xtb_and_capture_settings(job_path, args, *, catch_exceptions=False):
    """Run the ``xtb`` CLI with the job class at ``job_path`` patched and
    capture the ``settings`` it was constructed with (``None`` if it never
    was). Returns ``(result, settings, mock_job_cls)``; inspect
    ``mock_job_cls`` for labels, call counts, etc."""
    mock_job = MagicMock()
    with patch(job_path, return_value=mock_job) as mock_job_cls:
        result = invoke_xtb_cli(args, catch_exceptions=catch_exceptions)
        settings = (
            mock_job_cls.call_args[1]["settings"]
            if mock_job_cls.call_args is not None
            else None
        )
    return result, settings, mock_job_cls


def assert_runner_was_configured(job, options):
    """Assert a job factory passed its runner options to the runner only.

    ``options`` is the ``server``, ``scratch`` and ``fake`` mapping given to
    the factory, as in the ``runner_options`` fixture.
    """
    assert job.jobrunner is not None
    assert job.jobrunner.server is options["server"]
    assert job.jobrunner.scratch is False
    assert job.jobrunner.fake is True
    assert not set(options) & set(job.kwargs)


def write_revqm9_npz(path):
    """Write a small ragged archive in the revQM9 layout."""
    coords = np.empty(2, dtype=object)
    numbers = np.empty(2, dtype=object)
    elements = np.empty(2, dtype=object)
    coords[:] = [np.zeros((1, 3)), np.array([[0, 0, 0], [0, 0, 0.74]])]
    numbers[:] = [np.array([2]), np.array([1, 1])]
    elements[:] = [np.array(["He"]), np.array(["H", "H"])]
    np.savez_compressed(
        path, coords=coords, charges=numbers, elements=elements
    )
    return coords


def npz_test_flaky(fails_on, error=RuntimeError("perception failed")):
    from chemsmart.database.assemble import NPZAssembler

    original = NPZAssembler.get_molecule_info
    calls = {"count": 0}

    def get_molecule_info(assembler, molecule):
        calls["count"] += 1
        if calls["count"] == fails_on:
            raise error
        return original(assembler, molecule)

    return patch.object(NPZAssembler, "get_molecule_info", get_molecule_info)


def npz_test_record(io_test_directory, filename, dataset=None):
    from chemsmart.database.assemble import NPZAssembler

    source = os.path.join(io_test_directory, filename)
    return next(NPZAssembler(source, index="1", dataset=dataset).assemble())


def npz_test_stored(tmp_path, io_test_directory, filename, *options):
    from chemsmart.cli.database.assemble import assemble
    from chemsmart.database.database import Database

    source = os.path.join(io_test_directory, filename)
    output = tmp_path / "records.db"
    result = CliRunner().invoke(
        assemble,
        ["-f", source, "-i", "1", "-o", str(output), *options],
        obj={},
    )
    assert result.exit_code == 0, (result.output, result.exception)
    return Database(str(output)).get_record(record_index=1)


def copy_pyscf_output(source_folder, destination):
    """Copy a committed PySCF output, returning the path of its log."""
    os.makedirs(destination)
    label = os.path.basename(source_folder)
    for suffix in (".out", ".h5"):
        shutil.copy(
            os.path.join(source_folder, label + suffix),
            os.path.join(destination, "calc" + suffix),
        )
    return os.path.join(destination, "calc.out")


def replace_pyscf_spec_field(logfile, field, value):
    """Change one applied setting of a copied PySCF result.

    The file is read and rewritten with the driver's own HDF5 functions, so
    the new value is stored exactly as a real run would store it.
    """
    resultsfile = os.path.splitext(logfile)[0] + ".h5"
    stored = PySCFH5File(resultsfile)
    write_pyscf_h5(
        resultsfile,
        spec={**stored.spec, field: value},
        provenance=stored.provenance,
        status=stored.status,
        results=stored.results,
    )


def changed_value(value):
    """Return a value of the same kind as ``value`` that differs from it."""
    if value is None:
        return 1
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1
    if isinstance(value, str):
        return value + "_changed"
    return [changed_value(value[0]), *value[1:]]


def read_pyscf_output_folder(folder):
    """Return a PySCFOutput for the run stored in ``folder``."""
    label = os.path.basename(folder)
    logfile = os.path.join(folder, f"{label}.out")
    assert os.path.exists(logfile)
    assert os.path.exists(os.path.join(folder, f"{label}.h5"))
    return PySCFOutput(logfile)


def make_pyscf_casscf_settings(active_space, **overrides):
    """Return CASSCF/cc-pVDZ single-point settings for an active space."""
    settings = {
        "ab_initio": "casscf",
        "basis": "cc-pvdz",
        "density_fit": False,
        "jobtype": "sp",
        "multiplicity": 1,
        "active_space": active_space,
    }
    return PySCFJobSettings(**{**settings, **overrides})


def make_pyscf_settings(jobtype, **overrides):
    """Return valid B3LYP/def2-SVP singlet settings, with any overrides."""
    settings = {
        "functional": "b3lyp",
        "basis": "def2-svp",
        "charge": 0,
        "multiplicity": 1,
        "jobtype": jobtype,
    }
    return PySCFJobSettings(**{**settings, **overrides})


def run_pyscf_ccpvdz_sp(
    run_pyscf_driver, symbols, positions, multiplicity, **method
):
    """Run an exact-integral cc-pVDZ single point through the PySCF driver."""
    from chemsmart.jobs.pyscf.singlepoint import PySCFSinglePointJob

    molecule = Molecule(
        symbols=symbols,
        positions=np.array(positions, dtype=float),
        charge=0,
        multiplicity=multiplicity,
    )
    return run_pyscf_driver(
        PySCFSinglePointJob,
        molecule,
        "sp",
        basis="cc-pvdz",
        density_fit=False,
        scf_tol=1e-10,
        multiplicity=multiplicity,
        **method,
    )[1]


def run_pyscf_active_space_sp(
    run_pyscf_driver,
    atom,
    active_space,
    method="casscf",
    multiplicity=1,
    label=None,
    **settings,
):
    """Run a cc-pVDZ CASCI or CASSCF single point for a PySCF atom string."""
    from pyscf import gto

    from chemsmart.jobs.pyscf.singlepoint import PySCFSinglePointJob

    mol = gto.M(atom=atom, unit="Angstrom", spin=multiplicity - 1)
    molecule = Molecule(
        symbols=[mol.atom_symbol(i) for i in range(mol.natm)],
        positions=mol.atom_coords(unit="Angstrom"),
        charge=0,
        multiplicity=multiplicity,
    )
    return run_pyscf_driver(
        PySCFSinglePointJob,
        molecule,
        "sp",
        label=label,
        ab_initio=method,
        basis="cc-pvdz",
        density_fit=False,
        scf_tol=1e-10,
        multiplicity=multiplicity,
        active_space=active_space,
        **settings,
    )[1]


def missing_distribution(name):
    """Stand in for ``importlib.metadata.version`` when nothing is installed."""
    from importlib import metadata

    raise metadata.PackageNotFoundError(name)


def make_pyscf_results_payload():
    """Return a representative B2 payload with exact numeric arrays."""
    spec = {
        "label": "water_hess",
        "program": "pyscf",
        "jobtype": "hess",
        "engine": "cpu",
        "xc": "b3lyp",
        "method": "b3lyp",
        "basis": "def2-svp",
        "charge": 0,
        "spin": 0,
        "multiplicity": 1,
        "solvent_model": "smd",
        "solvent_id": "water",
        "density_fit": True,
        "aux_basis": "def2-universal-jkfit",
        "defgrid": "defgrid3",
        "scf_tol": 1.0e-9,
        "opt_solver": "geometric",
        "opt_maxsteps": 100,
        "stages": ["scf", "hess"],
        "symbols": ["O", "H", "H"],
        "settings_digest": "settings-sha256",
    }
    provenance = {
        "pyscf_version": "2.14.0",
        "gpu4pyscf_version": None,
        "libxc_version": "7.0.0",
        "chemsmart_version": "3.1.4",
        "numpy_version": "1.26.4",
        "h5py_version": "3.16.0",
        "python_version": "3.10.20",
        "interpreter": "/opt/compute/bin/python",
        "host": "compute-node",
        "engine": "cpu",
        "num_threads": 2,
        "cuda_visible_devices": "",
        "started_at": "2026-08-02T12:00:00+0000",
        "ended_at": "2026-08-02T12:00:02+0000",
        "wall_seconds": 2.0,
        "core_seconds": 4.0,
        "settings_digest": "settings-sha256",
        "project_yaml_digest": "project-sha256",
    }
    status = {
        "normal_termination": True,
        "stages": {
            "scf": {"converged": True, "iterations": 7},
            "hess": {"converged": True},
        },
        "failure": None,
    }
    results = {
        "energies": np.asarray([-76.3], dtype=np.float64),
        "positions": np.asarray(
            [[0.0, 0.0, 0.0], [0.7, 0.5, 0.0], [-0.7, 0.5, 0.0]],
            dtype=np.float64,
        ),
        "forces": np.asarray(
            [[0.0, 0.0, 0.0], [1.0e-5, 0.0, 0.0], [-1.0e-5, 0.0, 0.0]],
            dtype=np.float64,
        ),
        "mo_energy": np.asarray([-0.5, 0.1], dtype=np.float64),
        "mo_occ": np.asarray([2.0, 0.0], dtype=np.float64),
        "vibrational_frequencies": np.asarray(
            [1600.0, 3900.0, 4010.0], dtype=np.float64
        ),
        "normal_modes": np.arange(27, dtype=np.float64).reshape(3, 3, 3),
        "mulliken_charges": np.asarray([-0.3, 0.15, 0.15], dtype=np.float64),
        "dipole_moment": np.asarray([0.0, 1.8, 0.0], dtype=np.float64),
        "point_group": "C2v",
    }
    return spec, provenance, status, results


def submit_for_test(server_yaml_file, *args):
    """Run ``chemsmart sub --test`` with ``args``, writing scripts only."""
    return CliRunner().invoke(
        sub, ["-s", server_yaml_file, "--test", *map(str, args)]
    )


def extract_run_script_cli_args(run_script):
    """Extract the CLI arg list passed to ``run([...])`` in a run script."""
    run_tree = ast.parse(Path(run_script).read_text(encoding="utf-8"))
    run_call = next(
        node
        for node in ast.walk(run_tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "run"
        and len(node.args) == 1
    )
    return ast.literal_eval(run_call.args[0])


def run_generated_script_command(run_script):
    """Run the command of a generated run script, as a compute node would."""
    match = re.search(
        r"run\((\[.*\])\)", Path(run_script).read_text(encoding="utf-8")
    )
    return CliRunner().invoke(run, ast.literal_eval(match.group(1)))


def run_submit_script(submit_script):
    """Run a generated PBS script as a node would; return its exit status."""
    folder = Path(submit_script).parent
    return subprocess.run(
        ["bash", str(submit_script)],
        cwd=folder,
        env={**os.environ, "PBS_O_WORKDIR": str(folder)},
        capture_output=True,
    ).returncode


def rdkit_mol_without_bonds(symbols):
    """Return an editable RDKit molecule with these atoms and no bonds."""
    rdkit_mol = Chem.RWMol()
    for symbol in symbols:
        rdkit_mol.AddAtom(Chem.Atom(symbol))
    return rdkit_mol


def rdkit_bond_orders(rdkit_mol):
    """Return the bond order of each bond, keyed by its pair of atom indices."""
    return {
        frozenset((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())): (
            bond.GetBondTypeAsDouble()
        )
        for bond in rdkit_mol.GetBonds()
    }


def assert_uses_submitting_python(submit_script):
    """The node must find the Python that has chemsmart installed."""
    text = Path(submit_script).read_text(encoding="utf-8")
    # The folder is quoted, as the script is run by a shell.
    python_dir = quote_path(os.path.dirname(sys.executable))
    assert f"export PATH={python_dir}:" in text


def capture_grouper_thermo_parameters(directory, *cutoff_args):
    """Return the thermochemistry parameters of a directory-mode grouper job."""
    result, job_kwargs = run_grouper_and_capture_job_kwargs(
        ["-d", directory, "-p", "gaussian", "-E", "qhG", *cutoff_args, "rmsd"]
    )
    assert result.exit_code == 0, result.output
    return job_kwargs["thermo_parameters"]


def read_grouper_structures(folder):
    """Return the text of each group's xyz file under ``folder``, by name."""
    return {
        path.name: path.read_text(encoding="utf-8")
        for path in Path(folder).rglob("*_group_*.xyz")
    }


def invoke_sterimol(*args):
    """Run ``chemsmart run sterimol`` with ``args``."""
    return CliRunner().invoke(run, ["sterimol", *map(str, args)])


def run_sterimol_to_json(tmp_path, *args):
    """Run ``chemsmart run sterimol`` successfully; return its JSON report."""
    output = tmp_path / "report.json"
    result = invoke_sterimol(*args, "--output", output)
    assert result.exit_code == 0, result.output
    return json.loads(output.read_text(encoding="utf-8"))


def assert_sterimol_matches(report, reference):
    """Compare a report with reference (L, B1, B5) values.

    L and B5 are analytical. B1 is sampled more coarsely than the morfeus
    references, so it has a wider tolerance.
    """
    length, b1, b5 = reference
    assert report["L"] == pytest.approx(length, abs=1e-4)
    assert report["B1"] == pytest.approx(b1, abs=1e-3)
    assert report["B5"] == pytest.approx(b5, abs=1e-4)


def write_xyz_file(path, symbols, frames):
    """Write the frames (each an (N, 3) array) to ``path``; return the path."""
    lines = []
    for positions in frames:
        lines += [str(len(symbols)), "generated for a test"]
        lines += [
            f"{symbol} {x:.6f} {y:.6f} {z:.6f}"
            for symbol, (x, y, z) in zip(symbols, positions)
        ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


def rdkit_embed_and_optimize(smiles, seed=1):
    """Return an RDKit Mol with one UFF-optimized 3D conformer (Hs added)."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    # fixed seed for deterministic embedding
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    AllChem.EmbedMolecule(mol, params)
    AllChem.UFFOptimizeMolecule(mol)
    return mol


def interatomic_distances(molecule):
    """Return every interatomic distance of a Molecule, in atom-pair order.

    Invariant to rotation and translation, so structures from different
    programs compare without alignment.
    """
    rows, columns = np.triu_indices(molecule.num_atoms, k=1)
    return molecule.distance_matrix[rows, columns]


def path_end_deviation(path, reference_path):
    """Return the largest distance deviation between two paths' ends.

    The ends are compared as an unordered pair: which branch an IRC calls
    forward is the sign an eigensolver gave the imaginary mode.
    """
    ends = [interatomic_distances(path[i]) for i in (0, -1)]
    references = [interatomic_distances(reference_path[i]) for i in (0, -1)]
    straight = max(
        np.abs(ends[0] - references[0]).max(),
        np.abs(ends[1] - references[1]).max(),
    )
    crossed = max(
        np.abs(ends[0] - references[1]).max(),
        np.abs(ends[1] - references[0]).max(),
    )
    return min(straight, crossed)


def orca_structures(directory, name, index="-1"):
    """Return the structure ORCA wrote to ``name`` (``index=":"``: all)."""
    return Molecule.from_filepath(
        os.path.join(directory, name),
        index=index,
        return_list=index == ":",
    )


def orca_saddle_frequencies(orca_output):
    """Return the modes ORCA's Freq printed at its optimised HCN saddle.

    An OptTS + Freq output holds two frequency blocks, the initial
    Hessian's at the guess and the final one; ORCAOutput returns both, so
    the last three (3N - 6 for bent HCN) are the saddle's.
    """
    assert orca_output.normal_termination
    modes = orca_output.vibrational_frequencies[-3:]
    assert modes[0] < 0 < modes[1]
    return modes


def pyscf_hartree_fock(atom, basis, spin=0):
    """Return a converged RHF (closed shell) or ROHF reference.

    Built with PySCF directly, outside CHEMSMART, as an independent
    reference for the driver's results.
    """
    from pyscf import gto
    from pyscf.scf import hf, rohf

    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    reference = rohf.ROHF if spin else hf.RHF
    return reference(mol).run(conv_tol=1e-10)


def pyscf_rhf_minimum(symbols, positions, basis):
    """Return the energy and distances of an RHF minimum found by geomeTRIC.

    Optimised with PySCF's own geomeTRIC interface, outside CHEMSMART.
    """
    from pyscf import gto
    from pyscf.geomopt import geometric_solver
    from pyscf.scf import hf

    mol = gto.M(atom=list(zip(symbols, positions)), basis=basis, verbose=0)
    mf = hf.RHF(mol)
    mf.conv_tol = 1e-10
    converged, optimised = geometric_solver.kernel(mf, maxsteps=100)
    assert converged
    energy = hf.RHF(optimised).run(conv_tol=1e-10).e_tot
    minimum = Molecule(
        symbols=list(symbols),
        positions=optimised.atom_coords(unit="Angstrom"),
    )
    return energy, interatomic_distances(minimum)


def nevpt2_in_final_orbitals(reference, mc, nroots, ss=None):
    """Return SC-NEVPT2 per root on a CASCI in a CASSCF's final orbitals.

    The CI vectors are converged to 1e-12: NEVPT2 is not variational in
    them.
    """
    from pyscf import mcscf, mrpt

    casci = mcscf.CASCI(reference, mc.ncas, mc.nelecas)
    if ss is not None:
        casci.fix_spin_(ss=ss)
    casci.fcisolver.nroots = nroots
    casci.fcisolver.conv_tol = 1e-12
    casci.kernel(mc.mo_coeff)
    return [mrpt.NEVPT(casci, root=i).kernel() for i in range(nroots)]


def make_frequency_analysis(frequencies, **overrides):
    """Build a ProjectedFrequencyAnalysis; ``n_projected`` defaults to 7."""
    values = {
        "frequencies": np.asarray(frequencies, dtype=float),
        "n_projected": 7,
    }
    values.update(overrides)
    return ProjectedFrequencyAnalysis(**values)


def make_seam_analysis(frequencies=None, **overrides):
    """Build a one-atom SeamAnalysis at a minimum unless overridden.

    ``frequencies`` is a ProjectedFrequencyAnalysis or None.
    """
    values = {
        "energy_a": -1.0,
        "energy_b": -1.0,
        "positions_angstrom": np.zeros((1, 3)),
        "atomic_masses": np.ones(1),
        "multiplicity_a": 1,
        "multiplicity_b": 3,
        "n_negative": 0,
        "minimum_criterion": SEAM_CURVATURE_CRITERION,
        "frequency_analysis": frequencies,
    }
    values.update(overrides)
    return SeamAnalysis(**values)


def make_known_spectrum_model(linear=False):
    """Build a three-atom Hessian with known seam eigenvalues.

    The expected spectrum is constructed with an independent SVD so it can
    check the MECP projection code. Positions are in Bohr. Return
    ``(positions, masses, hessian, diff_grad, spectrum, n_projected)``;
    ``linear=True`` places the atoms on a line.
    """
    positions = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0] if linear else [0.0, 1.0, 0.0],
        ]
    )
    masses = np.array([1.0, 12.0, 16.0])
    sqrt_mass = np.repeat(np.sqrt(masses), 3)
    centered = positions - np.average(positions, axis=0, weights=masses)
    external = []
    for axis in np.eye(3):
        external.append(
            (np.tile(axis, (3, 1)) * np.sqrt(masses)[:, None]).ravel()
        )
        external.append(
            (np.cross(centered, axis) * np.sqrt(masses)[:, None]).ravel()
        )
    u, singular, _ = np.linalg.svd(
        np.column_stack(external), full_matrices=True
    )
    rank = np.count_nonzero(singular > 1.0e-10)
    normal = u[:, rank]
    basis = u[:, rank + 1 :]
    spectrum = np.linspace(0.01, 0.03, basis.shape[1])
    weighted = (basis * spectrum) @ basis.T
    hessian = weighted * np.outer(sqrt_mass, sqrt_mass)
    diff_grad = (normal * sqrt_mass).reshape(3, 3)
    return positions, masses, hessian, diff_grad, spectrum, rank + 1


def compute_projected_frequencies(positions, masses, hessian, diff_grad):
    """Run the MECP mass-weighted projection on a bare job.

    Return ``(frequencies, modes, eigenvalues, n_projected)`` from
    ``_projected_frequencies_and_modes`` without running any state jobs.
    """
    job = make_bare(
        GaussianMECPJob,
        molecule=SimpleNamespace(most_abundant_masses=masses),
    )
    return job._projected_frequencies_and_modes(hessian, positions, diff_grad)


def write_orca_hessian_file(path, matrix):
    """Write ``matrix`` as an ORCA ``.hess`` file in 5-column blocks."""
    n = len(matrix)
    lines = ["$orca_hessian_file", "$hessian", str(n)]
    for first in range(0, n, 5):
        columns = list(range(first, min(first + 5, n)))
        lines.append(" ".join(map(str, columns)))
        for row in range(n):
            lines.append(
                str(row)
                + " "
                + " ".join(f"{matrix[row, col]:.12E}" for col in columns)
            )
    lines.append("$end")
    path.write_text("\n".join(lines), encoding="utf-8")


def make_orca_mecp_settings(**kwargs):
    """ORCAMECPJobSettings for a sextet/quartet cation unless overridden."""
    values = {
        "charge": 1,
        "multiplicity1": 6,
        "multiplicity2": 4,
        "functional": "B3LYP",
        "basis": "TZVP",
    }
    values.update(kwargs)
    return ORCAMECPJobSettings(**values)


NODE_BATCH_DEFAULT_NODE = {"cores": 128, "mem_gb": 256, "gpus": 0}
NODE_BATCH_DEFAULT_TASK = {"cores": 2, "mem_gb": 4, "gpus": 0}


def make_node_server(scheduler="SLURM", **overrides):
    """Return a :class:`Server` whose node has 128 cores and 256 GB."""
    settings = {
        "SCHEDULER": scheduler,
        "NUM_CORES": 128,
        "MEM_GB": 256,
        "NUM_GPUS": 0,
        "SUBMIT_COMMAND": "sbatch",
    }
    settings.update(overrides)
    return Server(f"node-{scheduler.lower()}", **settings)


def make_node_batch(**overrides):
    """Return a one-task SLURM :class:`NodeBatch` with the default resources."""
    values = {
        "manifest_path": "mols_nodes.json",
        "num_nodes": 1,
        "node": NODE_BATCH_DEFAULT_NODE,
        "task": NODE_BATCH_DEFAULT_TASK,
        "placement": {"kind": "slurm"},
        "task_script": "chemsmart_task_mols_nodes.sh",
        "labels": ["mol_idx0_opt"],
    }
    values.update(overrides)
    return NodeBatch(**values)


def write_node_batch_manifest(
    tmp_path, num_tasks, num_nodes=2, placement=None
):
    """Write a minimal node-batch manifest under ``tmp_path`` and return its path."""
    manifest = tmp_path / "mols_nodes.json"
    manifest.write_text(
        json.dumps(
            {
                "num_nodes": num_nodes,
                # 6 cores per node / 2 per task = 3 tasks per node.
                "node": {"cores": 6, "mem_gb": 12, "gpus": 0},
                "task": {"cores": 2, "mem_gb": 2, "gpus": 0},
                "placement": placement or {"kind": "slurm"},
                "task_script": "chemsmart_task_mols_nodes.sh",
                "labels": [f"mol_idx{i}_opt" for i in range(num_tasks)],
            }
        )
    )
    return str(manifest)


def make_fake_node_batch_launch(
    *,
    failing=(),
    write_status=True,
    newline=True,
    overlap_count=0,
    blocked_tasks=(),
    release_on_task=None,
):
    """Return a deterministic fake ``subprocess.run`` and its call record.

    Uses ``threading.Event`` barriers rather than wall-clock sleeps to verify
    concurrency overlap and immediate slot reuse without timing flakiness.
    ``record["start"]`` and ``record["end"]`` hold positions in one shared
    sequence of events, not times, so two events never tie.
    """
    lock = threading.Lock()
    event_order = itertools.count()
    reached_peak = threading.Event()
    release_blocked = threading.Event()
    record = {
        "running": {},
        "peak": {},
        "start": {},
        "end": {},
        "prefix": {},
        "commands": {},
        "env": {},
        "stdin": {},
    }

    def _run(command, **kwargs):
        *prefix, bash, script, raw_task_id, output = command
        # Only remote-shell launchers receive quoted arguments. Unquoting a
        # plain Windows path would strip its backslashes.
        if os.path.basename(prefix[0]) in SHELL_LAUNCHERS:
            script, raw_task_id, output = (
                shlex.split(arg)[0] for arg in (script, raw_task_id, output)
            )
        assert bash == "bash" and script.endswith(
            "chemsmart_task_mols_nodes.sh"
        )
        task_id, node = int(raw_task_id), tuple(prefix)
        with lock:
            record["prefix"][task_id] = prefix
            record["commands"][task_id] = list(command)
            record["env"][task_id] = kwargs.get("env")
            record["stdin"][task_id] = kwargs.get("stdin")
            record["running"][node] = record["running"].get(node, 0) + 1
            record["peak"][node] = max(
                record["peak"].get(node, 0), record["running"][node]
            )
            record["start"][task_id] = next(event_order)
            if (
                overlap_count
                and sum(record["running"].values()) >= overlap_count
            ):
                reached_peak.set()
        if overlap_count:
            assert reached_peak.wait(timeout=5.0)
        if task_id == release_on_task:
            release_blocked.set()
        if task_id in blocked_tasks:
            assert release_blocked.wait(timeout=5.0)
        with open(f"{output}.out", "w") as f:
            f.write(f"out {task_id}" + ("\n" if newline else ""))
        if write_status:
            with open(f"{output}.status", "w") as f:
                f.write("1\n" if task_id in failing else "0\n")
        with lock:
            record["running"][node] -= 1
            record["end"][task_id] = next(event_order)
        return subprocess.CompletedProcess(command, 0, "", "")

    return _run, record


def write_node_batch_for_submitter(submitter_cls, server, task=None):
    """Write a two-task node batch using ``submitter_cls`` into the cwd."""
    jobs = [SimpleNamespace(label=f"mol_idx{i}_opt") for i in (1, 2)]
    submitter_cls(job=jobs[0], server=server).write_node_batch_job(
        batch_job=BatchJob(jobs=jobs, label="mol_batch"),
        num_nodes=5,
        task=task or NODE_BATCH_DEFAULT_TASK,
        cli_args=[["gaussian", "-i", "1"], ["gaussian", "-i", "2"]],
    )


def invoke_sub_node_batch_cli(tmp_path, project, log, *options, server=None):
    """Run ``chemsmart sub --test -N 5 -n 2 ... gaussian ... opt`` in tmp_path."""
    active_server = server if server is not None else make_node_server()
    with patch("chemsmart.cli.sub.Server.current", return_value=active_server):
        result = CliRunner().invoke(
            sub,
            [
                "--test",
                "-N",
                "5",
                "-n",
                "2",
                *options,
                "gaussian",
                "-p",
                project,
                "-f",
                log,
                "-i",
                "1-3",
                "opt",
            ],
        )
    assert result.exit_code == 0, (result.output, result.exception)
    manifest = next(tmp_path.glob("*_nodes.json"))
    run_script = next(tmp_path.glob("chemsmart_run_*_nodes.py"))
    return json.loads(manifest.read_text()), run_script.read_text()


def parse_array_task_cli(run_script: str) -> dict[int, list[str]]:
    """Extract and parse ``TASK_CLI`` from a generated ``ArrayRunScript``."""
    return ast.literal_eval(run_script.split("TASK_CLI = ")[1].split("\n")[0])


class DummyThermochemistryOutput(ThermochemistryMixin):
    """Minimal output class supplying only what ThermochemistryMixin needs."""

    def __init__(self, entropy_in_si, temperature_in_K=298.15):
        self.electronic_entropy_in_si_units = entropy_in_si
        self.vibrational_entropy_in_si_units = entropy_in_si
        self.rotational_entropy_in_si_units = entropy_in_si
        self.translational_entropy_in_si_units = entropy_in_si
        self.entropy_in_J_per_mol_per_K = entropy_in_si
        self.temperature_in_K = temperature_in_K


@contextmanager
def conda_sources(prefix, conda_exe="", on_path=None):
    """Set the running environment, ``$CONDA_EXE`` and the conda on
    ``PATH``; the last two are absent by default."""
    with (
        patch("chemsmart.utils.environment.sys.prefix", str(prefix)),
        patch.dict("os.environ", {"CONDA_EXE": str(conda_exe)}),
        patch(
            "chemsmart.utils.environment.conda_executable",
            **(
                {"return_value": on_path}
                if on_path
                else {"side_effect": FileNotFoundError()}
            ),
        ),
    ):
        yield


def make_conda_installation(root):
    """Create a conda root; return its ``conda`` executable."""
    write_text_file(root / "etc" / "profile.d" / "conda.sh", "")
    return write_text_file(root / "bin" / "conda", "")


# ── Iterate & JLGO helpers ──


class RecordingIterateRunner:
    """Minimal runner double counting ``run()`` invocations."""

    def __init__(self, exit_code=0):
        self.calls = 0
        self.exit_code = exit_code

    def run(self, iterate_job, progress_callback=None, **kwargs):
        self.calls += 1
        return SimpleNamespace(exit_code=self.exit_code)


class CountingChoices(list):
    """List wrapper counting how many times it is iterated."""

    def __init__(self, items):
        super().__init__(items)
        self.visits = 0

    def __iter__(self):
        self.visits += 1
        return super().__iter__()


def _parse_iterate_xyz_text(text, source):
    """Parse merged or single-structure Iterate XYZ text by comment label."""
    lines = text.splitlines()
    structures = {}
    cursor = 0

    while cursor < len(lines):
        if not lines[cursor].strip():
            cursor += 1
            continue

        atom_count = int(lines[cursor].strip())
        cursor += 1
        label = lines[cursor].strip()
        cursor += 1

        symbols = []
        coordinates = []
        for line in lines[cursor : cursor + atom_count]:
            fields = line.split()
            assert (
                len(fields) >= 4
            ), f"Malformed XYZ atom line in {source}: {line}"
            symbols.append(fields[0])
            coordinates.append([float(value) for value in fields[1:4]])
        cursor += atom_count

        assert label, f"Missing XYZ comment label in {source}"
        assert label not in structures, f"Duplicate XYZ label: {label}"
        structures[label] = (symbols, np.asarray(coordinates, dtype=float))

    return structures


def read_iterate_xyz(path):
    """Parse a merged or single-structure XYZ file by comment label."""
    xyz_path = Path(path)
    return _parse_iterate_xyz_text(
        xyz_path.read_text(encoding="utf-8"), xyz_path
    )


def read_iterate_zip(path):
    """Read an Iterate ZIP archive, asserting deflate and unique .xyz order."""
    zip_path = Path(path)
    structures = {}
    with zipfile.ZipFile(zip_path, mode="r") as archive:
        infos = archive.infolist()
        filenames = [info.filename for info in infos]
        assert len(filenames) == len(
            set(filenames)
        ), f"Duplicate ZIP entries in {zip_path}: {filenames}"
        for info in infos:
            assert info.compress_type == zipfile.ZIP_DEFLATED, (
                f"Expected ZIP_DEFLATED for {info.filename}, "
                f"got {info.compress_type}"
            )
            assert (
                info.filename.endswith(".xyz")
                and "/" not in info.filename
                and "\\" not in info.filename
            ), f"Unexpected ZIP entry name: {info.filename}"
            entry_label = info.filename[:-4]
            assert entry_label, f"Empty stem in {info.filename}"
            entry_text = archive.read(info.filename).decode("utf-8")
            parsed = _parse_iterate_xyz_text(
                entry_text, f"{zip_path}:{info.filename}"
            )
            assert list(parsed) == [
                entry_label
            ], f"ZIP entry {info.filename} contained labels {list(parsed)}"
            assert entry_label not in structures
            structures[entry_label] = parsed[entry_label]
    return structures


def assert_iterate_structures_match(
    actual,
    expected,
    *,
    atol=5e-5,
    core_atom_count=None,
    core_atol=5e-5,
):
    """Compare labels, atom order, and coordinates for two structure maps."""
    assert set(actual) == set(expected)
    for label in sorted(expected):
        actual_symbols, actual_positions = actual[label]
        expected_symbols, expected_positions = expected[label]
        assert actual_symbols == expected_symbols, label
        if core_atom_count is not None:
            np.testing.assert_allclose(
                actual_positions[:core_atom_count],
                expected_positions[:core_atom_count],
                rtol=0,
                atol=core_atol,
                err_msg=f"{label} (core[:{core_atom_count}])",
            )
        np.testing.assert_allclose(
            actual_positions,
            expected_positions,
            rtol=0,
            atol=atol,
            err_msg=label,
        )


def build_iterate_job_from_config_path(
    config_path,
    jobrunner,
    tmp_path,
    *,
    combination_mode="independent",
    timeout=120,
    min_substituted_sites=None,
    max_substituted_sites=None,
    exact_substituted_sites=None,
    outputfile=None,
    **job_kwargs,
):
    """Build an IterateJob from a validated YAML configuration path."""
    from chemsmart.jobs.iterate.job import IterateJob
    from chemsmart.jobs.iterate.settings import (
        IterateJobSettings,
        resolve_algorithm_config,
    )
    from chemsmart.utils.iterate import validate_yaml_config

    config_path = Path(config_path)
    tmp_path = Path(tmp_path)
    raw_config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    config = validate_yaml_config(raw_config, str(config_path))
    algorithm_config = resolve_algorithm_config(
        yaml_algorithm=config.get("algorithm")
    )
    settings = IterateJobSettings(
        config_file=str(config_path),
        algorithm_config=algorithm_config,
        combination_mode=combination_mode,
        min_substituted_sites=min_substituted_sites,
        max_substituted_sites=max_substituted_sites,
        exact_substituted_sites=exact_substituted_sites,
    )
    settings.skeleton_list = config["skeletons"]
    settings.substituent_list = config["substituents"]
    resolved_outputfile = (
        str(tmp_path / config_path.stem)
        if outputfile is None
        else str(outputfile)
    )
    return IterateJob(
        settings=settings,
        jobrunner=jobrunner,
        nprocs=1,
        timeout=timeout,
        outputfile=resolved_outputfile,
        **job_kwargs,
    )


def build_iterate_job_from_standard_config(
    config,
    jobrunner,
    tmp_path,
    *,
    combination_mode="independent",
    algorithm_config=None,
    outputfile=None,
    **job_kwargs,
):
    """Build an IterateJob directly from a normalized standard config dict."""
    from chemsmart.jobs.iterate.job import IterateJob
    from chemsmart.jobs.iterate.settings import (
        IterateJobSettings,
        resolve_algorithm_config,
    )

    tmp_path = Path(tmp_path)
    settings = IterateJobSettings(
        algorithm_config=algorithm_config or resolve_algorithm_config(),
        combination_mode=combination_mode,
    )
    settings.skeleton_list = config["skeletons"]
    settings.substituent_list = config["substituents"]
    resolved_outputfile = (
        str(tmp_path / "standard_iterate")
        if outputfile is None
        else str(outputfile)
    )
    return IterateJob(
        settings=settings,
        jobrunner=jobrunner,
        nprocs=1,
        outputfile=resolved_outputfile,
        **job_kwargs,
    )


def build_iterate_job(
    configs_dir,
    config_name,
    jobrunner,
    tmp_path,
    *,
    combination_mode="independent",
    timeout=120,
    min_substituted_sites=None,
    max_substituted_sites=None,
    exact_substituted_sites=None,
    outputfile=None,
    **job_kwargs,
):
    """Build a real IterateJob from one of the IterateTests YAML fixtures."""
    return build_iterate_job_from_config_path(
        Path(configs_dir) / config_name,
        jobrunner,
        tmp_path,
        combination_mode=combination_mode,
        timeout=timeout,
        min_substituted_sites=min_substituted_sites,
        max_substituted_sites=max_substituted_sites,
        exact_substituted_sites=exact_substituted_sites,
        outputfile=outputfile,
        **job_kwargs,
    )


def make_iterate_direct_config(tmp_path, **overrides):
    """Build a normalized direct Iterate config rooted at ``tmp_path``."""
    from chemsmart.cli.iterate.direct_cmd import build_iterate_direct_config

    kwargs = {
        "skeleton_files": ("a.gjf",),
        "skeleton_groups": ("[1]",),
        "skeleton_indices": (),
        "skeleton_labels": (),
        "substituent_files": ("Me.gjf",),
        "substituent_indices": (1,),
        "substituent_groups": ("[1]",),
        "substituent_labels": (),
        "path_base_dir": str(tmp_path),
    }
    kwargs.update(overrides)
    return build_iterate_direct_config(**kwargs)


def write_overlapping_slot_config(
    tmp_path,
    input_dir,
    name="overlapping_slots.yaml",
    *,
    shared_substituent=False,
):
    """Write an overlapping-slot Iterate YAML config using ``input_dir``."""
    input_dir = Path(input_dir)
    benzene = input_dir / "benzene.xyz"
    methane = input_dir / "methane.xyz"
    water = input_dir / "water.xyz"
    if shared_substituent:
        substituents = f"""\
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [1, 2]
"""
    else:
        substituents = f"""\
  - file_path: "{water.as_posix()}"
    label: OH
    link_index: 1
    groups: [1]
  - file_path: "{methane.as_posix()}"
    label: Me
    link_index: 1
    groups: [2]
"""

    return write_text_file(
        Path(tmp_path) / name,
        f"""\
skeletons:
  - file_path: "{benzene.as_posix()}"
    label: overlap
    skeleton_indices: "1-6"
    slots:
      - group: 1
        link_indices: [1, 2]
      - group: 2
        link_indices: [2, 3]
substituents:
{substituents}""",
    )


def iterate_assignment_signature(combo):
    """Return a sorted tuple signature for an IterateCombination."""
    return tuple(
        sorted(
            (
                assignment.skeleton_link_index,
                assignment.substituent_idx,
                assignment.substituent_link_index,
            )
            for assignment in combo.assignments
        )
    )


def capture_iterate_jobs(monkeypatch):
    """Monkeypatch ``IterateJob.run`` to capture constructed jobs."""
    from chemsmart.jobs.iterate.job import IterateJob

    captured_jobs = []

    def fake_run(self, *args, **kwargs):
        captured_jobs.append(self)

    monkeypatch.setattr(IterateJob, "run", fake_run)
    return captured_jobs


def make_minimal_iterate_report(
    max_substituted_sites,
    *,
    min_substituted_sites=1,
    error=False,
    **overrides,
):
    """Construct a minimal IterateReport for rendering unit tests."""
    from chemsmart.jobs.iterate.report import (
        ERROR_CODE_INTERNAL,
        IterateReport,
    )

    kwargs = {
        "run_id": "test",
        "chemsmart_version": "test",
        "rdkit_version": "test",
        "started_at": datetime(2026, 1, 1, 0, 0, 0),
        "finished_at": datetime(2026, 1, 1, 0, 0, 1),
        "duration_seconds": 1.0,
        "working_directory": ".",
        "command_line": "chemsmart run iterate yaml -f config.yaml",
        "config_file": "config.yaml",
        "algorithm_name": "etkdg",
        "algorithm_options": {},
        "combination_mode": "independent",
        "min_substituted_sites": min_substituted_sites,
        "max_substituted_sites": max_substituted_sites,
        "extra_error_codes": [ERROR_CODE_INTERNAL] if error else [],
        "exit_code_override": 1 if error else None,
    }
    kwargs.update(overrides)
    return IterateReport(**kwargs)


def candidate(index, **overrides):
    """Build a test JLGO ``_CandidateSolution``."""
    from chemsmart.jobs.iterate.jlgo import _CandidateSolution

    return replace(
        _CandidateSolution(
            x=np.array([float(index)]),
            objective=-float(index),
            raw_ok=True,
            equality_error=0.0,
            inequality_slack=1.0,
            message="test candidate",
            iterations=1,
            function_evaluations=1,
            detected_early=False,
        ),
        **overrides,
    )


def controlled_search(
    monkeypatch, mode, stages, passing=(), repairs=(), **kwargs
):
    """Supply solved candidates to exercise search/repair/acceptance flow."""
    from chemsmart.jobs.iterate.jlgo import (
        JointLagrangeConfig,
        JointLagrangeOptimizer,
        Mol,
        StartBuildStats,
        _StartRecord,
    )

    optimizer = JointLagrangeOptimizer(
        Mol([[0, 0, 0], [0, 0, 4]], ["C", "H"]),
        [Mol([[0, 0, 0]], ["C"])],
        [0],
        [0],
        config=JointLagrangeConfig(
            quality_mode=mode, use_convergence_detection=False, **kwargs
        ),
    )
    repair_queue = iter(repairs)
    calls = []
    solutions = {id(s): s for stage in stages for s in stage}

    def build(level):
        return [
            _StartRecord(np.array([id(s)]), 0, 1, np.empty(0))
            for s in stages[level]
        ], StartBuildStats()

    def solve(record, use_detection, enforce_quality=False):
        calls.append(enforce_quality)
        if enforce_quality:
            return next(repair_queue, candidate(0, raw_ok=False))
        return solutions[int(record.x0[0])]

    monkeypatch.setattr(
        optimizer, "_sampling_levels", lambda: range(len(stages))
    )
    monkeypatch.setattr(optimizer, "_build_starts", build)
    monkeypatch.setattr(optimizer, "_solve_one", solve)
    monkeypatch.setattr(
        optimizer,
        "_make_result_molecule",
        lambda x: (Mol([[x[0], 0, 0]], ["C"]), {0: (0, 1)}),
    )
    monkeypatch.setattr(
        optimizer,
        "_quality_metrics",
        lambda mol, ranges: {
            "min_nonbond": 2.1 if mol.positions[0, 0] in passing else 1.8,
            "n_close_20": 0 if mol.positions[0, 0] in passing else 1,
            "vdw075_overlap_sum": 0.1,
        },
    )
    monkeypatch.setattr(
        optimizer, "_quality_violation", lambda s: 100 - s.x[0]
    )
    return optimizer, calls
