"""Formatted checkpoint Hessians and conversion failure handling."""

import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from chemsmart.io.gaussian.hessian import GaussianHessianFile
from chemsmart.io.molecules.structure import Molecule
from chemsmart.jobs.gaussian.mecp import GaussianMECPJob
from chemsmart.jobs.gaussian.runner import GaussianJobRunner
from chemsmart.jobs.gaussian.settings import GaussianMECPJobSettings
from tests.helpers import make_bare

FCHK = (
    "Test checkpoint\nSP RHF STO-3G\n"
    "Number of atoms                            I                1\n"
    "Cartesian Force Constants                  R   N=           6\n"
    " 1.123456789012D+00 2.0E-02 3.0E+00 -4.0E-02 5.0E-02\n"
    " 6.0E+00\n"
)


def test_fchk_preserves_precision_and_unpacks_lower_triangle(tmp_path):
    path = tmp_path / "state.fchk"
    path.write_text(FCHK, encoding="utf-8")
    checkpoint = GaussianHessianFile(path)
    assert checkpoint.num_atoms == 1
    assert checkpoint.filepath == str(path.resolve())
    matrix = checkpoint.read_hessian()
    np.testing.assert_array_equal(
        matrix,
        [[1.123456789012, 0.02, -0.04], [0.02, 3.0, 0.05], [-0.04, 0.05, 6.0]],
    )


@pytest.mark.parametrize(
    "contents",
    [
        FCHK.replace("I                1", "I                2"),
        FCHK.replace("N=           6", "N=           5"),
        FCHK.replace(" 6.0E+00\n", ""),
        FCHK.replace("6.0E+00", "nan"),
        FCHK.replace("6.0E+00", "Next field I 3"),
        "No Hessian\n",
        FCHK.replace("I                1", "I                0"),
    ],
)
def test_fchk_rejects_invalid_data(tmp_path, contents):
    path = tmp_path / "state.fchk"
    path.write_text(contents, encoding="utf-8")
    with pytest.raises(RuntimeError):
        GaussianHessianFile(path).read_hessian()


@pytest.mark.parametrize("failure", [None, "process", "invalid", "atom_count"])
def test_conversion_uses_environment_and_never_reuses_old_output(
    tmp_path, monkeypatch, failure
):
    import chemsmart.jobs.gaussian.runner as module

    runner = make_bare(
        GaussianJobRunner, _get_executable=lambda: "/configured Gaussian/g16"
    )
    env = {"PATH": "/configured Gaussian", "GAUSS_EXEDIR": "configured"}
    runner._update_os_environ = lambda job: env
    monkeypatch.setattr(module.os, "access", lambda path, mode: True)
    chk = tmp_path / "state.chk"
    chk.write_bytes(b"new checkpoint")
    destination = tmp_path / "state.fchk"
    destination.write_text("old result", encoding="utf-8")
    job = SimpleNamespace(
        chkfile=str(chk),
        folder=str(tmp_path),
        label="state",
        molecule=SimpleNamespace(
            symbols=["H", "H"] if failure == "atom_count" else ["H"]
        ),
    )

    # formchk sits next to the configured executable; on Windows the
    # absolute path gains a drive letter and backslashes.
    formchk = os.path.join(
        os.path.dirname(os.path.abspath("/configured Gaussian/g16")),
        "formchk",
    )

    def run(command, **kwargs):
        assert command[:2] == [formchk, str(chk)]
        assert kwargs["env"] == env
        assert kwargs["check"] is True
        if failure == "process":
            raise subprocess.CalledProcessError(1, command)
        Path(command[2]).write_text(
            "invalid" if failure == "invalid" else FCHK, encoding="utf-8"
        )

    monkeypatch.setattr(module.subprocess, "run", run)
    if failure:
        with pytest.raises(RuntimeError):
            runner.format_hessian_checkpoint(job)
        assert destination.read_text(encoding="utf-8") == "old result"
    else:
        result = runner.format_hessian_checkpoint(job)
        assert result[0, 0] == 1.123456789012
        assert destination.read_text(encoding="utf-8") == FCHK
    assert not list(tmp_path.glob("formchk-*"))


def test_missing_reference_checkpoint_prevents_analytic_job(tmp_path):
    job = make_bare(
        GaussianMECPJob,
        folder=str(tmp_path),
        settings=GaussianMECPJobSettings(functional="b3lyp", basis="6-31g"),
        molecule=Molecule(symbols=["H"], positions=np.zeros((1, 3))),
        label="test",
        _state_checkpoint_files={
            ("check", "A"): str(tmp_path / "missing.chk")
        },
    )
    with pytest.raises(
        RuntimeError, match="requires the reference checkpoint"
    ):
        job._run_state(
            np.zeros((1, 3)), "hessian_analytic", "A", "check", analytic=True
        )


def test_missing_analytic_checkpoint_prevents_conversion(tmp_path):
    runner = make_bare(GaussianJobRunner)
    with pytest.raises(RuntimeError, match="Missing analytic checkpoint"):
        runner.format_hessian_checkpoint(
            SimpleNamespace(chkfile=str(tmp_path / "missing.chk"))
        )


def test_formchk_missing_executable_is_reported(tmp_path, monkeypatch):
    import chemsmart.jobs.gaussian.runner as module

    chk = tmp_path / "state.chk"
    chk.write_bytes(b"checkpoint")
    runner = make_bare(
        GaussianJobRunner,
        _update_os_environ=lambda job: {"PATH": ""},
        _get_executable=lambda: "g16",
    )
    monkeypatch.setattr(module.os, "access", lambda *args: False)
    monkeypatch.setattr(module, "which", lambda *args, **kwargs: None)
    with pytest.raises(RuntimeError, match="formchk was not found"):
        runner.format_hessian_checkpoint(SimpleNamespace(chkfile=str(chk)))


def test_formatted_hessian_rejects_extra_values(tmp_path):
    path = tmp_path / "extra.fchk"
    path.write_text(
        FCHK.replace("6.0E+00", "6.0E+00 7.0E+00"), encoding="utf-8"
    )
    with pytest.raises(RuntimeError, match="Invalid Hessian data"):
        GaussianHessianFile(str(path)).read_hessian()


def test_formatted_checkpoint_without_force_constants_is_rejected(tmp_path):
    path = tmp_path / "no_hessian.fchk"
    path.write_text(
        "Number of atoms                            I                1\n",
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="Missing Hessian"):
        GaussianHessianFile(str(path)).read_hessian()
