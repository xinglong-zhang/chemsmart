"""PyMOL fixtures."""

import json
import runpy
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import numpy as np
import pytest

from chemsmart.io.molecules.structure import Molecule
from chemsmart.jobs.mol.runner import PyMOLJobRunner, PyMOLPopulationJobRunner


@pytest.fixture
def population_molecule():
    """Three signs, two hydrogen isotopes, and non-sequential dict order."""
    mol = Molecule(
        symbols=["O", "H", "H"],
        positions=np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
        ),
    )
    mol.mulliken_atomic_charges = {"H3": 0.0, "O1": -0.25, "H2": 0.25}
    mol.mulliken_spin_densities = {"H2": -0.125678, "H3": 0.0, "O1": 1.125678}
    mol._mulliken_geometry = (
        ["1 8 0 0 0 0".split(), "2 1 0 1 0 0".split(), "3 1 0 0 1 0".split()],
        ["15.999", "2.014", "1.008"],
        "Mulliken charges and spin densities:",
    )
    return mol


@pytest.fixture
def population_backend(monkeypatch, tmp_path, pbs_server):
    """Run the standalone script in process with a reordered PyMOL model."""
    from PIL import Image

    monkeypatch.chdir(tmp_path)
    runner = PyMOLPopulationJobRunner(server=pbs_server)
    monkeypatch.setattr(PyMOLPopulationJobRunner, "executable", "pymol")
    cmd = MagicMock()
    cmd.get_model.return_value = SimpleNamespace(
        atom=[
            SimpleNamespace(index=8, symbol="H", coord=(0, 1, 0)),
            SimpleNamespace(index=2, symbol="O", coord=(0, 0, 0)),
            SimpleNamespace(index=5, symbol="H", coord=(1, 0, 0)),
        ],
        bond=[SimpleNamespace(index=(1, 0)), SimpleNamespace(index=(1, 2))],
    )
    cmd.get_view.return_value = [
        *np.eye(3).ravel(),
        0,
        0,
        -4,
        0,
        0,
        0,
        0,
        0,
        0,
    ]
    cmd.get_setting_float.return_value = 90
    cmd.save.side_effect = lambda path: Path(path).write_bytes(b"session")

    def png(path, width, height, **kwargs):
        Image.new("RGB", (width, height), "white").save(path)

    cmd.png.side_effect = png
    monkeypatch.setitem(sys.modules, "pymol", SimpleNamespace(cmd=cmd))

    def launch(self, job, command, env):
        folder = Path(env["CHEMSMART_MAP"])
        data = json.loads((folder / "atoms.json").read_text())
        assert Path(data["source"]).read_text().splitlines()[0].strip() == "3"
        monkeypatch.setenv("CHEMSMART_MAP", str(folder))
        script = self.pymol_templates_path / "render_population.py"
        assert " -cq " in command and script.name in command
        runpy.run_path(str(script), run_name="__main__")

    monkeypatch.setattr(PyMOLJobRunner, "_create_process", launch)
    return runner, cmd


############ PyMOL Fixtures ##################
@pytest.fixture(scope="session")
def skip_if_no_pymol():
    if shutil.which("pymol") is None:
        pytest.skip("PyMOL not installed")


@pytest.fixture()
def loaded_1_mer(visualized_1_mer_xyz_file):
    """Load ``1-mer.xyz`` into a fresh, real PyMOL session (PyMOL required)."""
    from pymol import cmd

    cmd.reinitialize()
    cmd.load(visualized_1_mer_xyz_file, "mol1mer")
    yield "mol1mer"
    cmd.delete("all")
