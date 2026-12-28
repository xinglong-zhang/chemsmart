"""Shared paths and server/user-config fixtures."""

import os
import shutil
import sys
from pathlib import Path
from unittest.mock import MagicMock

import pytest


@pytest.fixture()
def test_data_directory():
    """Absolute path to ``tests/data``."""
    tests_directory = os.path.dirname(
        os.path.dirname(os.path.abspath(__file__))
    )
    return os.path.join(tests_directory, "data")


@pytest.fixture(scope="session")
def test_config_dir(tmp_path_factory):
    """A CHEMSMART config folder with only the packaged server files, so that
    ``Server.current()`` finds ``local`` as after ``chemsmart config``."""
    from chemsmart.settings.settings import PACKAGED_CONFIG_DIR

    config_dir = tmp_path_factory.mktemp("chemsmart_config")
    shutil.copytree(
        os.path.join(PACKAGED_CONFIG_DIR, "server"), config_dir / "server"
    )
    return config_dir


@pytest.fixture(autouse=True)
def no_personal_server_settings(monkeypatch, test_config_dir):
    """Keep the developer's servers and ``usersettings.yaml`` out of tests.

    These modules read ``~/.chemsmart`` into a ``user_settings`` object when
    they are imported. Its contents are replaced, rather than the object, as
    some tests import it and patch its ``data``.
    """
    from chemsmart.jobs import runner
    from chemsmart.settings import executable, server, submitters
    from chemsmart.settings.user import CHEMSMARTUserSettings

    with monkeypatch.context() as context:
        context.setenv("CHEMSMART_CONFIG_DIR", str(test_config_dir))
        for module in (runner, executable, server, submitters):
            settings = CHEMSMARTUserSettings()
            monkeypatch.setattr(
                module.user_settings, "__dict__", vars(settings)
            )


@pytest.fixture(autouse=True)
def find_test_projects_by_name(monkeypatch, test_data_directory):
    """Let tests name the projects in ``tests/data/*/project_yaml``, e.g.
    ``-p gas_solv``, and never read the developer's own projects.

    A project name is looked up in the project folder the test itself sets
    up, if any, then in ``tests/data``, then among the packaged templates.
    The folder configured outside the test (under ``~/.chemsmart``) is
    skipped, so personal projects cannot change a test's result.
    """
    from chemsmart.settings.settings import ProjectSettings
    from chemsmart.settings.user import CHEMSMARTUserSettings

    folders = {
        "crest": "CRESTTests",
        "gaussian": "GaussianTests",
        "orca": "ORCATests",
        "pyscf": "PySCFTests",
    }
    personal_settings = CHEMSMARTUserSettings()
    personal_folders = {
        program: personal_settings.project_settings_dir(program)
        for program in (*folders, "xtb")
    }
    find_user_project = ProjectSettings._from_user_project_name.__func__

    def find_project(cls, project_name):
        settings = None
        user_folder = CHEMSMARTUserSettings().project_settings_dir(cls.PROGRAM)
        if user_folder != personal_folders[cls.PROGRAM]:
            settings = find_user_project(cls, project_name)
        if settings is None and cls.PROGRAM in folders:
            settings = cls._from_project_folder(
                os.path.join(
                    test_data_directory, folders[cls.PROGRAM], "project_yaml"
                ),
                project_name,
            )
        return settings

    monkeypatch.setattr(
        ProjectSettings, "_from_user_project_name", classmethod(find_project)
    )


@pytest.fixture()
def utils_test_directory(test_data_directory):
    return os.path.join(test_data_directory, "YAMLTests")


@pytest.fixture()
def server_yaml_file(utils_test_directory):
    return os.path.join(utils_test_directory, "server.yaml")


@pytest.fixture()
def gaussian_project_config_dir(tmp_path):
    """Minimal Gaussian project config under a temporary CHEMSMART config root."""
    config_root = tmp_path / "chemsmart_cfg"
    gaussian_cfg = config_root / "gaussian"
    gaussian_cfg.mkdir(parents=True)
    (gaussian_cfg / "test.yaml").write_text(
        "gas:\n  functional: B3LYP\n  basis: def2-SVP\n"
        "solv:\n  functional: B3LYP\n  basis: def2-SVP\n"
        "  solvent_model: smd\n  solvent_id: water\n",
        encoding="utf-8",
    )
    return config_root


_LEGACY_SERVER_YAML = """\
SERVER:
    SCHEDULER: PBS
    QUEUE_NAME: normal
    NUM_HOURS: 24
    MEM_GB: 375
    NUM_CORES: 64
    NUM_GPUS: 0
    NUM_THREADS: 64
    SUBMIT_COMMAND: qsub
    SCRATCH_DIR: null
    USE_HOSTS: false
GAUSSIAN:
    EXEFOLDER: ~/programs/g16
    LOCAL_RUN: True
ORCA:
    EXEFOLDER: ~/programs/orca_6_0_0
    LOCAL_RUN: False
"""


@pytest.fixture()
def legacy_server_yaml(tmp_path):
    """Path to a temporary server YAML that has no XTB or CREST block.

    Simulates a server configuration written before xTB support was added to
    CHEMSMART, so that tests can verify the graceful fallback behaviour.
    """
    yaml_path = tmp_path / "legacy_server.yaml"
    yaml_path.write_text(_LEGACY_SERVER_YAML, encoding="utf-8")
    return str(yaml_path)


@pytest.fixture()
def no_default_server(mocker):
    """Fail a test that detects a server instead of using the one it named."""
    from chemsmart.settings.server import Server

    return mocker.patch.object(
        Server, "current", side_effect=AssertionError("Detected a server")
    )


@pytest.fixture()
def chemsmart_templates_config(mocker):
    """
    Point USER_CONFIG_DIR to the local templates directory.
    This avoids creating a mock directory
    and instead uses the provided templates.
    """
    from chemsmart.settings.settings import PACKAGED_CONFIG_DIR

    template_dir = Path(PACKAGED_CONFIG_DIR)

    if not template_dir.exists():
        raise FileNotFoundError(
            f"Template directory not found: {template_dir}"
        )

    # Patch the Class attribute
    mocker.patch(
        "chemsmart.settings.user.CHEMSMARTUserSettings.USER_CONFIG_DIR",
        str(template_dir),
    )

    # Patch the global instance in runner.py
    from chemsmart.settings.user import CHEMSMARTUserSettings

    new_settings = CHEMSMARTUserSettings()
    mocker.patch("chemsmart.jobs.runner.user_settings", new_settings)
    # Patch other module-level user_settings singletons used by the CLI path
    mocker.patch("chemsmart.settings.server.user_settings", new_settings)
    mocker.patch("chemsmart.settings.executable.user_settings", new_settings)

    return template_dir


@pytest.fixture()
def make_ccdc_folder(tmp_path):
    """
    Factory for a fake CCDC installation folder under ``tmp_path``.

    ``make_ccdc_folder(name="CCDC", data=True)`` creates
    ``<tmp_path>/<name>/ccdc-software`` and, if ``data``, the sibling
    ``ccdc-data``, and returns the installation folder.
    """

    def make(name="CCDC", data=True):
        root = tmp_path / name
        (root / "ccdc-software").mkdir(parents=True)
        if data:
            (root / "ccdc-data").mkdir()
        return root

    return make


@pytest.fixture()
def no_config_dir_override(monkeypatch):
    """Ignore any ``CHEMSMART_CONFIG_DIR`` from the environment, so that a
    test isolating ``~/.chemsmart`` by patching ``Path.home`` really uses
    its temporary home."""
    monkeypatch.delenv("CHEMSMART_CONFIG_DIR", raising=False)


@pytest.fixture()
def windows_registry(monkeypatch):
    """Simulated Windows user environment: ``{name: (value, type)}``."""
    variables = {}

    def query(key, name):
        if name not in variables:
            raise FileNotFoundError(name)
        return variables[name]

    def store(key, name, reserved, value_type, value):
        variables[name] = (value, value_type)

    winreg = MagicMock(
        KEY_READ=1,
        KEY_WRITE=2,
        REG_SZ="REG_SZ",
        REG_EXPAND_SZ="REG_EXPAND_SZ",
        QueryValueEx=query,
        SetValueEx=store,
    )
    monkeypatch.setitem(sys.modules, "winreg", winreg)
    monkeypatch.setitem(sys.modules, "ctypes", MagicMock())
    return variables
