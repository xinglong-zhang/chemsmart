"""Shared pytest configuration.

Fixtures are defined in ``tests/fixtures/<area>.py`` and registered here
via ``pytest_plugins``, so every test can request them by name without
importing. Plain stub classes and helper functions live in
``tests/helpers.py`` and are imported directly.
"""

import pytest

pytest_plugins = [
    "tests.fixtures.io",
    "tests.fixtures.thermochemistry",
    "tests.fixtures.cli",
    "tests.fixtures.gaussian",
    "tests.fixtures.orca",
    "tests.fixtures.common",
    "tests.fixtures.xtb",
    "tests.fixtures.crest",
    "tests.fixtures.structures",
    "tests.fixtures.jobrunners",
    "tests.fixtures.molecules",
    "tests.fixtures.grouper",
    "tests.fixtures.mixins",
    "tests.fixtures.logs",
    "tests.fixtures.iterate",
    "tests.fixtures.database",
    "tests.fixtures.jobs",
    "tests.fixtures.pymol",
    "tests.fixtures.pka",
    "tests.fixtures.pyscf",
]


@pytest.fixture
def make_cli_ctx_obj():
    from tests.helpers import make_cli_ctx_obj as helper

    return helper


@pytest.fixture
def run_gaussian_and_capture_settings():
    from tests.helpers import run_gaussian_and_capture_settings as helper

    return helper


@pytest.fixture
def run_thermochemistry_and_capture_settings():
    from tests.helpers import (
        run_thermochemistry_and_capture_settings as helper,
    )

    return helper


@pytest.fixture
def run_orca_and_capture_settings():
    from tests.helpers import run_orca_and_capture_settings as helper

    return helper
