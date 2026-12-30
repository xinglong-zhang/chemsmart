"""Iterate job fixtures."""

import shutil
from pathlib import Path

import pytest


# Iterate Fixtures
@pytest.fixture()
def iterate_test_directory(test_data_directory):
    """Returns the absolute Path to tests/data/IterateTests."""
    return Path(test_data_directory) / "IterateTests"


@pytest.fixture()
def iterate_input_directory(iterate_test_directory):
    """Returns the absolute Path to tests/data/IterateTests/input."""
    return iterate_test_directory / "input"


@pytest.fixture()
def iterate_expected_output_directory(iterate_test_directory):
    """Returns the absolute Path to tests/data/IterateTests/expected_output."""
    return iterate_test_directory / "expected_output"


@pytest.fixture()
def iterate_configs_directory(iterate_test_directory):
    """Returns the absolute Path to tests/data/IterateTests/configs."""
    return iterate_test_directory / "configs"


@pytest.fixture()
def iterate_template_golden(iterate_configs_directory):
    """Returns the absolute Path to iterate_template.yaml."""
    return iterate_configs_directory / "iterate_template.yaml"


@pytest.fixture()
def iterate_submission_folder(
    tmp_path, monkeypatch, iterate_input_directory, iterate_configs_directory
):
    """Work in a folder holding a self-contained YAML config and inputs."""
    shutil.copytree(iterate_input_directory, tmp_path, dirs_exist_ok=True)
    source_config = iterate_configs_directory / "single_generation.yaml"
    config_text = source_config.read_text(encoding="utf-8").replace(
        "../input/", ""
    )
    (tmp_path / "config.yaml").write_text(config_text, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    return tmp_path
