"""Iterate job fixtures."""

import os
import shutil

import pytest


# Iterate Fixtures
@pytest.fixture()
def iterate_test_directory(test_data_directory):
    """Returns the absolute path to tests/data/IterateTests."""
    return os.path.join(test_data_directory, "IterateTests")


@pytest.fixture()
def iterate_input_directory(iterate_test_directory):
    """Returns the absolute path to tests/data/IterateTests/input."""
    return os.path.join(iterate_test_directory, "input")


@pytest.fixture()
def iterate_expected_output_directory(iterate_test_directory):
    """Returns the absolute path to tests/data/IterateTests/expected_output."""
    return os.path.join(iterate_test_directory, "expected_output")


@pytest.fixture()
def iterate_configs_directory(iterate_test_directory):
    """Returns the absolute path to tests/data/IterateTests/configs."""
    return os.path.join(iterate_test_directory, "configs")


@pytest.fixture()
def iterate_submission_folder(
    tmp_path, monkeypatch, iterate_input_directory, iterate_configs_directory
):
    """Work in a folder holding a self-contained YAML config and inputs."""
    shutil.copytree(iterate_input_directory, tmp_path, dirs_exist_ok=True)
    source_config = os.path.join(
        iterate_configs_directory, "single_generation.yaml"
    )
    with open(source_config, encoding="utf-8") as handle:
        config_text = handle.read().replace("../input/", "")
    (tmp_path / "config.yaml").write_text(config_text, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    return tmp_path
