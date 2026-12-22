import logging
import os

import yaml

from chemsmart.jobs.crest.settings import CRESTJobSettings
from chemsmart.settings.settings import ProjectSettings

logger = logging.getLogger(__name__)


class CRESTProjectSettings(ProjectSettings):
    """Base CREST project settings."""

    PROGRAM = "crest"
    PROGRAM_NAME = "CREST"

    PROJECT_NAME = "general"
    gfn_version = "gfn2"

    @classmethod
    def _project_settings_manager(cls, filename):
        """Return the manager that loads one crest project YAML."""
        return CRESTProjectSettingsManager(filename=filename)

    def main_settings(self):
        settings = CRESTJobSettings.default()
        settings.gfn_version = self.gfn_version
        return settings

    def conformer_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "conformers"
        return settings


class YamlCRESTProjectSettings(CRESTProjectSettings):
    """YAML-backed CREST project settings."""

    PROJECT_NAME = "yaml"

    def __init__(self, conformer_settings):
        self._conformer_settings = conformer_settings

    def conformer_settings(self):
        return self._conformer_settings.copy()

    @classmethod
    def from_yaml(cls, filename):
        return YamlCRESTProjectSettingsBuilder(filename=filename).build()


class YamlCRESTProjectSettingsBuilder:
    def __init__(self, filename):
        self.filename = os.path.abspath(filename)

    def build(self):
        project_settings = YamlCRESTProjectSettings(
            conformer_settings=self._settings_for_job("conformers"),
        )
        project_settings.PROJECT_NAME = self._parse_project_name()
        return project_settings

    def _read_config(self):
        with open(self.filename, encoding="utf-8") as handle:
            return yaml.safe_load(handle) or {}

    def _settings_for_job(self, jobtype):
        config = self._read_config().get(jobtype, {})
        if not config:
            logger.warning(
                f"No CREST configuration found for {jobtype} in "
                f"{self.filename}. Using defaults."
            )
        config = dict(config)
        config.setdefault("jobtype", jobtype)
        return CRESTJobSettings.from_dict(config)

    def _parse_project_name(self):
        return os.path.basename(self.filename).removesuffix(".yaml")


class CRESTProjectSettingsManager:
    """Manages CREST project settings from YAML files."""

    def __init__(self, filename):
        if filename is None:
            raise ValueError("filename is not specified")
        self.filename = os.path.abspath(filename)

    def create(self):
        return YamlCRESTProjectSettings.from_yaml(self.filename)
