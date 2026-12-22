import logging
import os

import yaml

from chemsmart.jobs.xtb.settings import XTBJobSettings
from chemsmart.settings.settings import ProjectSettings

logger = logging.getLogger(__name__)


class XTBProjectSettings(ProjectSettings):
    """Base xTB project settings."""

    PROGRAM = "xtb"
    PROGRAM_NAME = "xTB"

    PROJECT_NAME = "general"
    gfn_version = "gfn2"

    @classmethod
    def _project_settings_manager(cls, filename):
        """Return the manager that loads one xtb project YAML."""
        return XTBProjectSettingsManager(filename=filename)

    def main_settings(self):
        settings = XTBJobSettings.default()
        settings.gfn_version = self.gfn_version
        return settings

    def sp_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "sp"
        settings.freq = False
        return settings

    def opt_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "opt"
        settings.freq = True
        return settings

    def hess_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "hess"
        settings.freq = True
        return settings


class YamlXTBProjectSettings(XTBProjectSettings):
    """YAML-backed xTB project settings."""

    PROJECT_NAME = "yaml"

    def __init__(self, sp_settings, opt_settings, hess_settings):
        self._sp_settings = sp_settings
        self._opt_settings = opt_settings
        self._hess_settings = hess_settings

    def sp_settings(self):
        return self._sp_settings.copy()

    def opt_settings(self):
        return self._opt_settings.copy()

    def hess_settings(self):
        return self._hess_settings.copy()

    @classmethod
    def from_yaml(cls, filename):
        return YamlXTBProjectSettingsBuilder(filename=filename).build()


class YamlXTBProjectSettingsBuilder:
    def __init__(self, filename):
        self.filename = os.path.abspath(filename)

    def build(self):
        project_settings = YamlXTBProjectSettings(
            sp_settings=self._settings_for_job("sp"),
            opt_settings=self._settings_for_job("opt"),
            hess_settings=self._settings_for_job("hess"),
        )
        project_settings.PROJECT_NAME = self._parse_project_name()
        return project_settings

    def _read_config(self):
        with open(self.filename, encoding="utf-8") as handle:
            return yaml.safe_load(handle) or {}

    def _settings_for_job(self, jobtype):
        defaults = {
            "sp": XTBProjectSettings().sp_settings(),
            "opt": XTBProjectSettings().opt_settings(),
            "hess": XTBProjectSettings().hess_settings(),
        }
        if jobtype not in defaults:
            raise ValueError(f"Unsupported xTB job type: {jobtype}")
        config = dict(self._read_config().get(jobtype) or {})
        return defaults[jobtype].merge(config, merge_all=True)

    def _parse_project_name(self):
        return os.path.basename(self.filename).removesuffix(".yaml")


class XTBProjectSettingsManager:
    """Manages xTB project settings from YAML files."""

    def __init__(self, filename):
        if filename is None:
            raise ValueError("filename is not specified")
        self.filename = os.path.abspath(filename)

    def create(self):
        return YamlXTBProjectSettings.from_yaml(self.filename)
