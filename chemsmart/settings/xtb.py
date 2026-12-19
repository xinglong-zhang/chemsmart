import logging
import os

import yaml

from chemsmart.jobs.xtb.settings import XTBJobSettings
from chemsmart.settings.user import CHEMSMARTUserSettings
from chemsmart.utils.mixins import RegistryMixin

user_settings = CHEMSMARTUserSettings()
logger = logging.getLogger(__name__)


class XTBProjectSettings(RegistryMixin):
    """Base xTB project settings."""

    PROJECT_NAME = "general"
    gfn_version = "gfn2"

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

    @classmethod
    def from_project(cls, project):
        # Match Gaussian/ORCA precedence: user projects override packaged
        # templates, and missing names fail with a discoverable config path.
        user_project_settings = cls._from_user_project_name(project)
        if user_project_settings is not None:
            return user_project_settings

        packaged_project_settings = cls._from_packaged_project_name(project)
        if packaged_project_settings is not None:
            return packaged_project_settings

        templates_path = os.path.join(os.path.dirname(__file__), "templates")
        raise FileNotFoundError(
            f"No xTB project settings implemented for {project}.\n\n"
            f"Place new xTB project settings .yaml file in "
            f"{user_settings.user_xtb_settings_dir}.\n\n"
            f"Templates for such settings.yaml files are available at "
            f"{templates_path}\n\n "
            f"Currently available projects: "
            f"{user_settings.all_available_xtb_projects}"
        )

    @classmethod
    def _from_projects_manager(cls, manager):
        try:
            return manager.create()
        except FileNotFoundError:
            return None

    @classmethod
    def _from_user_project_name(cls, project_name):
        if project_name is None:
            return None
        project_name_yaml_path = os.path.join(
            CHEMSMARTUserSettings().user_xtb_settings_dir,
            f"{project_name}.yaml",
        )
        manager = XTBProjectSettingsManager(filename=project_name_yaml_path)
        return cls._from_projects_manager(manager)

    @classmethod
    def _from_packaged_project_name(cls, project_name):
        if project_name is None:
            return None
        current_file_dir = os.path.dirname(os.path.abspath(__file__))
        project_name_yaml_path = os.path.join(
            current_file_dir,
            "templates",
            ".chemsmart",
            "xtb",
            f"{project_name}.yaml",
        )
        manager = XTBProjectSettingsManager(filename=project_name_yaml_path)
        return cls._from_projects_manager(manager)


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
