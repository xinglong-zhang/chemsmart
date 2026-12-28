"""
User configuration management for CHEMSMART computational chemistry software.

This module provides comprehensive user
settings management including configuration
file handling, directory structure management,
and access to user-specific settings
for computational chemistry software
(Gaussian, ORCA, xTB, CREST) and server configurations.
Manages the ~/.chemsmart user configuration directory and associated files.

Classes:
    CHEMSMARTUserSettings: Main class for user configuration management

Dependencies:
    - chemsmart.io.yaml: YAML file handling utilities

Configuration Structure:
    ~/.chemsmart/
    ├── usersettings.yaml  (including optional CCDC environment mapping)
    ├── server/
    │   └── server.yaml
    ├── gaussian/
    │   └── gaussian_project_settings.yaml
    ├── orca/
    │   └── orca_project_settings.yaml
    ├── xtb/
    │   └── xtb_project_settings.yaml
    └── crest/
        └── crest_project_settings.yaml
"""

import glob
import logging
import os
from functools import cached_property
from pathlib import Path

from chemsmart.io.yaml import YAMLFile

logger = logging.getLogger(__name__)

# ``defaults.yaml`` in one of these programs' project folders overrides the
# built-in default job settings of the projects beside it; it is not a project.
PROJECT_DEFAULTS_NAME = "defaults"
PROGRAMS_WITH_PROJECT_DEFAULTS = ("gaussian", "orca", "pyscf")


def is_project_defaults(program, project):
    """Whether ``project`` (a name or path without ``.yaml``) is the
    ``defaults.yaml`` of ``program`` (e.g. "orca") rather than a project."""
    return (
        project is not None
        and program in PROGRAMS_WITH_PROJECT_DEFAULTS
        and os.path.basename(project) == PROJECT_DEFAULTS_NAME
    )


class CHEMSMARTUserSettings:
    """
    User configuration settings manager for CHEMSMART.

    Manages user-specific configuration files, directories, and settings for
    computational chemistry software. Provides access to configuration paths,
    environment variables, and user-defined project settings.

    Attributes:
        USER_YAML_FILE (str): Name of the main user settings YAML file.
        USER_CONFIG_DIR (str | None): Default configuration directory when
            ``CHEMSMART_CONFIG_DIR`` is unset; None (the default) means
            ``.chemsmart`` in the current home directory.
        yaml (str): Full path to the user settings YAML file.
        config_dir (str): User configuration directory path.
        data (dict): Loaded YAML configuration data.
    """

    USER_YAML_FILE = "usersettings.yaml"
    USER_CONFIG_DIR = None

    @classmethod
    def resolve_config_dir(cls):
        """Return the CHEMSMART configuration directory.

        ``CHEMSMART_CONFIG_DIR`` when it is set and not empty, else
        :attr:`USER_CONFIG_DIR`, else ``.chemsmart`` in the home directory
        (looked up at call time, so a changed home is honoured). The path
        is absolute; a relative setting is taken from the current directory.
        """
        configured_dir = (
            os.environ.get("CHEMSMART_CONFIG_DIR") or cls.USER_CONFIG_DIR
        )
        if configured_dir:
            return os.path.abspath(os.path.expanduser(configured_dir))
        return str(Path.home() / ".chemsmart")

    def __init__(self):
        """
        Initialize user settings manager.

        Loads user configuration from YAML file if it exists, otherwise
        initializes with empty configuration.
        """
        self.config_dir = self.resolve_config_dir()
        self.yaml = os.path.join(self.config_dir, self.USER_YAML_FILE)
        try:
            self.data = YAMLFile(filename=self.yaml).yaml_contents_dict
        except FileNotFoundError:
            self.data = {}

    @property
    def user_server_dir(self):
        """
        Get the user server configurations directory.

        Returns:
            str: Path to the directory containing user server configurations.
        """
        return os.path.join(self.config_dir, "server")

    @property
    def user_gaussian_settings_dir(self):
        """
        Get the user Gaussian settings directory.

        Returns:
            str: Path to the directory containing Gaussian-specific settings.
        """
        return os.path.join(self.config_dir, "gaussian")

    @property
    def user_gaussian_envars(self):
        """
        Get the path to Gaussian environment variables file.

        Returns:
            str: Path to the file containing Gaussian environment variables.
        """
        return os.path.join(self.user_gaussian_settings_dir, "gaussian.envars")

    @property
    def user_gaussian_modules(self):
        """
        Get the path to Gaussian modules file.

        Returns:
            str: Path to the file containing Gaussian module loading commands.
        """
        return os.path.join(
            self.user_gaussian_settings_dir, "gaussian.modules"
        )

    @property
    def user_gaussian_script(self):
        """
        Get the path to Gaussian execution script.

        Returns:
            str: Path to the Gaussian execution script file.
        """
        return os.path.join(self.user_gaussian_settings_dir, "gaussian.sh")

    @property
    def user_orca_envars(self):
        """
        Get the path to ORCA environment variables file.

        Returns:
            str: Path to the file containing ORCA environment variables.
        """
        return os.path.join(self.user_orca_settings_dir, "orca.envars")

    @property
    def user_orca_modules(self):
        """
        Get the path to ORCA modules file.

        Returns:
            str: Path to the file containing ORCA module loading commands.
        """
        return os.path.join(self.user_orca_settings_dir, "orca.modules")

    @property
    def user_orca_script(self):
        """
        Get the path to ORCA execution script.

        Returns:
            str: Path to the ORCA execution script file.
        """
        return os.path.join(self.user_orca_settings_dir, "orca.sh")

    @property
    def user_orca_settings_dir(self):
        """
        Get the user ORCA settings directory.

        Returns:
            str: Path to the directory containing ORCA-specific settings.
        """
        return os.path.join(self.config_dir, "orca")

    @property
    def user_pyscf_settings_dir(self):
        """
        Get the user PySCF settings directory.

        Returns:
            str: Path to the directory containing PySCF-specific settings.
        """
        return os.path.join(self.config_dir, "pyscf")

    @property
    def user_xtb_settings_dir(self):
        """
        Get the user xTB settings directory.

        Returns:
            str: Path to the directory containing xTB-specific settings.
        """
        return os.path.join(self.config_dir, "xtb")

    @property
    def user_crest_settings_dir(self):
        """
        Get the user CREST settings directory.

        Returns:
            str: Path to the directory containing CREST-specific settings.
        """
        return os.path.join(self.config_dir, "crest")

    @cached_property
    def ccdc_envars(self):
        """
        Get CSD/CCDC environment variables from ``usersettings.yaml``.

        The optional top-level ``CCDC`` mapping in the main user settings
        file contains environment variables required by the licensed CSD
        Python API (``ccdc`` package), e.g., ``CSDHOME`` and
        ``CCDC_MOGUL_DATA``.

        Returns:
            dict: Mapping of CSD environment variable names to values;
                  empty dict if no ``CCDC`` section is configured.
        """
        return self.data.get("CCDC", {}) or {}

    @cached_property
    def server_yaml_files(self):
        """
        Get list of server YAML configuration files.

        Returns:
            list: List of paths to server configuration YAML files.
        """
        return glob.glob(os.path.join(self.user_server_dir, "*.yaml"))

    @cached_property
    def gaussian_project_yaml_files(self):
        """
        Get list of Gaussian project YAML configuration files.

        Returns:
            list: List of paths to Gaussian project configuration YAML files.
        """
        return glob.glob(
            os.path.join(self.user_gaussian_settings_dir, "*.yaml")
        )

    @cached_property
    def orca_project_yaml_files(self):
        """
        Get list of ORCA project YAML configuration files.

        Returns:
            list: List of paths to ORCA project configuration YAML files.
        """
        return glob.glob(os.path.join(self.user_orca_settings_dir, "*.yaml"))

    @cached_property
    def pyscf_project_yaml_files(self):
        """
        Get list of PySCF project YAML configuration files.

        Returns:
            list: List of paths to PySCF project configuration YAML files.
        """
        return glob.glob(os.path.join(self.user_pyscf_settings_dir, "*.yaml"))

    @cached_property
    def xtb_project_yaml_files(self):
        """
        Get list of xTB project YAML configuration files.

        Returns:
            list: List of paths to xTB project configuration files.
        """
        return glob.glob(os.path.join(self.user_xtb_settings_dir, "*.yaml"))

    @cached_property
    def crest_project_yaml_files(self):
        """
        Get list of CREST project YAML configuration files.

        Returns:
            list: List of paths to CREST project configuration files.
        """
        return glob.glob(os.path.join(self.user_crest_settings_dir, "*.yaml"))

    @cached_property
    def scratch(self):
        """
        Get scratch directory configuration.

        Returns:
            str or None: Path to scratch directory or None if not configured.
        """
        return self.data.get("SCRATCH", None)

    @cached_property
    def email(self):
        """
        Get user email configuration.

        Returns:
            str or None: User email address or None if not configured.
        """
        return self.data.get("EMAIL", None)

    @cached_property
    def project(self):
        """
        Get default project configuration.

        Returns:
            str or None: Default project name or None if not configured.
        """
        return self.data.get("PROJECT", None)

    @cached_property
    def all_available_servers(self):
        """
        Get list of all available server configurations.

        Returns:
            list: List of server names (without .yaml extension) available
                  in the user server directory.
        """
        return [
            os.path.basename(s).removesuffix(".yaml")
            for s in self.server_yaml_files
        ]

    @cached_property
    def all_available_gaussian_projects(self):
        """
        Get list of all available Gaussian project configurations.

        Returns:
            list: List of Gaussian project names (without .yaml extension)
                  available in the user Gaussian settings directory.
        """
        return self._project_names(
            "gaussian", self.gaussian_project_yaml_files
        )

    @cached_property
    def all_available_orca_projects(self):
        """
        Get list of all available ORCA project configurations.

        Returns:
            list: List of ORCA project names (without .yaml extension)
                  available in the user ORCA settings directory.
        """
        return self._project_names("orca", self.orca_project_yaml_files)

    @cached_property
    def all_available_pyscf_projects(self):
        """
        Get list of all available PySCF project configurations.

        Returns:
            list: List of PySCF project names (without .yaml extension)
                  available in the user PySCF settings directory.
        """
        return self._project_names("pyscf", self.pyscf_project_yaml_files)

    @cached_property
    def all_available_xtb_projects(self):
        """
        Get list of all available xTB project configurations.

        Returns:
            list: List of xTB project names (without .yaml extension)
                  available in the user xTB settings directory.
        """
        return self._project_names("xtb", self.xtb_project_yaml_files)

    @staticmethod
    def _project_names(program, yaml_files):
        """Return the project names of ``yaml_files``, leaving out the
        ``defaults.yaml`` of ``program``."""
        names = [os.path.basename(f).removesuffix(".yaml") for f in yaml_files]
        return [n for n in names if not is_project_defaults(program, n)]

    def project_settings_dir(self, program):
        """Return the user's project folder of ``program`` (e.g. "orca"),
        as given by its ``user_<program>_settings_dir`` property."""
        return getattr(self, f"user_{program}_settings_dir")

    def available_projects(self, program):
        """Return the user's project names of ``program`` (e.g. "orca"),
        as given by its ``all_available_<program>_projects`` property."""
        return getattr(self, f"all_available_{program}_projects")

    @cached_property
    def all_available_crest_projects(self):
        """
        Get list of all available CREST project configurations.

        Returns:
            list: List of CREST project names (without .yaml extension)
                  available in the user CREST settings directory.
        """
        return self._project_names("crest", self.crest_project_yaml_files)
