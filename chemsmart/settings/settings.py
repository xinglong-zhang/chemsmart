"""Shared project-settings lookup for every program CHEMSMART runs.

A project is a YAML file named ``<project>.yaml``. :meth:`ProjectSettings.
from_project` looks for it in the user's ``~/.chemsmart/<program>/`` folder
first, then among the packaged templates in
``chemsmart/settings/templates/.chemsmart/<program>/``. Each program's
settings class (Gaussian, ORCA, PySCF, xTB, CREST, ...) inherits this
lookup and declares only which program it is and how one YAML file is
loaded.
"""

import copy
import logging
import os
from functools import cached_property

from chemsmart.settings.user import (
    CHEMSMARTUserSettings,
    is_project_defaults,
)
from chemsmart.utils.mixins import RegistryMixin

logger = logging.getLogger(__name__)

# The packaged ``.chemsmart`` templates: ``chemsmart config`` copies them to
# ``~/.chemsmart`` and project lookup falls back to their ``<program>/``
# folders.
PACKAGED_TEMPLATES_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "templates"
)
PACKAGED_CONFIG_DIR = os.path.join(PACKAGED_TEMPLATES_DIR, ".chemsmart")


class ProjectSettings(RegistryMixin):
    """Base class of the program project settings.

    Subclasses set:

    - ``PROGRAM``: the program's folder name under ``.chemsmart``, e.g.
      ``"gaussian"``; also selects ``CHEMSMARTUserSettings.user_<PROGRAM>_
      settings_dir``.
    - ``PROGRAM_NAME``: the program's name in messages, e.g. ``"Gaussian"``.
    - ``MANAGER_CLASS``: the program's :class:`ProjectSettingsManager`, which
      loads one project YAML file. It is set below the manager's definition,
      since the manager refers back to the settings class.
    """

    PROGRAM = None
    PROGRAM_NAME = None
    MANAGER_CLASS = None

    @classmethod
    def from_project(cls, project):
        """Return the settings of the named project.

        Looks in the user's project folder, then in the packaged project
        templates.

        Args:
            project (str): Project name, i.e. the YAML file name without
                ``.yaml``.

        Raises:
            FileNotFoundError: If neither folder has the project; the
                message lists where to put one and the projects available.
            ValueError: If ``project`` names the program's ``defaults.yaml``,
                which is not a project.
        """
        if is_project_defaults(cls.PROGRAM, project):
            raise ValueError(
                f"'{project}' is not a {cls.PROGRAM_NAME} project: "
                "defaults.yaml holds the default job settings of the "
                "projects beside it. Choose another project."
            )
        settings = cls._from_user_project_name(project)
        if settings is None:
            settings = cls._from_packaged_project_name(project)
        if settings is not None:
            return settings

        user_settings = CHEMSMARTUserSettings()
        raise FileNotFoundError(
            f"No {cls.PROGRAM_NAME} project settings implemented for "
            f"{project}.\n\n"
            f"Place new {cls.PROGRAM_NAME} project settings .yaml file in "
            f"{user_settings.project_settings_dir(cls.PROGRAM)}.\n\n"
            f"Templates for such settings.yaml files are available at "
            f"{cls.packaged_projects_dir()}\n\n "
            f"Currently available projects: "
            f"{user_settings.available_projects(cls.PROGRAM)}"
        )

    @classmethod
    def packaged_projects_dir(cls):
        """Folder of this program's packaged project templates."""
        return os.path.join(PACKAGED_CONFIG_DIR, cls.PROGRAM)

    @classmethod
    def _project_settings_manager(cls, filename):
        """Return the manager that loads the project YAML ``filename``."""
        if cls.MANAGER_CLASS is None:
            raise NotImplementedError(f"{cls.__name__} sets no MANAGER_CLASS")
        return cls.MANAGER_CLASS(filename=filename)

    @classmethod
    def _from_projects_manager(cls, manager):
        """Load a project through ``manager``; None if its file is missing."""
        try:
            return manager.create()
        except FileNotFoundError:
            return None

    @classmethod
    def _from_project_folder(cls, folder, project_name):
        """Load ``<folder>/<project_name>.yaml``; None if absent."""
        if project_name is None:
            return None
        manager = cls._project_settings_manager(
            os.path.join(folder, f"{project_name}.yaml")
        )
        return cls._from_projects_manager(manager)

    @classmethod
    def _from_user_project_name(cls, project_name):
        """Load the project from the user's ``.chemsmart/<program>/``."""
        return cls._from_project_folder(
            CHEMSMARTUserSettings().project_settings_dir(cls.PROGRAM),
            project_name,
        )

    @classmethod
    def _from_packaged_project_name(cls, project_name):
        """Load the project from the packaged project templates."""
        return cls._from_project_folder(
            cls.packaged_projects_dir(), project_name
        )


class MolecularProjectSettingsBuilder:
    """Base of the builders that read ``opt``/``sp`` project YAMLs.

    The YAML is read once per builder, however many jobs are built from it.
    """

    def __init__(self, filename):
        self.filename = filename

    @cached_property
    def _config(self):
        """Settings of every jobtype in the project YAML."""
        return self._read_config()

    def _read_config(self):
        """Read the project YAML into one settings dict per jobtype."""
        raise NotImplementedError(
            f"{type(self).__name__} defines no _read_config"
        )

    def _config_for_job(self, jobtype):
        """Return the jobtype's own copy of its settings, or ``None``."""
        return copy.deepcopy(self._config.get(jobtype))


class ProjectSettingsManager:
    """Base class of the managers that load one project YAML file.

    Subclasses set ``YAML_SETTINGS_CLASS`` to the program's YAML-backed
    project settings class (e.g. ``YamlGaussianProjectSettings``), whose
    ``from_yaml`` builds the settings.

    Attributes:
        filename (str): Absolute path to the project YAML file.
    """

    YAML_SETTINGS_CLASS = None

    def __init__(self, filename):
        """
        Args:
            filename (str): Path to the project YAML file.

        Raises:
            ValueError: If ``filename`` is None.
        """
        if filename is None:
            raise ValueError("filename is not specified")
        self.filename = os.path.abspath(filename)

    def create(self):
        """Load the project settings from :attr:`filename`.

        Raises:
            FileNotFoundError: If the YAML file does not exist.
            NotImplementedError: If the subclass sets no
                ``YAML_SETTINGS_CLASS``.
        """
        if self.YAML_SETTINGS_CLASS is None:
            raise NotImplementedError(
                f"{type(self).__name__} sets no YAML_SETTINGS_CLASS"
            )
        return self.YAML_SETTINGS_CLASS.from_yaml(self.filename)
