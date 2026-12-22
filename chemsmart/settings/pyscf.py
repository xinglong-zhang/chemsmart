"""PySCF project settings.

A PySCF project YAML uses the same ``gas:`` / ``solv:`` shape as Gaussian and
ORCA, because PySCF's functional, basis and phase genuinely vary per job --
which is the reason that split exists. ``gas:`` feeds ``opt``, ``hess``,
``ts`` and ``irc``; ``solv:`` feeds ``sp``. That is the standard workflow:
optimise and take frequencies at one level, refine the single point in
solvent.

Unlike Gaussian and ORCA, PySCF passes its own jobtype lists to
``read_molecular_job_yaml`` so that exactly five configs are produced rather
than the fifteen the shared default emits.
"""

import hashlib
import logging
import os

import yaml

from chemsmart.jobs.pyscf.settings import PySCFJobSettings
from chemsmart.settings.settings import ProjectSettings

logger = logging.getLogger(__name__)

#: Jobtypes fed by the ``gas:`` section of a PySCF project YAML.
PYSCF_GAS_PHASE_JOBS = ["opt", "hess", "ts", "irc"]

#: Jobtypes fed by the ``solv:`` section.
PYSCF_SP_JOBS = ["sp"]

#: Every jobtype a PySCF project YAML produces.
PYSCF_JOBTYPES = PYSCF_GAS_PHASE_JOBS + PYSCF_SP_JOBS

#: Top-level sections a PySCF project YAML may contain. The shared reader
#: ignores any other section, so a ``td:`` block or a misspelt ``gass:``
#: would silently configure nothing.
PYSCF_PROJECT_SECTIONS = ("gas", "solv")


class PySCFProjectSettings(ProjectSettings):
    """Base PySCF project settings.

    PySCF has no defensible default functional or basis -- unlike xTB, whose
    GFN2 default is a complete method -- so a project YAML is required. The
    base class exists to define the interface and to fail with a discoverable
    message when a named project is missing.
    """

    PROGRAM = "pyscf"
    PROGRAM_NAME = "PySCF"

    PROJECT_NAME = "general"
    functional = None
    basis = None

    @classmethod
    def _project_settings_manager(cls, filename):
        """Return the manager that loads one pyscf project YAML."""
        return PySCFProjectSettingsManager(filename=filename)

    def main_settings(self):
        """Return the base settings all jobtypes derive from."""
        settings = PySCFJobSettings.default()
        settings.functional = self.functional
        settings.basis = self.basis
        return settings

    def sp_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "sp"
        return settings

    def opt_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "opt"
        return settings

    def hess_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "hess"
        return settings

    def ts_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "ts"
        return settings

    def irc_settings(self):
        settings = self.main_settings().copy()
        settings.jobtype = "irc"
        return settings


class YamlPySCFProjectSettings(PySCFProjectSettings):
    """PySCF project settings backed by a project YAML."""

    PROJECT_NAME = "yaml"

    def __init__(
        self,
        sp_settings,
        opt_settings,
        hess_settings,
        ts_settings,
        irc_settings,
    ):
        self._sp_settings = sp_settings
        self._opt_settings = opt_settings
        self._hess_settings = hess_settings
        self._ts_settings = ts_settings
        self._irc_settings = irc_settings

    def sp_settings(self):
        return self._sp_settings.copy()

    def opt_settings(self):
        return self._opt_settings.copy()

    def hess_settings(self):
        return self._hess_settings.copy()

    def ts_settings(self):
        return self._ts_settings.copy()

    def irc_settings(self):
        return self._irc_settings.copy()

    @classmethod
    def from_yaml(cls, filename):
        return YamlPySCFProjectSettingsBuilder(filename=filename).build()


class YamlPySCFProjectSettingsBuilder:
    """Build :class:`YamlPySCFProjectSettings` from a project YAML."""

    def __init__(self, filename):
        self.filename = filename

    def build(self):
        self._check_sections()
        project_settings = YamlPySCFProjectSettings(
            sp_settings=self._project_settings_for_job("sp"),
            opt_settings=self._project_settings_for_job("opt"),
            hess_settings=self._project_settings_for_job("hess"),
            ts_settings=self._project_settings_for_job("ts"),
            irc_settings=self._project_settings_for_job("irc"),
        )
        project_settings.PROJECT_NAME = self._parse_project_name()
        return project_settings

    def _check_sections(self):
        """Raise if the project YAML has a section PySCF would not read."""
        with open(self.filename, encoding="utf-8") as handle:
            project = yaml.safe_load(handle) or {}
        unknown = sorted(set(project) - set(PYSCF_PROJECT_SECTIONS))
        if unknown:
            raise ValueError(
                f"PySCF project {self.filename} has sections that no PySCF "
                f"job reads: {', '.join(unknown)}. A PySCF project has only "
                f"{' and '.join(PYSCF_PROJECT_SECTIONS)}: 'gas' configures "
                "opt, hess, ts and irc, 'solv' configures sp."
            )

    def _read_config(self):
        from chemsmart.jobs.settings import read_molecular_job_yaml

        return read_molecular_job_yaml(
            self.filename,
            program="pyscf",
            gas_phase_jobs=PYSCF_GAS_PHASE_JOBS,
            sp_jobs=PYSCF_SP_JOBS,
        )

    def _project_settings_for_job(self, jobtype):
        config = self._read_config()
        jobtype_config = config.get(jobtype)
        if jobtype_config is None:
            raise RuntimeError(
                f"PySCF settings for job {jobtype} cannot be found!\n"
                f"Available PySCF jobs with settings are: "
                f"{list(config.keys())}"
            )
        settings = PySCFJobSettings.from_dict(jobtype_config)
        settings.project_yaml_digest = self._project_yaml_digest()
        return settings

    def _project_yaml_digest(self):
        """Return the SHA-256 identity of the resolved project artifact."""
        digest = hashlib.sha256()
        with open(self.filename, "rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()

    def _parse_project_name(self):
        return os.path.basename(self.filename).split(".")[0]


class PySCFProjectSettingsManager:
    """Load PySCF project settings from a YAML file."""

    def __init__(self, filename):
        if filename is None:
            raise ValueError("filename is not specified")
        self.filename = os.path.abspath(filename)

    def create(self):
        return YamlPySCFProjectSettings.from_yaml(self.filename)
