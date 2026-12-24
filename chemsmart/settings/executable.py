import logging
import os.path
import platform
import sys
from typing import Optional

from chemsmart.io.yaml import YAMLFile
from chemsmart.settings.user import CHEMSMARTUserSettings
from chemsmart.utils.mixins import RegistryMixin
from chemsmart.utils.utils import strip_out_comments

user_settings = CHEMSMARTUserSettings()

logger = logging.getLogger(__name__)


class Executable(RegistryMixin):
    """
    Abstract base class for obtaining program
    executable paths and configurations.

    This class provides a framework for managing executable configurations for
    different computational chemistry programs. It reads configuration from
    server YAML files and handles environment
    setup including conda environments,
    modules, scripts, and environment variables.
    """

    PROGRAM: Optional[str] = None
    # Whether a server YAML program block must name an executable folder.
    REQUIRES_EXEFOLDER = True

    def __init__(
        self,
        executable_folder=None,
        local_run=False,
        conda_env=None,
        modules=None,
        scripts=None,
        envars=None,
    ):
        """
        Initialize the Executable instance.

        Args:
            executable_folder (str, optional): Path to executable directory.
            local_run (bool): Whether to run locally. Defaults to False.
            conda_env (str, optional): Conda environment configuration.
            modules (str, optional): Module loading commands.
            scripts (str, optional): Additional script commands.
            envars (str, optional): Environment variable export commands.
        """
        self.executable_folder = executable_folder
        self.local_run = local_run
        self.conda_env = conda_env
        self.modules = modules
        self.scripts = scripts
        self.envars = envars

    @classmethod
    def from_servername(cls, servername):
        """
        Create an Executable instance from server configuration file.

        Reads configuration from a YAML file in the user's server directory
        and creates an instance with the appropriate settings for the specified
        computational chemistry program.

        Args:
            servername (str): Name of the server configuration file (with or
                            without .yaml extension).

        Returns:
            Executable: An instance configured with server-specific settings.
        """
        # Ensure .yaml extension is present
        if servername.endswith(".yaml"):
            server_yaml = servername
        else:
            server_yaml = f"{servername}.yaml"
        # Load server configuration from YAML file
        server_yaml_file = os.path.join(
            user_settings.user_server_dir, server_yaml
        )
        server_yaml = YAMLFile(filename=server_yaml_file)

        # Extract configuration for the specific program.
        # If the program block is missing, raise so the user can update their
        # server YAML from the current template.
        program_cfg = server_yaml.yaml_contents_dict.get(cls.PROGRAM)
        if program_cfg is None:
            raise ValueError(
                f"No '{cls.PROGRAM}' section found in {server_yaml_file}.\n "
                "Consider updating your server YAML with the latest template. "
                "Run `chemsmart update server` to update your server YAML, "
                "or uncomment the section if it is commented out."
            )

        executable_folder_raw = (
            program_cfg["EXEFOLDER"]
            if cls.REQUIRES_EXEFOLDER
            else program_cfg.get("EXEFOLDER")
        )
        executable_folder = (
            os.path.expanduser(executable_folder_raw)
            if executable_folder_raw
            else None
        )
        local_run = program_cfg.get("LOCAL_RUN", False)
        conda_env = program_cfg.get("CONDA_ENV", None)
        modules = program_cfg.get("MODULES", None)
        scripts = program_cfg.get("SCRIPTS", None)
        envars = program_cfg.get("ENVARS", None)

        # Strip comments from configuration strings
        if conda_env is not None:
            conda_env = strip_out_comments(conda_env)
        if modules is not None:
            modules = strip_out_comments(modules)
        if scripts is not None:
            scripts = strip_out_comments(scripts)
        if envars is not None:
            envars = strip_out_comments(envars)
        return cls(
            executable_folder=executable_folder,
            local_run=local_run,
            conda_env=conda_env,
            modules=modules,
            scripts=scripts,
            envars=envars,
        )

    @classmethod
    def program_scratch_from_servername(cls, servername):
        """Return program-block ``SCRATCH`` from server YAML, or None if unset.

        Reads the boolean ``SCRATCH`` key under this executable's program
        block (for example ``GAUSSIAN`` or ``ORCA``). Used by
        ``JobRunner.from_job`` when the CLI omits ``--scratch`` /
        ``--no-scratch``: an explicit YAML ``True``/``False`` overrides the
        job-runner class default; a missing key or ``null`` value leaves the
        class default in place.

        Args:
            servername (str): Server config name, or path to a ``.yaml`` file.

        Returns:
            bool or None: YAML ``SCRATCH`` value, or None if missing, null,
            or unreadable.
        """
        if cls.PROGRAM is None or not servername:
            return None

        servername = str(servername)
        if os.path.isfile(servername):
            server_yaml_file = servername
        else:
            server_yaml = (
                servername
                if servername.endswith(".yaml")
                else f"{servername}.yaml"
            )
            server_yaml_file = os.path.join(
                user_settings.user_server_dir, server_yaml
            )
        try:
            contents = YAMLFile(filename=server_yaml_file).yaml_contents_dict
            program_cfg = contents.get(cls.PROGRAM)
            if not program_cfg or "SCRATCH" not in program_cfg:
                return None
            value = program_cfg["SCRATCH"]
            if value is None:
                return None
            return bool(value)
        except (FileNotFoundError, OSError, TypeError, ValueError) as e:
            logger.debug(
                f"Could not read {cls.PROGRAM} SCRATCH from "
                f"{server_yaml_file}: {e}"
            )
            return None

    @property
    def available_servers(self):
        """
        Get list of available server configurations.

        Returns:
            list: List of available server configuration names.
        """
        return user_settings.all_available_servers

    @property
    def scratch_dir(self):
        """
        Extract scratch directory path from environment variables.

        Parses the envars configuration to find SCRATCH directory definition.

        Returns:
            str or None: Path to scratch directory if defined, None otherwise.
        """
        if self.envars is not None:
            for line in self.envars.split("\n"):
                line = line.split("#")[0].strip()  # Remove comments
                if "SCRATCH" in line:
                    return line.split("=")[1]
        return None

    @property
    def env(self):
        """
        Parse environment variables from envars configuration.

        Extracts export statements from the envars string and returns them
        as a dictionary of environment variables.

        Returns:
            dict or None: Dictionary of environment variables if envars is set,
                         None otherwise.
        """
        if self.envars is not None:
            env = {}
            for line in self.envars.split("\n"):
                if line.startswith("export"):
                    line = line.split("#")[0].strip()  # Remove comments
                    line = line[7:]  # Remove 'export ' prefix
                    key, value = line.split("=")
                    env[key] = value
            return env
        return None


class GaussianExecutable(Executable):
    """
    Executable handler for Gaussian quantum chemistry software.

    This class provides specific implementation for managing Gaussian 16
    executable paths and configurations.
    """

    PROGRAM = "GAUSSIAN"

    def __init__(self, executable_folder=None, **kwargs):
        """
        Initialize GaussianExecutable instance.

        Args:
            executable_folder (str, optional):
            Path to Gaussian executable directory.
            **kwargs: Additional arguments passed to parent Executable class.
        """
        super().__init__(executable_folder=executable_folder, **kwargs)

    def get_executable(self):
        """
        Get the full path to the Gaussian executable.

        Returns:
            str or None: Full path to g16
            executable if executable_folder is set,
                        None otherwise.
        """
        if self.executable_folder is not None:
            executable_path = os.path.join(self.executable_folder, "g16")
            return executable_path


class ORCAExecutable(Executable):
    """
    Executable handler for ORCA quantum chemistry software.

    This class provides specific implementation for managing ORCA
    executable paths and configurations.
    """

    PROGRAM = "ORCA"

    def __init__(self, executable_folder=None, **kwargs):
        """
        Initialize ORCAExecutable instance.

        Args:
            executable_folder (str, optional):
            Path to ORCA executable directory.
            **kwargs: Additional arguments passed to parent Executable class.
        """
        super().__init__(executable_folder=executable_folder, **kwargs)

    def get_executable(self):
        """
        Get the full path to the ORCA executable.

        Returns:
            str or None: Full path to orca
            executable if executable_folder is set,
                        None otherwise.
        """
        if self.executable_folder is not None:
            executable_path = os.path.join(self.executable_folder, "orca")
            return executable_path


class XTBExecutable(Executable):
    """
    Executable handler for xTB semiempirical quantum chemistry software.
    """

    PROGRAM = "XTB"

    def __init__(self, executable_folder=None, **kwargs):
        """
        Initialize XTBExecutable instance.

        Args:
            executable_folder (str, optional):
            Path to xTB executable directory. If omitted, xtb is resolved
            from PATH, e.g. from an activated conda environment.
            **kwargs: Additional arguments passed to parent Executable class.
        """
        super().__init__(executable_folder=executable_folder, **kwargs)

    def get_executable(self):
        """
        Get the full path to the xTB executable.

        Returns:
            str: Full path to xtb if executable_folder is set, otherwise
            xtb to use PATH resolution.
        """
        if self.executable_folder is not None:
            return os.path.join(self.executable_folder, "xtb")
        return "xtb"


class CRESTExecutable(Executable):
    """
    Executable handler for CREST conformer-rotamer ensemble sampling tool.
    """

    PROGRAM = "CREST"

    def __init__(self, executable_folder=None, **kwargs):
        """
        Initialize CRESTExecutable instance.

        Args:
            executable_folder (str, optional):
            Path to CREST executable directory. If omitted, crest is
            resolved from PATH, e.g. from an activated conda environment.
            **kwargs: Additional arguments passed to parent Executable class.
        """
        super().__init__(executable_folder=executable_folder, **kwargs)

    def get_executable(self):
        """
        Get the full path to the CREST executable.

        Returns:
            str: Full path to crest if executable_folder is set, otherwise
            crest to use PATH resolution.
        """
        if self.executable_folder is not None:
            return os.path.join(self.executable_folder, "crest")
        return "crest"


class NCIPLOTExecutable(Executable):
    """
    Executable handler for NCIPLOT non-covalent interaction analysis software.

    This class provides specific implementation for managing NCIPLOT
    executable paths and configurations.
    """

    PROGRAM = "NCIPLOT"

    def __init__(self, executable_folder=None, **kwargs):
        """
        Initialize NCIPLOTExecutable instance.

        Args:
            executable_folder (str, optional):
            Path to NCIPLOT executable directory.
            **kwargs: Additional arguments passed to parent Executable class.
        """
        super().__init__(executable_folder=executable_folder, **kwargs)

    def get_executable(self):
        """
        Get the full path to the NCIPLOT executable.

        Returns:
            str or None: Full path to nciplot
            executable if executable_folder is set,
                        None otherwise.
        """
        if self.executable_folder is not None:
            executable_path = os.path.join(self.executable_folder, "nciplot")
            return executable_path


class PySCFExecutable(Executable):
    """
    Executable handler for the PySCF library backend.

    PySCF is a Python library, not a binary, so the "executable" is the
    interpreter that owns it. ``EXEFOLDER`` is therefore optional and, when
    present, names the ``bin/`` of the environment PySCF is installed in --
    exactly as ``XTB: EXEFOLDER: /opt/anaconda3/bin`` already does. That is
    what lets a GPU4PySCF job run in a CUDA environment while CHEMSMART
    stays in its own, whose numpy is pinned to 1.x by rdkit and pymol.

    The program block is still needed for ``CONDA_ENV``, ``MODULES``,
    ``ENVARS`` and ``SCRATCH``.
    """

    PROGRAM = "PYSCF"
    # A library backend has no executable folder; get_executable falls back
    # to the running interpreter.
    REQUIRES_EXEFOLDER = False

    @classmethod
    def from_servername(cls, servername):
        """Return the PySCF executable configuration for ``servername``.

        Unlike a binary backend, PySCF needs no server configuration at all:
        with no ``PYSCF:`` block it runs in CHEMSMART's own interpreter,
        which is correct whenever PySCF shares that environment. Requiring a
        block would break every existing server YAML the first time someone
        ran a PySCF job, for no information we do not already have.

        A block is still read when present, and is the way to point a job at
        a different environment -- a CUDA one for GPU4PySCF, for instance.
        """
        try:
            return super().from_servername(servername)
        except (KeyError, ValueError):
            logger.debug(
                f"No PYSCF block in server '{servername}'; using the running "
                f"interpreter {sys.executable}."
            )
            return cls(executable_folder=None, local_run=True)

    def __init__(self, executable_folder=None, **kwargs):
        """
        Initialize PySCFExecutable instance.

        Args:
            executable_folder (str, optional): Path to the ``bin/`` directory
                of the Python environment that has PySCF installed.
            **kwargs: Additional arguments passed to parent Executable class.
        """
        super().__init__(executable_folder=executable_folder, **kwargs)

    def get_executable(self):
        """
        Get the Python interpreter used to run PySCF jobs.

        Returns:
            str: Path to the interpreter. Falls back to the interpreter
                running CHEMSMART when ``EXEFOLDER`` is not configured, which
                is correct whenever PySCF shares CHEMSMART's environment.
        """
        if self.executable_folder is not None:
            interpreter = (
                "python.exe" if platform.system() == "Windows" else "python"
            )
            return os.path.join(self.executable_folder, interpreter)
        return sys.executable
