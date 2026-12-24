import copy
import io
import logging
import os
import re
import shutil
import subprocess
import tempfile
from abc import ABC, abstractmethod
from collections.abc import Mapping, MutableMapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import click
import tomlkit
import yaml

from chemsmart.io.yaml import (
    YAMLSection,
    commented_yaml_keys,
    leading_whitespace,
)
from chemsmart.settings.settings import PACKAGED_CONFIG_DIR
from chemsmart.utils import environment
from chemsmart.utils.logger import create_logger
from chemsmart.utils.repattern import yaml_commented_key_pattern
from chemsmart.utils.shell import (
    is_marker_line,
    stale_chemsmart_export,
    update_conda_paths,
    write_commands_after_marker,
)

# Initialize logger
logger = logging.getLogger(__name__)
create_logger(debug=True, stream=True)

RESERVED_TOP_LEVEL_FIELDS = {"SERVER"}
# Server template used when a file's SERVER.SCHEDULER has no template of its
# own, e.g. a local machine with ``SCHEDULER: null``.
DEFAULT_SERVER_TEMPLATE = "local"


# Line of a server template's SERVER.EXTRA_COMMANDS after which the CHEMSMART
# PATH/PYTHONPATH exports are written.
EXTRA_COMMANDS_MARKER = (
    "#extra commands to activate chemsmart environment in submission script"
)

# Line above the template keys added as comments to an existing section.
COMMENTED_KEYS_NOTE = (
    "# Optional settings from the template; uncomment and edit if needed:"
)


class _ExplicitYamlNull:
    """Marker serialized as an explicit, unquoted YAML ``Null`` value."""


def _represent_explicit_yaml_null(representer, _value):
    """Represent the interactive null marker as a YAML null scalar."""
    return representer.represent_scalar("tag:yaml.org,2002:null", "Null")


class ServerUpdateError(Exception):
    """Raised when a server YAML update cannot be planned or written safely."""


class UserSettingsUpdateError(Exception):
    """Raised when usersettings.yaml cannot be updated safely."""


class TemplateUpdateError(Exception):
    """Raised when packaged templates cannot be copied safely."""


class ProjectUpdateError(TemplateUpdateError):
    """Raised when project templates cannot be added safely."""


@dataclass(frozen=True)
class ServerUpdateReport:
    """Result of processing one server YAML file.

    Attributes:
        path: Server YAML path that was checked.
        template: Name of the server template the file was compared with.
        added_programs: Top-level program sections copied from the template.
        added_keys: ``(program, keys)`` pairs of template keys added to
            sections the file already had.
        commented_keys: ``(program, keys)`` pairs of template keys added to
            such sections as comments, for the user to uncomment and edit.
        extra_commands_updated: Whether the CHEMSMART exports in
            SERVER.EXTRA_COMMANDS were added or de-duplicated.
        conda_updated: Whether conda paths were pointed at the detected
            conda installation.
        changed: Whether the file content changed.
        skipped_symlink: Whether an update was needed but not made, since
            the file is a symbolic link.
    """

    path: Path
    template: str = DEFAULT_SERVER_TEMPLATE
    added_programs: tuple[str, ...] = ()
    added_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
    commented_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
    extra_commands_updated: bool = False
    conda_updated: bool = False
    changed: bool = False
    skipped_symlink: bool = False

    @property
    def is_up_to_date(self) -> bool:
        """Return True when the file needed no update."""
        return not (self.changed or self.skipped_symlink)

    def summary_lines(self, conda_folder: str | None = None) -> list[str]:
        """Lines describing what the update did to this file.

        Args:
            conda_folder: Conda folder the paths were pointed at, named in
                the conda line when :attr:`conda_updated`.
        """
        lines = [f"{self.path.name} (template {self.template}.yaml):"]
        lines += [f"  added program: {p}" for p in self.added_programs]
        lines += [
            f"  added to {program}: {', '.join(keys)}"
            for program, keys in self.added_keys
        ]
        lines += [
            f"  added to {program} as comments (uncomment and edit if "
            f"needed): {', '.join(keys)}"
            for program, keys in self.commented_keys
        ]
        if self.extra_commands_updated:
            lines.append("  updated CHEMSMART exports in EXTRA_COMMANDS")
        if self.conda_updated:
            lines.append(f"  updated conda paths to {conda_folder}")
        if self.skipped_symlink:
            lines.append(
                "  not updated: the file is a symbolic link; replace it with "
                "a copy to have it updated"
            )
        if self.is_up_to_date:
            lines.append("  already up to date")
        return lines


@dataclass
class _PreparedConfig:
    """User config paired with the bundled template before writing.

    Attributes:
        path: Server YAML path being updated.
        original_text: Raw file content before any in-memory changes.
        data: Round-trip YAML mapping loaded from the user file.
        template: Name of the scheduler template matched to the file.
        template_data: Round-trip YAML mapping loaded from that template.
        missing_programs: Template program sections absent from the user file.
        missing_keys: ``(program, keys)`` pairs of template keys absent from
            sections the user file already has, to be added as they
            are (a null ``EXEFOLDER``, which means "use ``PATH``").
        commented_keys: The other absent keys, to be added as comments.
    """

    path: Path
    original_text: str
    data: MutableMapping
    template: str
    template_data: Mapping
    missing_programs: tuple[str, ...] = ()
    missing_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
    commented_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()


class Updater(ABC):
    """Base class for CHEMSMART update operations."""

    @abstractmethod
    def update(self):
        """Perform the configured update. Subclasses can implement."""
        pass

    @staticmethod
    def _config_dir() -> Path:
        """Return the resolved user configuration directory."""
        from chemsmart.settings.user import CHEMSMARTUserSettings

        return Path(CHEMSMARTUserSettings.resolve_config_dir())


class DependencyUpdater(Updater):
    """
    Handles dependency updates in pyproject.toml.
    """

    def __init__(self):
        self._package_path = Path(__file__).resolve().parent.parent.parent
        self._pyproject_path = self._package_path / "pyproject.toml"

    def update(self):
        return self.update_pyproject_toml()

    @property
    def package_path(self) -> Path:
        logger.debug(f"Package path: {self._package_path}")
        return self._package_path

    @property
    def pyproject_path(self) -> Path:
        return self._pyproject_path

    def update_pyproject_toml(self):
        """
        Update dependencies in pyproject.toml.
        """
        requirements_path = self._generate_requirements()
        if requirements_path:
            self._update_toml(requirements_path)

    def _generate_requirements(self, ignore_dirs=None) -> Path:
        """
        Run pipreqs and extract dependencies.
        """
        ignore_dirs = ignore_dirs or [".git", ".github"]
        ignore_arg = ",".join(ignore_dirs)

        with tempfile.NamedTemporaryFile(delete=False) as tmp_file:
            tmp_path = Path(tmp_file.name)
            logger.debug(f"Temporary requirements file: {tmp_path}")

        cmd = [
            "pipreqs",
            str(self.package_path),
            "--force",
            "--ignore",
            ignore_arg,
            "--savepath",
            str(tmp_path),
        ]
        logger.info(f"Running pipreqs: {' '.join(cmd)}")

        process = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        stdout, stderr = process.communicate()

        if process.returncode != 0:
            logger.error(f"Error running pipreqs: {stderr.decode()}")
            return None
        logger.info(stdout.decode())
        return tmp_path

    def _get_existing_dependencies(self):
        """
        Extract dependencies from pyproject.toml and environment.yml.
        """
        dependencies = set()
        dependencies.update(self._get_existing_dependencies_from_pyproject())
        dependencies.update(
            self._get_existing_dependencies_from_environment_yml()
        )
        return dependencies

    def _get_existing_dependencies_from_pyproject(self):
        """
        Extract dependencies from pyproject.toml.
        """
        if not self.pyproject_path.exists():
            logger.error("pyproject.toml not found.")
            return set()

        with self.pyproject_path.open("r", encoding="utf-8") as f:
            pyproject_toml = tomlkit.parse(f.read())

        # Safely handle missing 'project' or 'dependencies' keys
        return set(pyproject_toml.get("project", {}).get("dependencies", []))

    def _get_existing_dependencies_from_environment_yml(self):
        """
        Extract dependencies from environment.yml.
        """
        env_yml_path = Path("environment.yml")
        if not env_yml_path.exists():
            logger.info(
                "environment.yml not found, skipping Conda dependencies."
            )
            return set()

        with env_yml_path.open("r", encoding="utf-8") as f:
            env_data = yaml.safe_load(f)

        dependencies = set()
        conda_deps = env_data.get("dependencies", [])
        for dep in conda_deps:
            if isinstance(dep, str):
                dependencies.add(dep)
            elif isinstance(dep, dict) and "pip" in dep:
                dependencies.update(dep["pip"])

        return dependencies

    def _get_missing_dependencies(self, requirements_path):
        """
        Identify dependencies missing from pyproject.toml, preserving
        versions.
        """
        if not requirements_path.exists():
            logger.error("Generated requirements file not found.")
            return set()

        # Read detected dependencies from pipreqs output (with versions)
        with requirements_path.open("r", encoding="utf-8") as f:
            detected_deps = {line.strip() for line in f if line.strip()}

        # Extract existing dependencies
        existing_deps = self._get_existing_dependencies()

        # Package name normalization mapping (for comparison)
        package_mapping = {
            "pymol-open-source": "pymol",  # Treat pymol-open-source as
            # pymol for matching
        }
        reverse_mapping = {
            v: k for k, v in package_mapping.items()
        }  # For display

        # Function to extract package name (for comparison)
        # Normalizes according to PEP 503: lowercase and replace [-_.] with -
        def extract_pkg_name(dep):
            pkg_name = re.split(r"[=<>~!]", dep, maxsplit=1)[0].strip()
            # PEP 503 normalization: lowercase first,
            # then replace runs of [-_.] with single dash
            pkg_name = pkg_name.lower()
            pkg_name = re.sub(r"[-_.]+", "-", pkg_name)
            return package_mapping.get(pkg_name, pkg_name)

        # Normalize package names for comparison
        detected_pkgs = {extract_pkg_name(dep) for dep in detected_deps}
        existing_pkgs = {extract_pkg_name(dep) for dep in existing_deps}

        # Create display version of detected_pkgs with reverse mapping
        detected_pkgs_display = {
            reverse_mapping.get(pkg, pkg) for pkg in detected_pkgs
        }
        logger.debug(f"Detected packages: {detected_pkgs_display}")
        logger.debug(f"Existing packages: {existing_pkgs}")

        # Identify missing dependencies with their full strings
        missing_dependencies = {
            dep
            for dep in detected_deps
            if extract_pkg_name(dep) not in existing_pkgs
        }
        return missing_dependencies

    def _update_toml(self, requirements_path):
        """
        Update pyproject.toml with missing dependencies, including versions,
        in lowercase.
        """
        missing_dependencies = self._get_missing_dependencies(
            requirements_path
        )
        if not missing_dependencies:
            logger.info("No new dependencies to add.")
            return

        with self.pyproject_path.open("r", encoding="utf-8") as f:
            pyproject_toml = tomlkit.parse(f.read())

        # Function to normalize package name to lowercase while preserving
        # version
        def normalize_dep(dep):
            pkg_name, *version = re.split(r"([=<>~!])", dep, maxsplit=1)
            if version:  # If there's a version specifier
                return pkg_name.lower() + "".join(version)
            return pkg_name.lower()  # No version, just lowercase the name

        # Adjust and normalize dependencies
        adjusted_deps = {
            normalize_dep(dep).replace("==", ">=")
            for dep in missing_dependencies
        }
        for dep in adjusted_deps:
            pyproject_toml["project"]["dependencies"].append(dep)

        with self.pyproject_path.open("w", encoding="utf-8") as f:
            f.write(tomlkit.dumps(pyproject_toml))

        logger.info(f"Added missing dependencies: {', '.join(adjusted_deps)}")


class VersionUpdater(Updater):
    """Handles package version updates across project metadata files."""

    def __init__(self, version_number: str):
        package_path = Path(__file__).resolve().parent.parent.parent
        self.version_number = version_number
        self._pyproject_path = package_path / "pyproject.toml"
        self._version_file_path = package_path / "chemsmart" / "VERSION"
        self._docs_conf_file_path = (
            package_path / "docs" / "source" / "conf.py"
        )

    def update(self):
        return self.update_version_number(self.version_number)

    @property
    def pyproject_path(self) -> Path:
        return self._pyproject_path

    @property
    def version_file_path(self) -> Path:
        return self._version_file_path

    @property
    def docs_conf_file_path(self) -> Path:
        return self._docs_conf_file_path

    def update_version_number(self, version_number):
        """Update version number in chemsmart/VERSION, pyproject.toml,
        and docs/source/conf.py"""
        from chemsmart.utils.repattern import release_pattern, version_pattern

        logger.info(f"Updating to version number: {version_number}")

        # 1) Update chemsmart/VERSION
        if not self.version_file_path.exists():
            logger.error(
                f"Version file not found at {self.version_file_path}."
            )
        else:
            logger.debug(
                f"Writing version {version_number} to {self.version_file_path}"
            )
            self.version_file_path.write_text(
                f"{version_number}\n", encoding="utf-8"
            )

        # 2) Update pyproject.toml
        # version = "0.1.9"
        if not self.pyproject_path.exists():
            logger.error(f"pyproject.toml not found at: {self.pyproject_path}")
        else:
            logger.debug(f"Updating pyproject.toml at {self.pyproject_path}")
            pyproject_text = self.pyproject_path.read_text(encoding="utf-8")

            # Replace: version = "0.1.9" (preserve spacing and comments)
            version_replacement = r"\g<1>" + version_number + r"\g<2>"

            new_pyproject_text, n_subs = re.subn(
                version_pattern,
                version_replacement,
                pyproject_text,
                count=1,
            )

            if n_subs == 0:
                logger.warning(
                    "No 'version = \"...\"' assignment found in pyproject.toml; "
                    "project version not updated."
                )
            else:
                self.pyproject_path.write_text(
                    new_pyproject_text, encoding="utf-8"
                )
                logger.info(
                    f"Updated project version to {version_number} "
                    f"in {self.pyproject_path}"
                )

        # 3) Update docs/source/conf.py: release = "x.y.z"
        if not self.docs_conf_file_path.exists():
            logger.warning(
                f"Sphinx conf.py not found at: {self.docs_conf_file_path} "
                "- skipping docs version update."
            )
        else:
            logger.debug(
                f"Updating Sphinx release in {self.docs_conf_file_path}"
            )
            text = self.docs_conf_file_path.read_text(encoding="utf-8")

            # Replace: release = "0.1.9"
            replacement = r"\g<1>" + version_number + r"\g<2>"

            new_text, n_subs = re.subn(
                release_pattern, replacement, text, count=1, flags=re.MULTILINE
            )

            if n_subs == 0:
                logger.warning(
                    "No 'release = \"...\"' assignment found in conf.py; "
                    "Sphinx version not updated."
                )
            else:
                self.docs_conf_file_path.write_text(new_text, encoding="utf-8")
                logger.info(
                    f"Updated Sphinx release to {version_number} "
                    f"in {self.docs_conf_file_path}"
                )

        logger.info(f"Version update to {version_number} completed.")


class TemplateUpdater(Updater):
    """Copy packaged ``.chemsmart`` templates missing from a configuration
    folder.

    Every top-level template file and folder except ``server`` is copied
    where it is missing (the server folder is set up by ``chemsmart config
    server`` and updated by :class:`ServerUpdater`). Existing files are
    never overwritten, symlinks are refused, and a file whose copy fails is
    removed rather than left half-written.
    """

    ERROR = TemplateUpdateError
    # What the copied entries are, for error messages.
    DESCRIPTION = "templates"
    # Top-level template entries left to other commands.
    EXCLUDE = ("server",)

    def __init__(self, config_dir: str | os.PathLike | None = None):
        """
        Args:
            config_dir: Configuration folder to update; defaults to the
                resolved CHEMSMART configuration folder.
        """
        self.config_dir = None if config_dir is None else Path(config_dir)

    def update(self) -> tuple[str, ...]:
        """Copy missing template content into the configuration folder.

        Returns:
            Names of the top-level entries that received missing content.
        """
        config_dir = self.config_dir or self._config_dir()
        updated: list[str] = []

        try:
            self._ensure_directory(config_dir)
            template_dir = Path(self._template_config_dir())
            templates = sorted(
                (
                    path
                    for path in template_dir.iterdir()
                    if self._includes(path)
                ),
                key=lambda path: path.name.casefold(),
            )
            for template in templates:
                if self.copy_missing(template, config_dir / template.name):
                    updated.append(template.name)
        except OSError as exc:
            message = exc.strerror or str(exc)
            raise self.ERROR(
                f"Could not update {self.DESCRIPTION}: {message}"
            ) from exc

        return tuple(updated)

    def _includes(self, template: Path) -> bool:
        """Whether a top-level template entry is copied by :meth:`update`."""
        return template.name not in self.EXCLUDE

    @staticmethod
    def _template_config_dir() -> Path:
        """Return the packaged ``.chemsmart`` template directory."""
        return Path(PACKAGED_CONFIG_DIR)

    def _ensure_directory(self, path: Path) -> None:
        """Create a missing directory and reject unsafe path conflicts."""
        if path.is_symlink():
            raise self.ERROR(f"Refusing to update symlink: {path}")
        if path.exists() and not path.is_dir():
            raise self.ERROR(f"Expected a directory: {path}")
        path.mkdir(parents=True, exist_ok=True)

    def copy_missing(self, source: Path, destination: Path) -> bool:
        """Copy ``source`` (a file or folder, recursively) to
        ``destination`` where content is missing, never replacing what is
        there.

        Returns:
            Whether anything was created.

        Raises:
            TemplateUpdateError: (``self.ERROR``) on a symlink, a file where
                a folder is expected or the reverse, or an unsupported entry.
        """
        if source.is_symlink() or destination.is_symlink():
            raise self.ERROR(f"Refusing to update symlink: {destination}")

        if source.is_dir():
            changed = not destination.exists()
            self._ensure_directory(destination)
            for child in sorted(
                source.iterdir(), key=lambda path: path.name.casefold()
            ):
                changed = (
                    self.copy_missing(child, destination / child.name)
                    or changed
                )
            return changed

        if not source.is_file():
            raise self.ERROR(f"Unsupported template entry: {source}")
        if destination.exists():
            if not destination.is_file():
                raise self.ERROR(f"Expected a file: {destination}")
            return False

        created = False
        try:
            with (
                source.open("rb") as source_file,
                destination.open("xb") as destination_file,
            ):
                created = True
                shutil.copyfileobj(source_file, destination_file)
            shutil.copystat(source, destination)
        except BaseException:
            if created:
                try:
                    destination.unlink()
                except FileNotFoundError:
                    pass
            raise
        return True


class ProjectUpdater(TemplateUpdater):
    """Add missing project template directories and files.

    Copies the program folders (``gaussian/``, ``orca/``, ...) only; the
    ``server`` folder and top-level files such as ``usersettings.yaml`` are
    left to ``chemsmart config``.
    """

    ERROR = ProjectUpdateError
    DESCRIPTION = "project templates"

    def _includes(self, template: Path) -> bool:
        return template.is_dir() and super()._includes(template)


class YAMLUpdater(Updater):
    """Base for updaters of the user's own YAML files: loads them with their
    comments, and replaces them in one step."""

    # Raised for a file that cannot be read or written.
    ERROR: type[Exception]
    # Whether a file without any YAML, such as only comments, is accepted.
    EMPTY_FILE_OK = False

    @staticmethod
    def _yaml():
        """Create the round-trip YAML parser/emitter used for config files."""
        from chemsmart.io.yaml import round_trip_yaml

        yaml_parser = round_trip_yaml()
        # ruamel writes a null mapping value as nothing ("EXEFOLDER:"), so a
        # file's "EXEFOLDER: Null  # note" would lose its Null on rewrite.
        for null_type in (_ExplicitYamlNull, type(None)):
            yaml_parser.representer.add_representer(
                null_type, _represent_explicit_yaml_null
            )
        return yaml_parser

    def _load_user_yaml(self, path: Path) -> tuple[str, MutableMapping]:
        """Load a user YAML file as round-trip text and mapping."""
        from ruamel.yaml.error import YAMLError

        try:
            original_text = path.read_text(encoding="utf-8")
            data = self._yaml().load(original_text)
        except YAMLError as exc:
            raise self.ERROR(f"{path.name} is not valid YAML: {exc}") from exc
        except (OSError, UnicodeError) as exc:
            raise self.ERROR(
                f"Could not read {path.name}: {self._format_error(exc)}"
            ) from exc

        if data is None and self.EMPTY_FILE_OK:
            data = {}
        if not isinstance(data, MutableMapping):
            raise self.ERROR(
                f"{path.name} must contain a YAML mapping at the top level."
            )
        return original_text, data

    def _atomic_write_text(self, path: Path, text: str) -> None:
        """Replace one file with same-directory temporary output."""
        if path.is_symlink():
            raise self.ERROR(f"Refusing to update symlinked YAML: {path}")

        tmp_name: str | None = None
        try:
            stat_result = path.stat()
            fd, tmp_name = tempfile.mkstemp(
                prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
            )
            with os.fdopen(fd, "w", encoding="utf-8") as tmp_file:
                tmp_file.write(text)
            os.chmod(tmp_name, stat_result.st_mode)
            os.replace(tmp_name, path)
        except OSError as exc:
            if tmp_name is not None:
                try:
                    os.unlink(tmp_name)
                except FileNotFoundError:
                    pass
            raise self.ERROR(
                f"Could not update {path.name}: {self._format_error(exc)}"
            ) from exc

    @staticmethod
    def _format_error(exc: BaseException) -> str:
        """Return a concise message for expected filesystem-style errors."""
        if isinstance(exc, OSError) and exc.strerror:
            return exc.strerror
        return str(exc)


class UserSettingsUpdater(YAMLUpdater):
    """Add settings missing from ``~/.chemsmart/usersettings.yaml``, as
    comments.

    Compares the file with the bundled template by line, since most of the
    template's settings (``##EMAIL: ...``) are comments themselves. A
    setting that the file has, commented out or not, is left alone.
    """

    ERROR = UserSettingsUpdateError
    EMPTY_FILE_OK = True
    FILE = "usersettings.yaml"

    def __init__(self, config_dir: str | os.PathLike | None = None):
        """
        Args:
            config_dir: Configuration folder; defaults to the resolved
                CHEMSMART configuration folder.
        """
        self.config_dir = None if config_dir is None else Path(config_dir)

    def update(self) -> tuple[str, ...]:
        """Add the missing settings.

        A missing file is not created; ``chemsmart config`` does that.

        Returns:
            Names of the settings added.

        Raises:
            UserSettingsUpdateError: If the file cannot be read or written.
        """
        path = (self.config_dir or self._config_dir()) / self.FILE
        if not path.is_file():
            return ()
        text, data = self._load_user_yaml(path)
        template = (Path(PACKAGED_CONFIG_DIR) / self.FILE).read_text(
            encoding="utf-8"
        )
        known = set(data) | commented_yaml_keys(text.splitlines())
        if isinstance(data.get("CCDC"), Mapping):
            known |= set(data["CCDC"])

        new_text, added = self._add_settings(text, template, known)
        new_text, added_ccdc = self._add_ccdc(new_text, template, known)
        added += added_ccdc
        if added:
            self._atomic_write_text(path, new_text)
        return added

    @staticmethod
    def _key(line: str) -> str | None:
        """Return the key of a line, commented out or not."""
        match = re.match(yaml_commented_key_pattern, f"#{line}")
        return match.group("key") if match else None

    def _add_settings(
        self, text: str, template: str, known: set[str]
    ) -> tuple[str, tuple[str, ...]]:
        """Add missing top-level settings (``PROJECT``, ``EMAIL``, ...)
        below those the file has, or else at its top."""
        settings = {
            key: line
            for line in template.split("\nCCDC:")[0].splitlines()
            if (key := self._key(line))
        }
        missing = tuple(key for key in settings if key not in known)
        if not missing:
            return text, ()
        lines = text.splitlines()
        position = max(
            (
                i
                for i, line in enumerate(lines, 1)
                if not line[:1].isspace() and self._key(line) in settings
            ),
            default=0,
        )
        lines[position:position] = [
            f"##{settings[key].lstrip('#')}" for key in missing
        ]
        return "\n".join(lines) + "\n", missing

    def _add_ccdc(
        self, text: str, template: str, known: set[str]
    ) -> tuple[str, tuple[str, ...]]:
        """Add missing variables to the ``CCDC`` section, or the whole
        section at the end of the file.

        The ``#`` goes before the indentation, as in the template and as
        ``chemsmart config ccdc`` expects.
        """
        variables = {
            self._key(line): line.lstrip("# ")
            for line in YAMLSection.find(template, "CCDC").lines[1:]
        }
        section = YAMLSection.find(text, "CCDC")
        if section is None:
            if "CCDC" in known:
                return text, ()
            block = ["CCDC:", *(f"  {line}" for line in variables.values())]
            if text and not text.endswith("\n"):
                text += "\n"
            return text + "".join(f"#{line}\n" for line in block), ("CCDC",)
        missing = tuple(key for key in variables if key not in known)
        if not missing or section.is_flow:
            return text, ()
        section.append([variables[key] for key in missing], comment="#")
        return section.text, missing


class ServerUpdater(YAMLUpdater):
    """Bring ``~/.chemsmart/server/*.yaml`` in line with bundled templates.

    Used by ``chemsmart update server`` on existing files, and by
    ``chemsmart config`` / ``chemsmart config server`` on freshly copied
    ones. Each file is updated in one pass: template sections and keys
    are merged in, the CHEMSMART exports are written into
    ``SERVER.EXTRA_COMMANDS`` and conda paths are pointed at the active
    conda; the file is then written once.
    """

    ERROR = ServerUpdateError

    def __init__(
        self,
        server: str | Sequence[str] | None = None,
        server_dir: str | os.PathLike | None = None,
        conda_folder: str | None = None,
        extra_commands: Sequence[str] = (),
    ):
        """
        Args:
            server: Server YAML name(s) to update; all files when omitted.
            server_dir: Server config directory; defaults to ``server`` in
                the resolved CHEMSMART config directory.
            conda_folder: Conda installation folder to point all conda paths
                at; conda paths are left unchanged when omitted.
            extra_commands: Lines written once into ``SERVER.EXTRA_COMMANDS``
                after :data:`EXTRA_COMMANDS_MARKER` (see
                :func:`chemsmart.utils.shell.write_commands_after_marker`),
                e.g. the CHEMSMART
                PATH/PYTHONPATH exports.
        """
        if server is None:
            self.servers = ()
        elif isinstance(server, str):
            self.servers = (server,)
        else:
            self.servers = tuple(server)
        self.server_dir = None if server_dir is None else Path(server_dir)
        self.conda_folder = conda_folder
        self.extra_commands = tuple(extra_commands)

    @classmethod
    def for_this_machine(
        cls,
        server: str | Sequence[str] | None = None,
        server_dir: str | os.PathLike | None = None,
    ) -> "ServerUpdater":
        """An updater pointing the files at this machine: the detected conda
        folder (conda paths unchanged when none is found) and the export
        lines of the running CHEMSMART.

        Args:
            server: Server YAML name(s) to update; all files when omitted.
            server_dir: Server config directory; defaults to ``server`` in
                the resolved CHEMSMART config directory.
        """
        return cls(
            server,
            server_dir=server_dir,
            conda_folder=environment.find_conda_folder(),
            extra_commands=environment.chemsmart_export_lines(),
        )

    def update(self) -> list[ServerUpdateReport]:
        """Bring server YAML files in line with their scheduler templates.

        Each file is compared with the bundled template for its scheduler,
        ``templates/.chemsmart/server/<SCHEDULER>.yaml`` (``PBS.yaml``,
        ``SLURM.yaml``), or ``local.yaml`` when the scheduler has no template
        of its own. Template program sections missing from the file are
        copied in. Template keys missing from a section the file already
        has, ``SERVER`` included, are added as comments, since their values (modules,
        environment variables, ...) could break a working setup; only a null
        ``EXEFOLDER`` is added as it is. Values in the file are kept.
        ``extra_commands`` are then
        written into ``SERVER.EXTRA_COMMANDS`` and, with ``conda_folder``
        set, every conda path is pointed at that installation
        (see :func:`update_conda_paths`).

        When ``servers`` is empty, all existing ``*.yaml`` files in the
        server config directory are scanned. Otherwise, only the selected
        existing files are checked; each name may be passed with or without
        ``.yaml``. Missing server YAML files are not created.

        In an interactive terminal, one optional ``EXEFOLDER`` override is
        requested for each unique missing program whose template defines that
        field. Blank input keeps the bundled template value. Overrides are
        applied only to newly copied program sections.
        """
        self._require_yaml_dependency()
        server_dir = self.server_dir or self._server_config_dir()
        yaml_files = self._select_server_yaml_files(server_dir, self.servers)

        templates: dict[str, Mapping] = {}
        prepared_configs: list[_PreparedConfig] = []
        for yaml_file in yaml_files:
            original_text, data = self._load_user_yaml(yaml_file)
            template = self._template_name(data)
            if template not in templates:
                templates[template] = self._load_server_template(template)
            prepared_configs.append(
                _PreparedConfig(
                    path=yaml_file,
                    original_text=original_text,
                    data=data,
                    template=template,
                    template_data=templates[template],
                )
            )

        self._plan_additions(prepared_configs)
        program_exefolders = self._prompt_program_exefolders(prepared_configs)
        reports, updated_texts = self._apply_update_plan(
            prepared_configs, program_exefolders
        )
        for prepared in prepared_configs:
            if prepared.path in updated_texts:
                self._atomic_write_text(
                    prepared.path, updated_texts[prepared.path]
                )
        return reports

    @staticmethod
    def _require_yaml_dependency():
        from ruamel.yaml import YAML
        from ruamel.yaml.error import YAMLError

        return YAML, YAMLError

    @classmethod
    def _server_config_dir(cls) -> Path:
        """Return the resolved ``server`` config directory."""
        return cls._config_dir() / "server"

    def _select_server_yaml_files(
        self, server_dir: Path, servers: Sequence[str]
    ) -> list[Path]:
        """Select existing server YAML files to process."""
        if servers:
            selected_files: list[Path] = []
            seen: set[str] = set()
            for server in servers:
                server_file = self._normalize_server_filename(server)
                if server_file in seen:
                    continue
                server_path = server_dir / server_file
                if not server_path.is_file():
                    raise ServerUpdateError(
                        f"Server YAML not found in {server_dir}: {server_file}"
                    )
                seen.add(server_file)
                selected_files.append(server_path)
            return selected_files

        if not server_dir.is_dir():
            raise ServerUpdateError(
                f"Server config directory not found: {server_dir}"
            )

        try:
            return sorted(server_dir.glob("*.yaml"))
        except OSError as exc:
            raise ServerUpdateError(
                f"Could not read server config directory {server_dir}: "
                f"{self._format_error(exc)}"
            ) from exc

    @staticmethod
    def _normalize_server_filename(server: str) -> str:
        """Normalize and validate a server file name."""
        if not server:
            raise ServerUpdateError("--server must not be empty.")
        server_path = Path(server)
        if server_path.name != server:
            raise ServerUpdateError(
                "--server only accepts a YAML file name from the config "
                "server directory, not a path."
            )
        if server_path.suffix and server_path.suffix != ".yaml":
            raise ServerUpdateError("--server must name a .yaml file.")
        return server if server.endswith(".yaml") else f"{server}.yaml"

    @staticmethod
    def _server_templates() -> Path:
        """Return the packaged ``templates/.chemsmart/server`` directory."""
        return Path(PACKAGED_CONFIG_DIR) / "server"

    def _template_name(self, data: Mapping) -> str:
        """Return the template name matching a file's SERVER.SCHEDULER.

        ``SCHEDULER: PBS`` gives ``PBS`` and ``SCHEDULER: slurm`` gives
        ``SLURM``; a missing or null scheduler, or one without a bundled
        template, gives :data:`DEFAULT_SERVER_TEMPLATE`.
        """
        server = data.get("SERVER")
        scheduler = (
            server.get("SCHEDULER") if isinstance(server, Mapping) else None
        )
        if scheduler is None:
            return DEFAULT_SERVER_TEMPLATE
        wanted = str(scheduler).strip().casefold()
        for entry in self._server_templates().iterdir():
            name = entry.name
            if name.endswith(".yaml") and name[:-5].casefold() == wanted:
                return name[:-5]
        return DEFAULT_SERVER_TEMPLATE

    def _load_server_template(
        self, name: str = DEFAULT_SERVER_TEMPLATE
    ) -> Mapping:
        """Load the bundled server template ``<name>.yaml``."""
        from ruamel.yaml.error import YAMLError

        template = self._server_templates() / f"{name}.yaml"
        yaml_parser = self._yaml()
        try:
            data = yaml_parser.load(template.read_text(encoding="utf-8"))
        except YAMLError as exc:
            raise ServerUpdateError(
                f"Bundled template {template.name} is not valid YAML: {exc}"
            ) from exc
        except (OSError, UnicodeError) as exc:
            raise ServerUpdateError(
                f"Could not read bundled template {template.name}: "
                f"{self._format_error(exc)}"
            ) from exc
        if not isinstance(data, Mapping):
            raise ServerUpdateError(
                f"Bundled template {template.name} must contain a mapping."
            )
        return data

    def _plan_additions(self, prepared_configs: list[_PreparedConfig]) -> None:
        """Record each config's missing template sections and keys.

        A program present in the file but empty (``PYSCF:``) counts as
        missing, so it receives the whole template section. ``SERVER``
        describes the user's machine, so it is never added as a whole.
        """
        for prepared in prepared_configs:
            missing_programs: list[str] = []
            missing_keys: list[tuple[str, tuple[str, ...]]] = []
            commented_keys: list[tuple[str, tuple[str, ...]]] = []
            for name in prepared.template_data:
                if prepared.data.get(name) is None:
                    if str(name).upper() not in RESERVED_TOP_LEVEL_FIELDS:
                        missing_programs.append(name)
                    continue
                active, commented = self._missing_keys(prepared, name)
                if active:
                    missing_keys.append((name, active))
                if commented:
                    commented_keys.append((name, commented))
            prepared.missing_programs = tuple(missing_programs)
            prepared.missing_keys = tuple(missing_keys)
            prepared.commented_keys = tuple(commented_keys)

    @staticmethod
    def _missing_keys(
        prepared: _PreparedConfig, name: str
    ) -> tuple[tuple[str, ...], tuple[str, ...]]:
        """Return the template keys missing from a section of the file: those
        to add as they are, and those to add as comments.

        Keys the user has commented out count as present.
        """
        data = prepared.data[name]
        template = prepared.template_data[name]
        section = YAMLSection.find(prepared.original_text, name)
        if section is None or not (
            isinstance(data, Mapping) and isinstance(template, Mapping)
        ):
            return (), ()
        known = set(data) | section.commented_keys
        missing = [key for key in template if key not in known]
        active = tuple(
            key
            for key in missing
            if key == "EXEFOLDER"
            and template[key] is None
            and not section.is_flow
        )
        return active, tuple(key for key in missing if key not in active)

    def _mark_extra_commands(self, text: str) -> str:
        """Add :data:`EXTRA_COMMANDS_MARKER` to a block that lacks it.

        It goes above the first CHEMSMART export in
        ``SERVER.EXTRA_COMMANDS``, so that the exports of an older file are
        replaced in place. A block without such exports is the user's own
        and is left alone, as is a file that has the marker.
        """
        section = YAMLSection.find(text, "SERVER")
        if (
            not self.extra_commands
            or section is None
            or any(
                is_marker_line(line, EXTRA_COMMANDS_MARKER)
                for line in text.splitlines()
            )
        ):
            return text
        block = section.literal_block("EXTRA_COMMANDS")
        is_export = stale_chemsmart_export(block)
        export = next((line for line in block if is_export(line)), None)
        if export is None:
            return text
        section.insert_before(
            export, leading_whitespace(export) + EXTRA_COMMANDS_MARKER
        )
        return section.text

    @staticmethod
    def _programs_with_exefolder(
        prepared_configs: list[_PreparedConfig],
    ) -> tuple[str, ...]:
        """Return unique missing programs whose template has EXEFOLDER."""
        programs: list[str] = []
        seen: set[str] = set()
        for prepared in prepared_configs:
            if prepared.path.is_symlink():
                continue  # never updated, so nothing to ask for
            for program in prepared.missing_programs:
                section = prepared.template_data[program]
                if (
                    program not in seen
                    and isinstance(section, Mapping)
                    and "EXEFOLDER" in section
                ):
                    seen.add(program)
                    programs.append(program)
        return tuple(programs)

    @staticmethod
    def _is_interactive() -> bool:
        """Return whether stdin is an interactive terminal."""
        return click.get_text_stream("stdin").isatty()

    def _prompt_program_exefolders(
        self, prepared_configs: list[_PreparedConfig]
    ) -> dict[str, str | _ExplicitYamlNull]:
        """Collect one normalized EXEFOLDER override per missing program.

        Case-insensitive ``null`` input becomes an explicit YAML null value;
        all other non-empty input has its user-home marker expanded.
        """
        if not self._is_interactive():
            return {}

        overrides: dict[str, str | _ExplicitYamlNull] = {}
        for program in self._programs_with_exefolder(prepared_configs):
            folder = click.prompt(
                f"{program} EXEFOLDER "
                "(press Enter to use the bundled template value)",
                default="",
                show_default=False,
            ).strip()
            if folder:
                overrides[program] = (
                    _ExplicitYamlNull()
                    if folder.casefold() == "null"
                    # normpath gives one separator style on Windows,
                    # where "~/a/b" expands to "C:\Users\me/a/b".
                    else os.path.normpath(os.path.expanduser(folder))
                )
        return overrides

    def _apply_update_plan(
        self,
        prepared_configs: list[_PreparedConfig],
        program_exefolders: Mapping[str, str | _ExplicitYamlNull],
    ) -> tuple[list[ServerUpdateReport], dict[Path, str]]:
        """Apply planned additions, optional paths and conda paths.

        Returns:
            The per-file reports, and the new text of each file that
            changed, keyed by path.
        """
        reports: list[ServerUpdateReport] = []
        updated_texts: dict[Path, str] = {}
        for prepared in prepared_configs:
            for program in prepared.missing_programs:
                section = copy.deepcopy(prepared.template_data[program])
                if (
                    isinstance(section, MutableMapping)
                    and "EXEFOLDER" in section
                ):
                    if program in program_exefolders:
                        section["EXEFOLDER"] = program_exefolders[program]
                    elif section["EXEFOLDER"] is None:
                        section["EXEFOLDER"] = _ExplicitYamlNull()
                prepared.data[program] = section

            text = prepared.original_text
            if prepared.missing_programs:
                text = self._render(prepared)
            text = self._add_template_keys(prepared, text)
            extra_text = write_commands_after_marker(
                self._mark_extra_commands(text),
                EXTRA_COMMANDS_MARKER,
                self.extra_commands,
            )
            extra_commands_updated = extra_text != text
            text = extra_text
            conda_updated = False
            if self.conda_folder:
                conda_text = update_conda_paths(text, self.conda_folder)
                conda_updated = conda_text != text
                text = conda_text
            changed = text != prepared.original_text
            if changed:
                if prepared.path.is_symlink():
                    if self.servers:
                        raise ServerUpdateError(
                            "Refusing to update symlinked server YAML: "
                            f"{prepared.path}"
                        )
                    # not asked for by name: update the other files
                    reports.append(
                        ServerUpdateReport(
                            path=prepared.path,
                            template=prepared.template,
                            skipped_symlink=True,
                        )
                    )
                    continue
                updated_texts[prepared.path] = text
            reports.append(
                ServerUpdateReport(
                    path=prepared.path,
                    template=prepared.template,
                    added_programs=prepared.missing_programs,
                    added_keys=prepared.missing_keys,
                    commented_keys=prepared.commented_keys,
                    extra_commands_updated=extra_commands_updated,
                    conda_updated=conda_updated,
                    changed=changed,
                )
            )
        return reports, updated_texts

    def _add_template_keys(self, prepared: _PreparedConfig, text: str) -> str:
        """Add the planned template keys to the sections ``text`` already has.

        Works on the text, so the rest of the file stays as it was written.
        """
        active_keys = dict(prepared.missing_keys)
        commented_keys = dict(prepared.commented_keys)
        for name in {**active_keys, **commented_keys}:
            section = YAMLSection.find(text, name)
            added = self._template_key_lines(
                prepared, name, active_keys.get(name, ())
            )
            commented = self._template_key_lines(
                prepared, name, commented_keys.get(name, ())
            )
            if commented and COMMENTED_KEYS_NOTE not in map(
                str.strip, section.lines
            ):
                added.append(COMMENTED_KEYS_NOTE)
            section.append(added + [f"# {line}" for line in commented])
            text = section.text
        return text

    def _template_key_lines(
        self, prepared: _PreparedConfig, program: str, keys: Sequence[str]
    ) -> list[str]:
        """Return the unindented YAML lines of template ``keys``.

        The template's placeholder folders are replaced by the user's own:
        the program's ``EXEFOLDER`` (``~/bin/g16``), so that ``export
        g16root=...`` is right, and that of CHEMSMART in ``EXTRA_COMMANDS``.
        """
        from ruamel.yaml.comments import CommentedMap
        from ruamel.yaml.scalarstring import LiteralScalarString

        template_section = prepared.template_data[program]
        template_comments = getattr(
            getattr(template_section, "ca", None), "items", {}
        )
        lines: list[str] = []
        for key in keys:
            value = copy.deepcopy(template_section[key])
            if key == "EXTRA_COMMANDS" and isinstance(value, str):
                value = LiteralScalarString(
                    write_commands_after_marker(
                        value, EXTRA_COMMANDS_MARKER, self.extra_commands
                    )
                )
            entry = CommentedMap({key: value})
            key_lines = self._dump_yaml(entry).splitlines()
            slots = template_comments.get(key)
            if len(key_lines) == 1 and slots and slots[2]:
                # keep "# note", not the lines before the next section
                note = slots[2].value.split("\n", 1)[0].strip()
                key_lines[0] += f"  {note}" if note else ""
            lines += key_lines
        placeholder = template_section.get("EXEFOLDER")
        folder = prepared.data[program].get("EXEFOLDER")
        if placeholder and folder:
            lines = [
                line.replace(str(placeholder), str(folder)) for line in lines
            ]
        return lines

    def _render(self, prepared: _PreparedConfig) -> str:
        """Serialize a prepared config, wrapping emitter errors."""
        from ruamel.yaml.error import YAMLError

        try:
            return self._dump_yaml(prepared.data)
        except (OSError, UnicodeError, YAMLError) as exc:
            raise ServerUpdateError(
                f"Could not update {prepared.path.name}: "
                f"{self._format_error(exc)}"
            ) from exc

    def _dump_yaml(self, data: Mapping) -> str:
        """Serialize a round-trip YAML mapping to text."""
        stream = io.StringIO()
        self._yaml().dump(data, stream)
        return stream.getvalue()


@click.group(name="update")
def update():
    """
    Manage updates in the chemsmart package.
    """


@update.command()
def deps():
    """
    Automatically update dependencies in pyproject.toml.
    """
    logger.info("Updating dependencies...")
    DependencyUpdater().update()
    logger.info("Update complete.")


@update.command()
@click.option(
    "-v",
    "--version-number",
    type=str,
    required=True,
    help="Version number to be updated to.",
)
def version(version_number: str):
    """
    Automatically update chemsmart version in chemsmart/VERSION,
    pyproject.toml and docs/source/conf.py.
    """
    logger.info("Updating version number...")
    VersionUpdater(version_number).update()
    logger.info("Update complete.")


@update.command(name="projects")
def projects():
    """Add missing project directories and files from bundled templates."""

    try:
        updated_projects = ProjectUpdater().update()
    except ProjectUpdateError as exc:
        raise click.ClickException(str(exc)) from exc

    if updated_projects:
        click.echo("Updated project templates:")
        for project in updated_projects:
            click.echo(f"  added missing content: {project}")
    else:
        click.echo("Project templates are already up to date.")


def run_server_update(updater: ServerUpdater, command: str):
    """Run a server YAML update and echo one report per file.

    Raises:
        click.ClickException: If ruamel.yaml is missing or the update fails.
    """
    try:
        reports = updater.update()
    except ModuleNotFoundError as exc:
        if exc.name in {"ruamel", "ruamel.yaml"}:
            raise click.ClickException(
                f"ruamel.yaml is required for '{command}'.\n"
                "Install it with `pip install 'ruamel.yaml>=0.18.16'`\n"
                "or rerun `make env`."
            ) from exc
        raise
    except ServerUpdateError as exc:
        raise click.ClickException(str(exc)) from exc

    for report in reports:
        for line in report.summary_lines(updater.conda_folder):
            click.echo(line)
    return reports


def click_server_files_option(f):
    """Click option ``-s/--server``, repeatable: the server YAML files to
    update.

    Unlike ``-s/--server`` of ``click_jobrunner_options``, which names the
    one server a job runs on.
    """
    return click.option(
        "-s",
        "--server",
        type=str,
        multiple=True,
        help="Existing server YAML to update, with or without .yaml. "
        "Repeat to select multiple files.",
    )(f)


def update_server_files(server: Sequence[str] = (), command: str = ""):
    """Update existing server YAML files for this machine, and
    ``usersettings.yaml`` unless files are selected; see :func:`server`.
    Returns the per-file reports."""
    reports = run_server_update(
        ServerUpdater.for_this_machine(server),
        command or "chemsmart update server",
    )
    if not server:
        update_user_settings()
    return reports


def update_user_settings():
    """Add missing settings to ``usersettings.yaml`` as comments and echo
    them; warn when that is not possible, as the settings are optional."""
    try:
        added = UserSettingsUpdater().update()
    except UserSettingsUpdateError as exc:
        logger.warning(f"Could not update {UserSettingsUpdater.FILE}: {exc}")
        return
    if added:
        click.echo(f"{UserSettingsUpdater.FILE}:")
        click.echo(
            "  added as comments (uncomment and edit if needed): "
            f"{', '.join(added)}"
        )


@update.command(name="server")
@click_server_files_option
def server(server: tuple[str, ...]):
    """Update the server YAML files in ~/.chemsmart/server.

    \b
    Each file is brought in line with this machine and with its scheduler
    template, templates/.chemsmart/server/<SCHEDULER>.yaml (PBS.yaml,
    SLURM.yaml, or local.yaml without a scheduler):
    - missing program sections are added; existing values are kept;
    - keys missing from an existing section are added as comments, for you
      to uncomment and edit if you need them;
    - the CHEMSMART PATH/PYTHONPATH exports are written once into
      SERVER.EXTRA_COMMANDS, replacing earlier copies;
    - conda paths are pointed at the active conda installation (left
      unchanged, with a message, when conda is not found).
    Without -s, settings missing from ~/.chemsmart/usersettings.yaml are
    also added to it as comments.

    \b
    Examples:
        chemsmart update server
        chemsmart update server -s SLURM -s PBS
    """
    update_server_files(server, "chemsmart update server")


@update.command(name="configs", hidden=True)
@click_server_files_option
def configs(server: tuple[str, ...]):
    """Deprecated alias of `chemsmart update server`."""
    logger.warning(
        "`chemsmart update configs` is deprecated; use "
        "`chemsmart update server`."
    )
    update_server_files(server, "chemsmart update configs")


if __name__ == "__main__":
    update()
