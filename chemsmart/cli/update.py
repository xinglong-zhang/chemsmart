import logging
import os
import re
import shutil
import stat
import subprocess
import tempfile
from abc import ABC, abstractmethod
from collections.abc import Mapping, MutableMapping, Sequence
from contextlib import contextmanager
from pathlib import Path

import click
import tomlkit
import yaml

from chemsmart.io.yaml import (
    commented_yaml_keys,
    round_trip_yaml,
    update_obstacle,
)
from chemsmart.settings.ccdc import CCDCSection
from chemsmart.settings.project_file import (
    ProjectFile,
    ProjectTemplate,
    ProjectUpdateReport,
)
from chemsmart.settings.server_file import (
    DEFAULT_SERVER_TEMPLATE,
    ServerFile,
    ServerUpdateError,
    ServerUpdateReport,
)
from chemsmart.settings.settings import (
    PACKAGED_CONFIG_DIR,
    is_project_defaults,
)
from chemsmart.utils import environment
from chemsmart.utils.logger import create_logger
from chemsmart.utils.repattern import yaml_commented_key_pattern

# Initialize logger
logger = logging.getLogger(__name__)
create_logger(debug=True, stream=True)


class UserSettingsUpdateError(Exception):
    """Raised when usersettings.yaml cannot be updated safely."""


class TemplateUpdateError(Exception):
    """Raised when packaged templates cannot be copied safely."""


class ProgramUpdateError(TemplateUpdateError):
    """Raised when program templates cannot be added safely."""


class ProjectUpdateError(Exception):
    """Raised when a project YAML file cannot be updated safely."""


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
                    if self._includes(path, config_dir / path.name)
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

    def _includes(self, template: Path, destination: Path) -> bool:
        """Whether :meth:`update` copies a top-level template entry to
        ``destination``."""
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
            # The copy is the user's to edit, also if CHEMSMART is installed
            # read-only.
            destination.chmod(destination.stat().st_mode | stat.S_IWUSR)
        except BaseException:
            if created:
                try:
                    destination.unlink()
                except FileNotFoundError:
                    pass
            raise
        return True


class ProgramUpdater(TemplateUpdater):
    """Add missing program folders (``gaussian/``, ``orca/``, ...) with the
    project templates in them.

    The ``server`` folder and top-level files such as ``usersettings.yaml``
    are left to ``chemsmart config``, and program folders that exist to
    :class:`ProjectTemplateUpdater`.
    """

    ERROR = ProgramUpdateError
    DESCRIPTION = "program templates"

    def _includes(self, template: Path, destination: Path) -> bool:
        return (
            template.is_dir()
            and not destination.is_dir()
            and super()._includes(template, destination)
        )


class ProjectTemplateUpdater(TemplateUpdater):
    """Add the project templates missing from the program folders that exist.

    Files that exist are not changed; :class:`ProjectUpdater` updates them.
    """

    ERROR = ProgramUpdateError
    DESCRIPTION = "project templates"

    def _includes(self, template: Path, destination: Path) -> bool:
        return (
            template.is_dir()
            and destination.is_dir()
            and super()._includes(template, destination)
        )


class YAMLUpdater(Updater):
    """Base for updaters of the user's own YAML files: loads them with their
    comments, and replaces them in one step."""

    # Raised for a file that cannot be read or written.
    ERROR: type[Exception]
    # Whether a file without any YAML, such as only comments, is accepted.
    EMPTY_FILE_OK = False
    # Whether the user's read-only files are updated too; they stay read-only.
    with_read_only = False

    def _obstacle(self, path: Path) -> str | None:
        """Return why the file must not be updated, or None."""
        return update_obstacle(path, self.with_read_only)

    @staticmethod
    def _yaml():
        """Create the round-trip YAML parser/emitter used for config files."""
        return round_trip_yaml(explicit_null=True)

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
        """Replace one file with same-directory temporary output.

        Raises:
            Exception: (``self.ERROR``) on a symlink, a read-only file
                without :attr:`with_read_only`, or a failed write.
        """
        if obstacle := self._obstacle(path):
            raise self.ERROR(f"Refusing to update {path}: {obstacle}")

        tmp_name: str | None = None
        mode: int | None = None
        try:
            mode = path.stat().st_mode
            fd, tmp_name = tempfile.mkstemp(
                prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
            )
            with os.fdopen(fd, "w", encoding="utf-8") as tmp_file:
                tmp_file.write(text)
            os.chmod(tmp_name, mode)
            if not mode & stat.S_IWUSR:
                # Windows does not replace a read-only file
                os.chmod(path, mode | stat.S_IWUSR)
            os.replace(tmp_name, path)
        except OSError as exc:
            if tmp_name is not None:
                try:
                    if not mode & stat.S_IWUSR:
                        os.chmod(path, mode)
                        # nor does Windows delete one
                        os.chmod(tmp_name, mode | stat.S_IWUSR)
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

    def __init__(
        self,
        config_dir: str | os.PathLike | None = None,
        with_read_only: bool = False,
    ):
        """
        Args:
            config_dir: Configuration folder; defaults to the resolved
                CHEMSMART configuration folder.
            with_read_only: Update a read-only file too.
        """
        self.with_read_only = with_read_only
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

    @staticmethod
    def _add_ccdc(
        text: str, template: str, known: set[str]
    ) -> tuple[str, tuple[str, ...]]:
        """Add missing variables to the ``CCDC`` section, or the whole
        section at the end of the file, as comments."""
        template_section = CCDCSection.find(template)
        section = CCDCSection.find(text)
        if section is None:
            if CCDCSection.NAME in known:
                return text, ()
            if text and not text.endswith("\n"):
                text += "\n"
            text += template_section.new_section(commented=True)
            return text, (CCDCSection.NAME,)
        if not section.is_block:
            return text, ()
        added = section.add_missing(template_section, commented=True)
        return (section.text if added else text), added


class ProjectUpdater(YAMLUpdater):
    """Bring the existing project files ``~/.chemsmart/<program>/*.yaml`` in
    line with the bundled templates.

    Sections with a new name are renamed. Missing settings are added as
    comments on request.

    Each file is compared with the bundled template of the same name, or
    else with the program's ``test.yaml``; see
    :class:`~chemsmart.settings.project_file.ProjectFile`.
    """

    ERROR = ProjectUpdateError
    EMPTY_FILE_OK = True

    def __init__(
        self,
        config_dir: str | os.PathLike | None = None,
        with_existing: bool = True,
        with_read_only: bool = False,
        add_settings: bool = False,
    ):
        """
        Args:
            config_dir: Configuration folder; defaults to the resolved
                CHEMSMART configuration folder.
            with_existing: Update the files that are not read-only.
            with_read_only: Update the read-only files. Without it, they are
                skipped and reported if ``with_existing`` is set.
            add_settings: Add the settings that the files lack as comments,
                besides renaming sections.
        """
        self.add_settings = add_settings
        self.with_existing = with_existing
        self.with_read_only = with_read_only
        self.config_dir = None if config_dir is None else Path(config_dir)

    def update(self) -> list[ProjectUpdateReport]:
        """Update the selected project files.

        Missing files and folders are not created; see
        :class:`ProjectTemplateUpdater` and :class:`ProgramUpdater`. A file
        that cannot be updated, such as one with invalid YAML, does not stop
        the others; its report gives the ``problem``.
        """
        config_dir = self.config_dir or self._config_dir()
        reports = []
        for folder in self._program_templates():
            files = sorted(
                path
                for path in (config_dir / folder.name).glob("*.yaml")
                if path.is_file()
                and (self.with_existing or not os.access(path, os.W_OK))
                and not is_project_defaults(folder.name, path.stem)
            )
            if files:
                templates = self._load_templates(folder)
                reports += [self._update_file(f, templates) for f in files]
        return reports

    @staticmethod
    def _program_templates() -> list[Path]:
        """Return the packaged template folders of the programs."""
        return sorted(
            path
            for path in Path(PACKAGED_CONFIG_DIR).iterdir()
            if path.is_dir() and path.name != "server"
        )

    def _load_templates(self, folder: Path) -> list[ProjectTemplate]:
        """Load the project templates of one program."""
        return [
            ProjectTemplate(path.name, *self._load_user_yaml(path))
            for path in sorted(folder.glob("*.yaml"))
        ]

    def _update_file(
        self, path: Path, templates: Sequence[ProjectTemplate]
    ) -> ProjectUpdateReport:
        """Update one project file and write it if it changed; a symbolic
        link or read-only file is skipped."""
        name = f"{path.parent.name}/{path.name}"
        try:
            project = ProjectFile(name, *self._load_user_yaml(path), templates)
            report = project.update(self.add_settings)
            if report.changed:
                if obstacle := self._obstacle(path):
                    return ProjectUpdateReport(name=name, skipped=obstacle)
                self._atomic_write_text(path, project.text)
        except ProjectUpdateError as exc:
            return ProjectUpdateReport(name=name, problem=str(exc))
        return report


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
        with_read_only: bool = False,
    ):
        """
        Args:
            server: Server YAML name(s) to update; all files when omitted.
            server_dir: Server config directory; defaults to ``server`` in
                the resolved CHEMSMART config directory.
            conda_folder: Conda installation folder to point all conda paths
                at; conda paths are left unchanged when omitted.
            extra_commands: Lines written once into ``SERVER.EXTRA_COMMANDS``
                after :data:`~chemsmart.settings.server_file.EXTRA_COMMANDS_MARKER` (see
                :func:`chemsmart.utils.shell.write_commands_after_marker`),
                e.g. the CHEMSMART
                PATH/PYTHONPATH exports.
            with_read_only: Update read-only files too.
        """
        self.with_read_only = with_read_only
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
        with_read_only: bool = False,
    ) -> "ServerUpdater":
        """An updater pointing the files at this machine: the detected conda
        folder (conda paths unchanged when none is found) and the export
        lines of the running CHEMSMART.

        Args:
            server: Server YAML name(s) to update; all files when omitted.
            server_dir: Server config directory; defaults to ``server`` in
                the resolved CHEMSMART config directory.
            with_read_only: Update read-only files too.
        """
        return cls(
            server,
            server_dir=server_dir,
            conda_folder=environment.find_conda_folder(),
            extra_commands=environment.chemsmart_export_lines(),
            with_read_only=with_read_only,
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
        set, the conda installation in use is replaced by that one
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
        files: list[ServerFile] = []
        for yaml_file in yaml_files:
            text, data = self._load_user_yaml(yaml_file)
            name = self._template_name(data)
            if name not in templates:
                templates[name] = self._load_server_template(name)
            files.append(
                ServerFile(yaml_file, text, data, name, templates[name])
            )

        exefolders = self._prompt_program_exefolders(files)
        reports = [self._update_file(file, exefolders) for file in files]
        # written only once every file could be updated
        for file, report in zip(files, reports):
            if report.changed:
                self._atomic_write_text(file.path, file.text)
        return reports

    @staticmethod
    def _require_yaml_dependency():
        """Raise ModuleNotFoundError early when ruamel.yaml is missing."""
        import ruamel.yaml  # noqa: F401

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

    @staticmethod
    def _is_interactive() -> bool:
        """Return whether stdin is an interactive terminal."""
        return click.get_text_stream("stdin").isatty()

    def _update_file(
        self, file: ServerFile, exefolders: Mapping[str, str | None]
    ) -> ServerUpdateReport:
        """Update the text of one file; a symbolic link or read-only file is
        refused when it was selected by name, and skipped otherwise."""
        report = file.update(
            exefolders, self.extra_commands, self.conda_folder
        )
        obstacle = self._obstacle(file.path)
        if not (report.changed and obstacle):
            return report
        if self.servers:
            raise ServerUpdateError(
                f"Refusing to update {file.path}: {obstacle}"
            )
        return ServerUpdateReport(
            path=file.path, template=file.template, skipped=obstacle
        )

    def _prompt_program_exefolders(
        self, files: Sequence[ServerFile]
    ) -> dict[str, str | None]:
        """Collect one normalized EXEFOLDER override per missing program.

        Case-insensitive ``null`` input becomes None, a YAML null value;
        all other non-empty input has its user-home marker expanded.
        """
        if not self._is_interactive():
            return {}

        # each program once, in order; files that are skipped need none
        programs = dict.fromkeys(
            program
            for file in files
            if not self._obstacle(file.path)
            for program in file.missing_programs_with_exefolder
        )
        overrides: dict[str, str | None] = {}
        for program in programs:
            folder = click.prompt(
                f"{program} EXEFOLDER "
                "(press Enter to use the bundled template value)",
                default="",
                show_default=False,
            ).strip()
            if folder:
                overrides[program] = (
                    None
                    if folder.casefold() == "null"
                    # normpath gives one separator style on Windows,
                    # where "~/a/b" expands to "C:\Users\me/a/b".
                    else os.path.normpath(os.path.expanduser(folder))
                )
        return overrides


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


@update.command(name="programs")
def programs():
    """Add missing program folders with their project templates.

    Copies a bundled ~/.chemsmart/<program> folder when it is missing, e.g.
    that of a newly supported program. Existing folders are left as they are;
    `chemsmart update projects` updates them.
    """
    try:
        added = ProgramUpdater().update()
    except ProgramUpdateError as exc:
        raise click.ClickException(str(exc)) from exc

    if added:
        click.echo("Added program folders:")
        for program in added:
            click.echo(f"  {program}")
    else:
        click.echo("Program folders are already up to date.")


@contextmanager
def ruamel_install_hint(command: str):
    """Turn a missing ruamel.yaml into an error that says how to install it.

    Raises:
        click.ClickException: If ruamel.yaml is missing.
    """
    try:
        yield
    except ModuleNotFoundError as exc:
        if exc.name in {"ruamel", "ruamel.yaml"}:
            raise click.ClickException(
                f"ruamel.yaml is required for '{command}'.\n"
                "Install it with `pip install 'ruamel.yaml>=0.18.16'`\n"
                "or rerun `make env`."
            ) from exc
        raise


def click_read_only_option(f):
    """Click option ``--with-read-only``: also update read-only files."""
    return click.option(
        "--with-read-only",
        is_flag=True,
        help="Also update your read-only files, which stay read-only. Check "
        "that no queued job uses them.",
    )(f)


@update.command(name="projects")
@click.option(
    "--with-existing",
    is_flag=True,
    help="Also update existing project files, leaving out read-only files.",
)
@click_read_only_option
@click.option(
    "--add-settings/--no-add-settings",
    default=False,
    show_default=True,
    help="Also add template settings that the updated files lack, as "
    "comments. Needs --with-existing or --with-read-only.",
)
def projects(with_existing: bool, with_read_only: bool, add_settings: bool):
    """Update the project files in ~/.chemsmart/<program>.

    \b
    Missing project files are always added. In addition:
    --with-existing   updates existing files, leaving out read-only files
    --with-read-only  updates read-only files, leaving out the other
                      existing files; check that no queued job uses them
    Give both options to update all existing files.

    Updating renames sections with an older name (gas to opt, solv to sp)
    and keeps your settings. With --add-settings, settings and sections that
    the file lacks are also added as comments, from the bundled template of
    the same name, or else from the program's test.yaml.

    Calculations read their project file when they start, so make the files
    that queued jobs use read-only, or update when none are queued. Missing
    program folders are added by `chemsmart update programs`.
    """
    if add_settings and not (with_existing or with_read_only):
        raise click.UsageError(
            "--add-settings needs --with-existing or --with-read-only, which "
            "select the files to add settings to."
        )
    try:
        added = ProjectTemplateUpdater().update()
    except ProgramUpdateError as exc:
        raise click.ClickException(str(exc)) from exc
    if added:
        click.echo("Added missing project files to:")
        for program in added:
            click.echo(f"  {program}")
    updated = update_existing_projects(
        with_existing, with_read_only, add_settings
    )
    if not added and not updated:
        if with_existing:
            message = "No project files needed updating."
        elif with_read_only:
            message = (
                "No read-only project files needed updating; the other "
                "existing files were not checked."
            )
        else:
            message = (
                "No project files are missing; existing files were not "
                "checked (see --with-existing)."
            )
        click.echo(
            f"{message} Missing program folders are added by `chemsmart "
            "update programs`."
        )


def update_existing_projects(
    with_existing: bool, with_read_only: bool, add_settings: bool = False
) -> bool:
    """Update the existing project files and echo one report per file.

    Args:
        with_existing: Update the files that are not read-only.
        with_read_only: Update the read-only files.
        add_settings: Add the settings that the files lack as comments.

    Returns:
        Whether there was anything to report.

    Raises:
        click.ClickException: If ruamel.yaml is missing or a file could not
            be updated; the other files are updated all the same.
    """
    if not (with_existing or with_read_only):
        return False
    with ruamel_install_hint("chemsmart update projects"):
        reports = ProjectUpdater(
            with_existing=with_existing,
            with_read_only=with_read_only,
            add_settings=add_settings,
        ).update()
    lines = [line for report in reports for line in report.summary_lines()]
    for line in lines:
        click.echo(line)
    if any(r.commented_keys or r.commented_sections for r in reports):
        click.echo("Uncomment and edit the added settings that you need.")
    problems = sum(report.problem is not None for report in reports)
    if problems:
        raise click.ClickException(
            f"{problems} project file(s) could not be updated."
        )
    return bool(lines)


def run_server_update(updater: ServerUpdater, command: str):
    """Run a server YAML update and echo one report per file.

    Raises:
        click.ClickException: If ruamel.yaml is missing or the update fails.
    """
    try:
        with ruamel_install_hint(command):
            reports = updater.update()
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


def update_server_files(
    server: Sequence[str] = (), command: str = "", with_read_only: bool = False
):
    """Update existing server YAML files for this machine, and
    ``usersettings.yaml`` unless files are selected; see :func:`server`.
    Returns the per-file reports."""
    reports = run_server_update(
        ServerUpdater.for_this_machine(server, with_read_only=with_read_only),
        command or "chemsmart update server",
    )
    if not server:
        update_user_settings(with_read_only)
    return reports


def update_user_settings(with_read_only: bool = False):
    """Add missing settings to ``usersettings.yaml`` as comments and echo
    them; warn when that is not possible, as the settings are optional."""
    try:
        added = UserSettingsUpdater(with_read_only=with_read_only).update()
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
@click_read_only_option
def server(server: tuple[str, ...], with_read_only: bool):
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
    also added to it as comments. Read-only files are left out unless
    --with-read-only is given.

    \b
    Examples:
        chemsmart update server
        chemsmart update server -s SLURM -s PBS
    """
    update_server_files(server, "chemsmart update server", with_read_only)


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
