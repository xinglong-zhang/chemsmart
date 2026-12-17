import io
import json
import logging
import os
import platform
import shutil
import tempfile
from collections.abc import MutableMapping
from importlib import resources
from pathlib import Path

import click
import yaml

from chemsmart.utils.io import (
    update_powershell_profiles,
    update_shell_config,
    update_windows_env,
)
from chemsmart.utils.logger import create_logger

logger = logging.getLogger(__name__)

create_logger(debug=True, stream=True)


class Config:
    """
    Central configuration helper for chemsmart.

    The class is organised into five logical sections:

    1. **Template & destination paths** — where bundled templates live and
       where they are copied to (``~/.chemsmart``).
    2. **Conda detection** — locate the active conda installation via
       ``shutil.which`` (works on Linux, macOS, Git Bash and Conda
       PowerShell).
    3. **POSIX shell management** — detect the active shell (bash / zsh / sh)
       and return the correct rc file path and ``export`` lines.
    4. **Windows PowerShell management** — detect an Anaconda / Miniconda
       PowerShell session and write ``$env:PATH`` entries into the PS profile.
    5. **Windows registry management** — fallback for plain CMD sessions that
       have neither a POSIX shell nor PowerShell; persists PATH via the
       Windows registry.
    """

    # ------------------------------------------------------------------ #
    # 1. Template & destination paths                                       #
    # ------------------------------------------------------------------ #

    @property
    def chemsmart_template(self):
        """
        Return a Traversable pointing to the bundled ``.chemsmart`` template
        directory.

        Uses ``importlib.resources`` so that the path is resolved correctly
        after installation on Windows, macOS, and Linux alike.
        """
        return (
            resources.files("chemsmart.settings") / "templates" / ".chemsmart"
        )

    @property
    def chemsmart_dest(self):
        """Destination path for the user's ``.chemsmart`` configuration."""
        return Path.home() / ".chemsmart"

    @property
    def chemsmart_server(self):
        """Path to the ``server`` sub-directory of the user config."""
        return self.chemsmart_dest / "server"

    @property
    def chemsmart_gaussian(self):
        """Path to the ``gaussian`` sub-directory of the user config."""
        return self.chemsmart_dest / "gaussian"

    @property
    def chemsmart_orca(self):
        """Path to the ``orca`` sub-directory of the user config."""
        return self.chemsmart_dest / "orca"

    @property
    def chemsmart_pyscf(self):
        """Path to the ``pyscf`` sub-directory of the user config."""
        return self.chemsmart_dest / "pyscf"

    @property
    def chemsmart_usersettings(self):
        """Path to the main ``usersettings.yaml`` user configuration."""
        return self.chemsmart_dest / "usersettings.yaml"

    def configure_ccdc(self, folder=None, mogul_ini=None, licensing=None):
        """
        Create user settings if needed and configure the CCDC mapping.

        ``folder`` is the CCDC installation folder (e.g. ``~/CCDC``), which
        contains ``ccdc-software`` and ``ccdc-data``. The template's
        ``/path/to/CCDC`` placeholder is replaced by ``folder`` as plain
        text, leaving the rest of the file untouched (see
        :meth:`_fill_ccdc_placeholders`), so ``CSDHOME`` becomes
        ``<folder>/ccdc-software``. If ``CSDHOME`` holds no placeholder, it
        is set through a round-trip YAML load and dump.

        ``mogul_ini`` sets ``CCDC_MOGUL_INITIALISATION_FILE`` and
        ``licensing`` sets ``CCDC_LICENSING_CONFIGURATION``, each written
        uncommented after the live CCDC keys (see :meth:`_set_ccdc_key`).
        Without them, the template's commented lines are left as they are
        for manual editing.
        """
        from chemsmart.io.yaml import round_trip_yaml

        if folder is not None:
            folder = self._check_ccdc_folder(os.fspath(folder))
        if mogul_ini is not None and not os.path.isfile(
            os.path.expanduser(mogul_ini)
        ):
            raise FileNotFoundError(
                f"Mogul initialisation file not found: {mogul_ini}"
            )
        if licensing is not None:
            check_ccdc_licensing(licensing)
        explicit = {
            key: value
            for key, value in (
                ("CCDC_MOGUL_INITIALISATION_FILE", mogul_ini),
                ("CCDC_LICENSING_CONFIGURATION", licensing),
            )
            if value is not None
        }

        path = self.chemsmart_usersettings
        template = self.chemsmart_template / "usersettings.yaml"
        original = (path if path.exists() else template).read_text(
            encoding="utf-8"
        )
        parser = round_trip_yaml()
        parser.indent(mapping=2, sequence=4, offset=2)
        data = parser.load(original)
        if data is not None and not isinstance(data, MutableMapping):
            raise ValueError(f"{path} must contain a YAML mapping")

        section = data.get("CCDC") if data is not None else None
        invalid = section is not None and not isinstance(
            section, MutableMapping
        )
        if invalid or not section:
            # Copy only the template section. Never import example account
            # details or discard settings from an existing user's file.
            defaults = template.read_text(encoding="utf-8")
            if data is None:
                can_append = all(
                    not line.partition("#")[0].strip()
                    for line in original.splitlines()
                )
            else:
                can_append = (
                    "CCDC" not in data
                    and not data.fa.flow_style()
                    and not any(
                        line.startswith("...")
                        for line in original.splitlines()
                    )
                )
            if can_append:
                _, block, _ = self._ccdc_block(defaults)
                if original and not original.endswith("\n"):
                    original += "\n"
                original += "CCDC:\n" + block
            else:
                if data is None:
                    data = {}
                data["CCDC"] = parser.load(defaults)["CCDC"]
                output = io.StringIO()
                parser.dump(data, output)
                original = output.getvalue()
        elif folder is None and not explicit and path.exists():
            return

        before, block, after = self._ccdc_block(original)
        if block:
            if folder is not None:
                block = self._fill_ccdc_placeholders(block, folder)
            for key, value in explicit.items():
                block = self._set_ccdc_key(block, key, value)
            original = before + block + after

        # Validate the resulting YAML before writing. Use the parsed mapping
        # for flow-style settings and values edited by the user.
        data = parser.load(original)
        if folder is not None:
            explicit["CSDHOME"] = _ccdc_path(folder, "/ccdc-software")
        if any(data["CCDC"].get(k) != v for k, v in explicit.items()):
            data["CCDC"].update(explicit)
            output = io.StringIO()
            parser.dump(data, output)
            original = output.getvalue()

        if invalid:
            with tempfile.NamedTemporaryFile(
                dir=path.parent,
                prefix=path.name + ".",
                suffix=".bak",
                delete=False,
            ) as backup:
                backup.write(path.read_bytes())
            logger.warning(
                "Replaced a non-mapping CCDC setting with the template. "
                "Original settings saved in %s",
                backup.name,
            )
        self.chemsmart_dest.mkdir(parents=True, exist_ok=True)
        path.write_text(original, encoding="utf-8")

    @staticmethod
    def _check_ccdc_folder(folder):
        """
        Validate the installation and make relative paths independent of cwd.

        Raises:
            FileNotFoundError: If ``folder`` does not exist or has no
                ``ccdc-software`` folder, e.g. when the ``ccdc-software``
                folder itself is given instead of the folder containing it.
        """
        root = os.path.abspath(os.path.expanduser(folder))
        if not os.path.isdir(root):
            raise FileNotFoundError(f"CCDC folder not found: {root}")
        if not os.path.isdir(os.path.join(root, "ccdc-software")):
            hint = ""
            if os.path.basename(root) in ("ccdc-software", "ccdc-data"):
                hint = f"; use its parent folder {os.path.dirname(root)}"
            raise FileNotFoundError(
                f"No ccdc-software folder in {root}. Give the CCDC "
                "installation folder that contains ccdc-software and "
                f"ccdc-data, e.g. ~/CCDC{hint}"
            )
        if not os.path.isdir(os.path.join(root, "ccdc-data")):
            logger.warning(
                f"No ccdc-data folder in {root}; the commented CCDC data "
                "paths in ~/.chemsmart/usersettings.yaml point there, so "
                "edit them before uncommenting if your data lives "
                "elsewhere."
            )

        if os.path.isabs(os.path.expanduser(folder)):
            return folder
        return root

    @staticmethod
    def _ccdc_block(text):
        """Split around the body of a top-level block-style CCDC mapping."""
        lines = text.splitlines(keepends=True)
        for index, line in enumerate(lines):
            if line.partition("#")[0].rstrip() == "CCDC:":
                start = end = index + 1
                while end < len(lines) and (
                    lines[end].startswith((" ", "\t", "#"))
                    or not lines[end].strip()
                ):
                    end += 1
                return (
                    "".join(lines[:start]),
                    "".join(lines[start:end]),
                    "".join(lines[end:]),
                )
        # Flow-style and quoted keys are handled by the YAML parser.
        return text, "", ""

    @staticmethod
    def _fill_ccdc_placeholders(block, folder):
        """Fill plain path placeholders in live and commented CCDC keys."""
        from chemsmart.io.molecules.ccdc import CCDC_FOLDER_PLACEHOLDER

        lines = block.splitlines(keepends=True)
        for index, line in enumerate(lines):
            key, _, raw = line.partition(":")
            value = raw.strip()
            if value != CCDC_FOLDER_PLACEHOLDER and not value.startswith(
                CCDC_FOLDER_PLACEHOLDER + "/"
            ):
                continue
            if not key.strip().lstrip("#").strip().isidentifier():
                continue
            if any(char.isspace() or char == "#" for char in value):
                continue
            rest = value.removeprefix(CCDC_FOLDER_PLACEHOLDER)
            path = _ccdc_path(folder, rest)
            lines[index] = line.replace(value, _yaml_scalar(path), 1)
        return "".join(lines)

    @staticmethod
    def _set_ccdc_key(block, key, value):
        """Put an explicit value after live keys, before template comments."""
        lines = block.splitlines(keepends=True)
        indent = "  "
        for line in lines:
            if line.strip() and not line.lstrip().startswith("#"):
                indent = line[: len(line) - len(line.lstrip())]
                break
        lines = [
            line
            for line in lines
            if line.partition(":")[0].strip().removeprefix("#").strip() != key
        ]
        insert = 0
        while insert < len(lines) and lines[insert].startswith((" ", "\t")):
            insert += 1
        if insert and not lines[insert - 1].endswith("\n"):
            lines[insert - 1] += "\n"
        lines.insert(insert, f"{indent}{key}: {_yaml_scalar(value)}\n")
        return "".join(lines)

    @property
    def chemsmart_package_path(self):
        """Absolute path to the root of the chemsmart source/install tree."""
        chemsmart_path = Path(__file__).resolve().parent / ".." / ".."
        chemsmart_path = os.path.abspath(chemsmart_path)
        logger.debug(f"chemsmart package path: {chemsmart_path}")
        return chemsmart_path

    # ------------------------------------------------------------------ #
    # 2. Conda detection                                                    #
    # ------------------------------------------------------------------ #

    @property
    def conda_path(self):
        """
        Locate the ``conda`` executable via ``shutil.which``.

        Works on Linux, macOS, Windows Git Bash, and Anaconda / Miniconda
        PowerShell Prompt (all of which add conda to ``PATH``).

        Raises :class:`FileNotFoundError` if conda is not found.
        """
        conda_path = shutil.which("conda")
        if conda_path is None or not os.path.exists(conda_path):
            raise FileNotFoundError(
                "Conda not found in PATH. "
                "Ensure conda is installed and its 'Scripts' / 'bin' "
                "directory is on PATH."
            )
        return conda_path

    @property
    def conda_folder(self):
        """Root directory of the conda installation (parent of the directory containing the executable)."""
        return os.path.dirname(os.path.dirname(self.conda_path))

    def configure_conda_in_server_yaml(self) -> None:
        """
        Auto-detect the conda installation and update the placeholder
        ``~/miniconda3`` path in all server YAML files.

        Conda is located via :attr:`conda_folder`, which uses
        ``shutil.which("conda")`` and therefore works on all supported
        platforms — Linux, macOS, Windows Git Bash and Anaconda / Miniconda
        PowerShell Prompt.

        If conda cannot be found a helpful message is logged instead of
        raising an exception.
        """
        try:
            update_yaml_files(
                self.chemsmart_server, "~/miniconda3", self.conda_folder
            )
        except FileNotFoundError:
            logger.info(
                "Conda not found in PATH. "
                "Add conda to your PATH and re-run 'chemsmart config server', "
                "or update the conda path in ~/.chemsmart/server/*.yaml manually."
            )

    # ------------------------------------------------------------------ #
    # 3. POSIX shell management (bash / zsh / sh)                          #
    # ------------------------------------------------------------------ #

    @property
    def shell_config(self):
        """
        Return the shell startup file path for the active POSIX shell.

        Returns ``None`` on native Windows when no POSIX shell is active
        (i.e. the ``SHELL`` environment variable is not set).  On Windows
        Git Bash / MSYS2 the ``SHELL`` variable *is* set, so the shell rc
        file is managed exactly as on Linux / macOS.
        """
        if platform.system() == "Windows" and not os.environ.get("SHELL"):
            return None

        shell = os.environ.get("SHELL", "")
        # Use Path.stem to strip any .exe extension (e.g. /usr/bin/bash.exe
        # on some Windows Git Bash installations).
        shell_name = Path(shell).stem
        if shell_name == "bash":
            # Always target ~/.bashrc; update_shell_config creates it if absent.
            return Path.home() / ".bashrc"
        if shell_name == "zsh":
            return Path.home() / ".zshrc"
        return Path.home() / ".profile"

    @property
    def env_vars(self):
        """
        Unix-style ``export`` lines to append to the active shell rc file.

        Returns ``[]`` on native Windows (no POSIX shell active).  On
        Windows Git Bash / MSYS2 the Unix-style exports are returned so
        that the shell rc file is updated correctly.
        """
        if platform.system() == "Windows" and not os.environ.get("SHELL"):
            return []

        return [
            f'export PATH="{self.chemsmart_package_path}:$PATH"',
            f'export PATH="{self.chemsmart_package_path}/chemsmart/cli:$PATH"',
            f'export PATH="{self.chemsmart_package_path}/chemsmart/scripts:'
            f'$PATH"',
            f'export PYTHONPATH="{self.chemsmart_package_path}:$PYTHONPATH"',
        ]

    def _update_shell_config(self, shell_file: Path) -> None:
        """
        Append chemsmart ``export`` lines to *shell_file* (idempotent).

        Delegates to :func:`chemsmart.utils.io.update_shell_config`.
        """
        update_shell_config(shell_file, self.env_vars)

    # ------------------------------------------------------------------ #
    # 4. Windows PowerShell management                                      #
    # ------------------------------------------------------------------ #

    @property
    def powershell_profiles(self):
        """
        Return profile paths to update when running inside a PowerShell
        session (e.g. Anaconda / Miniconda PowerShell Prompt).

        PowerShell is detected via the ``PSModulePath`` environment variable,
        which is always set by PowerShell regardless of how it was launched.

        Both Windows PowerShell 5.x and PowerShell 7+ profile paths are
        returned so the update works across both versions.

        Returns ``[]`` on non-Windows platforms or outside a PowerShell
        session.
        """
        if platform.system() != "Windows":
            return []
        if not os.environ.get("PSModulePath"):
            return []
        home = Path.home()
        return [
            # Windows PowerShell 5.x (Anaconda/Miniconda default)
            home
            / "Documents"
            / "WindowsPowerShell"
            / "Microsoft.PowerShell_profile.ps1",
            # PowerShell 7+
            home
            / "Documents"
            / "PowerShell"
            / "Microsoft.PowerShell_profile.ps1",
        ]

    @property
    def ps_env_vars(self):
        """
        PowerShell profile lines written by ``make configure``.

        Returns a ``$env:PYTHONPATH`` line for editable installs and a
        ``Set-Alias`` declaration that maps the bare ``chemsmart`` command to
        ``chemsmart.exe``.

        .. note::
            We use ``Set-Alias`` rather than adding directories to
            ``$env:PATH`` or defining a ``function`` wrapper.

            * PowerShell resolves **aliases before functions and before
              external commands**, so the alias will win even if a bare
              ``chemsmart`` POSIX script is present somewhere on ``PATH``
              (e.g. in ``chemsmart/cli/`` from a development install).
            * Calling ``chemsmart.exe`` directly avoids the Windows "Open
              with" popup that appears when PowerShell tries to execute a
              file with no recognised extension.
            * ``chemsmart.exe`` is always present in the active conda
              environment's ``Scripts/`` directory after a successful
              ``pip install``.
        """
        pkg_path = str(self.chemsmart_package_path)
        return [
            f'$env:PYTHONPATH = "{pkg_path};$env:PYTHONPATH"',
            "Set-Alias -Name chemsmart -Value chemsmart.exe",
        ]

    def _update_powershell_profiles(self, profiles) -> None:
        """
        Write chemsmart initialisation lines to each PowerShell profile,
        replacing any previously written block.

        Delegates to :func:`chemsmart.utils.io.update_powershell_profiles`.
        """
        update_powershell_profiles(profiles, self.ps_env_vars)

    # ------------------------------------------------------------------ #
    # 5. Windows registry management (CMD / plain Windows fallback)         #
    # ------------------------------------------------------------------ #

    def _update_windows_env(self) -> None:
        """
        Add chemsmart paths to the Windows user PATH and PYTHONPATH via
        the registry.

        This is the fallback for plain CMD sessions that have neither a
        POSIX shell (Git Bash) nor an active PowerShell session.
        Delegates to :func:`chemsmart.utils.io.update_windows_env`.
        """
        pkg_path = str(self.chemsmart_package_path)
        paths_to_add = [
            pkg_path,
            str(Path(self.chemsmart_package_path) / "chemsmart" / "cli"),
            str(Path(self.chemsmart_package_path) / "chemsmart" / "scripts"),
        ]
        update_windows_env(paths_to_add, pkg_path)

    # ------------------------------------------------------------------ #
    # High-level orchestration                                              #
    # ------------------------------------------------------------------ #

    def configure_paths_interactively(self) -> None:
        """Interactively prompt for optional software folder paths.

        Prompts the user for the Gaussian g16, ORCA, NCIPLOT, and customized
        scratch folders, and the CCDC installation folder (filled into
        ``usersettings.yaml``, as by ``chemsmart config ccdc -f``).
        Pressing Enter skips a prompt.

        Uses :func:`click.prompt` so the prompts work correctly on all
        platforms — Linux, macOS, Windows Git Bash, and Conda PowerShell —
        without any shell-specific ``read`` syntax in the Makefile.
        """

        def ask(label):
            try:
                return click.prompt(
                    f"  {label}", default="", show_default=False
                ).strip()
            except (click.exceptions.Abort, EOFError):
                return ""

        click.echo(
            "\nConfigure optional software and scratch paths "
            "(press Enter to skip each):"
        )
        for sw_name, placeholder, label in [
            ("Gaussian g16", "~/bin/g16", "Gaussian g16 folder"),
            ("ORCA", "~/bin/orca_6_0_0", "ORCA folder"),
            ("NCIPLOT", "~/bin/nciplot", "NCIPLOT folder"),
            ("scratch", "~/scratch", "SCRATCH folder"),
        ]:
            folder = ask(label)
            if folder:
                update_yaml_files(self.chemsmart_server, placeholder, folder)
                logger.info(f"Configured {sw_name} with folder: {folder}")
            else:
                logger.info(f"Skipping {sw_name} configuration.")

        folder = ask("CCDC installation folder, e.g. ~/CCDC")
        if not folder:
            logger.info("Skipping CCDC configuration.")
            return
        try:
            self.configure_ccdc(folder)
        except FileNotFoundError as e:
            # Do not abort the installation; CCDC can be set up later.
            logger.warning(
                f"{e}. Skipping CCDC configuration; run "
                "`chemsmart config ccdc --folder <CCDC_FOLDER>` "
                "later."
            )
        else:
            logger.info(f"Configured CCDC with folder: {folder}")

    def setup_environment(self):
        """
        Copy bundled templates to ``~/.chemsmart`` and register the
        ``chemsmart`` command in the active shell environment.

        Dispatch logic:

        * **POSIX shell** (Linux, macOS, Git Bash on Windows): append
          ``export`` lines to the shell rc file (``~/.bashrc``,
          ``~/.zshrc``, …).
        * **Windows PowerShell** (Anaconda / Miniconda PS Prompt, detected
          via ``PSModulePath``): write a ``Set-Alias`` declaration and
          ``$env:PYTHONPATH`` line to the PS profile, replacing any
          previous chemsmart block.
        * **Windows CMD / other**: update PATH / PYTHONPATH in the Windows
          user registry.
        """
        # -- Copy templates -----------------------------------------------
        if not self.chemsmart_dest.exists():
            with resources.as_file(self.chemsmart_template) as src_dir:
                shutil.copytree(src_dir, self.chemsmart_dest)
            logger.info(f"Copied templates to {self.chemsmart_dest}")
        else:
            logger.info(
                f"Config directory already exists: {self.chemsmart_dest}"
            )

        # -- Register chemsmart in the active shell environment -----------
        shell_file = self.shell_config
        if shell_file is not None:
            # POSIX shell (Linux / macOS / Git Bash on Windows)
            self._update_shell_config(shell_file)
            return

        ps_profiles = self.powershell_profiles
        if ps_profiles:
            # Anaconda / Miniconda PowerShell Prompt
            self._update_powershell_profiles(ps_profiles)
        else:
            # Plain CMD or other Windows environment — use the registry
            self._update_windows_env()
            logger.info(
                "Environment variables updated in the Windows registry.\n"
                "Please restart your terminal for the changes to take "
                "effect.\n"
                "To refresh PATH in the current PowerShell session, run:\n"
                "  $env:PATH = "
                "[System.Environment]::GetEnvironmentVariable("
                "'PATH', 'Machine') + ';' + "
                "[System.Environment]::GetEnvironmentVariable("
                "'PATH', 'User')"
            )


def check_ccdc_licensing(value):
    """
    Check a ``CCDC_LICENSING_CONFIGURATION`` value.

    CCDC accepts ``la-code;<ACTIVATION-KEY>`` (node-locked key) or
    ``lf-server;<http://SERVER-NAME:PORT>`` (licence server).

    Raises:
        ValueError: if ``value`` has neither form, or still holds the
            template's ``SERVER-NAME:PORT``.
    """
    kind, _, setting = str(value).partition(";")
    if kind not in ("la-code", "lf-server") or not setting.strip():
        raise ValueError(
            "CCDC licensing configuration must be "
            "'la-code;<ACTIVATION-KEY>' or 'lf-server;http://SERVER:PORT'."
        )
    if "SERVER-NAME:PORT" in setting:
        raise ValueError(
            "Replace SERVER-NAME:PORT with your licence server, e.g. "
            "'lf-server;http://licence.example.org:8090'"
        )


def _ccdc_path(folder, rest):
    """Join the CCDC installation ``folder`` and a ``/``-led ``rest``."""
    return (folder.rstrip("/\\") or folder) + rest


def _yaml_scalar(value):
    """
    Return ``value`` as a YAML scalar for one ``key: value`` line.

    The value is written plain when YAML reads it back unchanged (e.g.
    ``/Applications/CCDC`` or ``C:\\Program Files\\CCDC``), otherwise
    single-quoted with embedded quotes doubled.
    """
    try:
        if yaml.safe_load(f"key: {value}") == {"key": value}:
            return value
    except yaml.YAMLError:
        pass
    return "'" + value.replace("'", "''") + "'"


def update_yaml_files(target_directory, value_in_file, user_value):
    """
    Update YAML files in ~/.chemsmart/server to replace value_in_file
    with the provided user_value.
    """
    target_dir = Path.home() / ".chemsmart" / target_directory
    if not target_dir.exists():
        logger.info(f"Server directory not found: {target_dir}")
        return

    for yaml_file in target_dir.glob("*.yaml"):
        logger.info(f"Processing YAML file: {yaml_file}")
        new_lines = []
        with open(yaml_file, "r") as f:
            lines = f.readlines()
            for line in lines:
                if value_in_file in line:
                    updated_line = line.replace(value_in_file, user_value)
                    new_lines.append(updated_line)
                else:
                    new_lines.append(line)

        with open(yaml_file, "w") as g:
            g.writelines(new_lines)
        logger.info(f"Updated YAML file: {yaml_file}")


def add_lines_in_yaml_files(
    target_directory, lines_in_positions, lines_to_add, prepend_string=""
):
    """
    Add lines (lines_to_add) to at specific positions after given lines
    (lines_in_positions) in all yaml files in a target directory.
    """
    if not target_directory.exists():
        logger.info(f"Target directory not found: {target_directory}")
        return

    for yaml_file in target_directory.glob("*.yaml"):
        logger.info(f"Processing YAML file: {yaml_file}")
        try:
            with open(yaml_file, "r") as f:
                yaml_content = f.readlines()  # Read file line by line

            updated_content = []
            skip_addition = (
                False  # To ensure lines are not added multiple times
            )

            for line in yaml_content:
                updated_content.append(line)

                # Check if the current line matches any line in
                # `lines_in_positions`
                if any(pos_line in line for pos_line in lines_in_positions):
                    if not skip_addition:  # Avoid duplicate additions
                        for new_line in lines_to_add:
                            updated_content.append(
                                prepend_string + new_line + "\n"
                            )
                        skip_addition = True  # Set to true after adding lines

            # Write back the updated content
            with open(yaml_file, "w") as f:
                for line in updated_content:
                    f.write(line)
                # f.writelines(updated_content)
            logger.info(f"Updated YAML file: {yaml_file}")

        except yaml.YAMLError as e:
            logger.info(f"Error reading {yaml_file}: {e}")
        except Exception as e:
            logger.error(f"Unexpected error while processing {yaml_file}: {e}")


def set_program_exefolder(target_directory, program, folder):
    """Set one program's ``EXEFOLDER`` without rewriting the YAML document.

    Server templates intentionally keep PySCF's interpreter optional and
    commented.  This line-oriented update activates or replaces only the
    requested program field, preserving comments and block-scalar commands in
    the rest of each server file. A file without a block for the program, such
    as one created before PySCF support, gains one at the end.
    """
    if not target_directory.exists():
        logger.info(f"Target directory not found: {target_directory}")
        return

    rendered_folder = json.dumps(str(folder))
    program_header = f"{str(program).upper()}:"
    for yaml_file in target_directory.glob("*.yaml"):
        lines = yaml_file.read_text().splitlines(keepends=True)
        updated = []
        in_program = False
        field_written = False

        for line in lines:
            stripped = line.strip()
            is_top_level = bool(stripped) and not line[0].isspace()
            if stripped == program_header and is_top_level:
                in_program = True
                updated.append(line)
                continue

            if in_program and is_top_level and not stripped.startswith("#"):
                if not field_written:
                    updated.append(f"    EXEFOLDER: {rendered_folder}\n")
                    field_written = True
                in_program = False

            if in_program and stripped in {
                "EXEFOLDER:",
                "# EXEFOLDER:",
            }:
                # A value-less field is unusual but still replaceable.
                updated.append(f"    EXEFOLDER: {rendered_folder}\n")
                field_written = True
                continue
            if in_program and (
                stripped.startswith("EXEFOLDER:")
                or stripped.startswith("# EXEFOLDER:")
            ):
                updated.append(f"    EXEFOLDER: {rendered_folder}\n")
                field_written = True
                continue
            updated.append(line)

        if not field_written:
            # Either the block is last in the file or it is absent entirely.
            if not in_program:
                if updated and not updated[-1].endswith("\n"):
                    updated[-1] += "\n"
                updated.append(f"\n{program_header}\n")
            updated.append(f"    EXEFOLDER: {rendered_folder}\n")
        yaml_file.write_text("".join(updated))
        logger.info(
            f"Configured {program_header[:-1]} EXEFOLDER in {yaml_file}"
        )


@click.group(name="config", invoke_without_command=True)
@click.pass_context
def config(ctx):
    """Set up configuration files and environment variables."""
    cfg = Config()
    ctx.ensure_object(
        dict
    )  # Initialize the Click context object if not already initialized
    ctx.obj["cfg"] = cfg
    if ctx.invoked_subcommand is None:
        # Run the default environment setup when no subcommand is provided
        cfg.setup_environment()
        cfg.configure_paths_interactively()


@config.command()
@click.pass_context
def server(ctx):
    """
    Configure server settings in ~/.chemsmart/server/*.yaml files.

    Adds conda environment variables after the lines:
    EXTRA_COMMANDS: |
    # extra commands to activate chemsmart environment in submission script
    in the *.yaml file.

    Conda is auto-detected via ``which conda`` (works on Linux, macOS,
    Windows Git Bash and Anaconda / Miniconda PowerShell Prompt).  If
    conda is not found a helpful message is logged.

    Examples:
        chemsmart config server
    """
    cfg = ctx.obj["cfg"]
    logger.info("Configuring servers in ~/.chemsmart/server/*yaml files.")
    add_lines_in_yaml_files(
        cfg.chemsmart_server,
        [
            "#extra commands to activate chemsmart environment in "
            "submission script"
        ],
        cfg.env_vars,
        prepend_string=" " * 8,
    )

    # Auto-detect conda and update server YAML files.
    cfg.configure_conda_in_server_yaml()


@config.command()
@click.pass_context
@click.option(
    "-f",
    "--folder",
    type=str,
    required=True,
    help="Path to the Gaussian g16 folder.",
)
def gaussian(ctx, folder):
    """
    Configure paths to the g16 folder.

    Replaces '~/bin/g16' with the specified folder in YAML files.

    Examples:
        chemsmart config gaussian --folder <G16FOLDER>
    """
    cfg = ctx.obj["cfg"]
    if "~" in folder:
        g16_folder = os.path.expanduser(folder)
        assert os.path.exists(
            os.path.abspath(g16_folder)
        ), f"Gaussian folder not found: {g16_folder}"
    logger.info(f"Configuring Gaussian with folder: {folder}")
    update_yaml_files(cfg.chemsmart_server, "~/bin/g16", folder)


@config.command()
@click.pass_context
@click.option(
    "-f",
    "--folder",
    type=str,
    required=True,
    help="Path to the ORCA folder.",
)
def orca(ctx, folder):
    """
    Configure paths to the ORCA folder.

    Replaces '~/bin/orca' with the specified folder in YAML files.

    Examples:
        chemsmart config orca --folder <ORCAFOLDER>
    """
    cfg = ctx.obj["cfg"]
    if "~" in folder:
        orca_folder = os.path.expanduser(folder)
        assert os.path.exists(
            os.path.abspath(orca_folder)
        ), f"ORCA folder not found: {orca_folder}"
    logger.info(f"Configuring ORCA with folder: {folder}")
    update_yaml_files(cfg.chemsmart_server, "~/bin/orca_6_0_0", folder)


@config.command()
@click.pass_context
@click.option(
    "-f",
    "--folder",
    type=click.Path(file_okay=False, path_type=Path),
    required=True,
    help="Path to the bin/ directory whose python owns PySCF.",
)
def pyscf(ctx, folder):
    """Configure the Python interpreter used for PySCF jobs.

    ``FOLDER`` names an environment's ``bin/`` directory, for example
    ``~/miniconda3/envs/pyscf-gpu/bin``.  PySCF itself is never installed or
    imported by this command.
    """
    cfg = ctx.obj["cfg"]
    folder = Path(folder).expanduser()
    if not folder.is_dir():
        raise click.BadParameter(f"PySCF bin directory not found: {folder}")
    if not (
        folder / ("python.exe" if platform.system() == "Windows" else "python")
    ).exists():
        raise click.BadParameter(
            f"No Python interpreter found in PySCF bin directory: {folder}"
        )
    set_program_exefolder(cfg.chemsmart_server, "PYSCF", folder)


@config.command()
@click.pass_context
@click.option(
    "-f",
    "--folder",
    type=str,
    required=True,
    help="Path to the NCIPLOT folder.",
)
def nciplot(ctx, folder):
    """
    Configure paths to the NCIPLOT folder.

    Replaces '~/bin/nciplot' with the specified folder in YAML files.

    Examples:
        chemsmart config nciplot --folder <NCIPLOTFOLDER>
    """
    cfg = ctx.obj["cfg"]
    if "~" in folder:
        nciplot_folder = os.path.expanduser(folder)
        assert os.path.exists(
            os.path.abspath(nciplot_folder)
        ), f"NCIPLOT folder not found: {nciplot_folder}"
    logger.info(f"Configuring NCIPLOT with folder: {folder}")
    update_yaml_files(cfg.chemsmart_server, "~/bin/nciplot", folder)


@config.command()
@click.pass_context
@click.option(
    "-f",
    "--folder",
    type=str,
    required=True,
    help="Path to the Scratch folder.",
)
def scratch(ctx, folder):
    """
    Configure paths to the Scratch folder.
    Replaces '~/scratch' with the specified folder in YAML files.

    Examples:
        chemsmart config scratch --folder <SCRATCHFOLDER>
    """
    cfg = ctx.obj["cfg"]
    if "~" in folder:
        scratch_folder = os.path.expanduser(folder)
        assert os.path.exists(os.path.abspath(scratch_folder)), (
            f"SCRATCH folder not found: {scratch_folder}.\n"
            f"You may set up scratch folder in home directory by creating a symbolic link via:\n"
            f"`ln -s /path/to/your/scratch ~/scratch`"
        )
    logger.info(f"Configuring SCRATCH with folder: {folder}")
    update_yaml_files(cfg.chemsmart_server, "~/scratch", folder)


@config.command()
@click.pass_context
@click.option(
    "-f",
    "--folder",
    type=str,
    default=None,
    help="Path to the CCDC installation folder containing ccdc-software "
    "and ccdc-data, e.g. ~/CCDC.",
)
@click.option(
    "-m",
    "--mogul-ini",
    type=click.Path(exists=True, dir_okay=False, resolve_path=True),
    default=None,
    help="Path to ccdc/parameter_files/mogul.ini of the CSD Python API, "
    "set as CCDC_MOGUL_INITIALISATION_FILE (the API may be installed in a "
    "different Python environment). If omitted, the commented template "
    "line is kept for manual editing.",
)
@click.option(
    "-l",
    "--licensing",
    type=str,
    default=None,
    help="CCDC_LICENSING_CONFIGURATION for a standalone CSD Python API: "
    "'la-code;<ACTIVATION-KEY>' or 'lf-server;http://SERVER:PORT'. If "
    "omitted, the commented template line is kept for manual editing.",
)
def ccdc(ctx, folder, mogul_ini, licensing):
    """
    Configure the environment for the licensed CSD Python API.

    Creates ~/.chemsmart/usersettings.yaml from the bundled template if
    it does not exist. Without --folder, restore missing or invalid CCDC
    settings from the template and keep existing paths. Non-mapping values
    are backed up before replacement. With --folder, set CSDHOME to
    <folder>/ccdc-software.

    Note that using CCDC deposition numbers additionally requires the
    csd-python-api package to be installed in the Python environment
    running CHEMSMART, and an activated CSD licence.

    CCDC_MOGUL_INITIALISATION_FILE (--mogul-ini) and
    CCDC_LICENSING_CONFIGURATION (--licensing) are uncommented and set
    only if given; otherwise their commented template lines are kept.

    Examples:
        chemsmart config ccdc
        chemsmart config ccdc --folder <CCDC_FOLDER>
        chemsmart config ccdc --folder <CCDC_FOLDER> --mogul-ini <MOGUL_INI>
        chemsmart config ccdc --folder <CCDC_FOLDER> \\
            --licensing "lf-server;http://SERVER:PORT"
    """
    cfg = ctx.obj["cfg"]
    if licensing is not None:
        try:
            check_ccdc_licensing(licensing)
        except ValueError as e:
            raise click.BadParameter(str(e), param_hint="'-l' / '--licensing'")
    try:
        cfg.configure_ccdc(folder, mogul_ini=mogul_ini, licensing=licensing)
    except FileNotFoundError as e:
        raise click.BadParameter(str(e), param_hint="'-f' / '--folder'")
    usersettings = cfg.chemsmart_usersettings

    logger.info(
        "To use CCDC deposition numbers, install and activate the "
        "*licensed* CSD Python API (csd-python-api) in the Python "
        "environment running CHEMSMART. If your CSD installation needs "
        "environment variables, edit the CCDC section in "
        f"{usersettings}; see https://downloads.ccdc.cam.ac.uk/"
        "documentation/API/installation_notes.html"
    )


config.add_command(server)
config.add_command(gaussian)
config.add_command(orca)
config.add_command(pyscf)
config.add_command(nciplot)
config.add_command(scratch)
config.add_command(ccdc)

if __name__ == "__main__":
    config()
