import io
import json
import logging
import os
import platform
import re
import shutil
import sys
from collections.abc import MutableMapping
from importlib import resources
from pathlib import Path

import click
import yaml

from chemsmart.settings.user import CHEMSMARTUserSettings
from chemsmart.utils.io import (
    update_powershell_profiles,
    update_shell_config,
    update_windows_env,
)
from chemsmart.utils.logger import create_logger
from chemsmart.utils.repattern import (
    ccdc_any_key_line_pattern,
    ccdc_block_header_pattern,
    ccdc_commented_key_line_pattern,
    ccdc_key_line_pattern,
    ccdc_live_key_line_pattern,
    ccdc_placeholder_line_pattern,
)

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
        """The user's CHEMSMART configuration directory: ``CHEMSMART_CONFIG_DIR``
        when set, else ``~/.chemsmart`` (see
        :meth:`CHEMSMARTUserSettings.resolve_config_dir`), so that
        ``chemsmart config`` and ``chemsmart update`` use the same folder."""
        return Path(CHEMSMARTUserSettings.resolve_config_dir())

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
        contains ``ccdc-software`` and ``ccdc-data``. With it, template
        lines missing from the ``CCDC`` block are added first (commented as
        in the template, see :meth:`_add_template_ccdc_lines`); then every
        ``/path/to/CCDC`` placeholder in the block is replaced by ``folder``
        (see :meth:`_fill_ccdc_placeholders`) and ``CSDHOME`` is set to
        ``<folder>/ccdc-software``. Filled paths that do not exist are
        reported. The rest of the file is kept as it is.

        ``mogul_ini`` sets ``CCDC_MOGUL_INITIALISATION_FILE`` and
        ``licensing`` sets ``CCDC_LICENSING_CONFIGURATION``, each written
        uncommented after the live CCDC keys (see :meth:`_set_ccdc_key`).
        Without them, the template's commented lines are left as they are
        for manual editing.

        Raises:
            ValueError: If the settings file, or its ``CCDC`` section, is
                not a YAML mapping.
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
        template = (self.chemsmart_template / "usersettings.yaml").read_text(
            encoding="utf-8"
        )
        original = (
            path.read_text(encoding="utf-8") if path.exists() else template
        )
        parser = round_trip_yaml()
        # Match the template's 2-space indent, so that uncommenting one of
        # its commented CCDC variables below CSDHOME keeps the YAML valid.
        parser.indent(mapping=2, sequence=4, offset=2)
        data = parser.load(original)
        if data is None:
            data = {}
        if not isinstance(data, MutableMapping):
            raise ValueError(f"{path} must contain a YAML mapping")
        if data.get("CCDC") is not None and not isinstance(
            data["CCDC"], MutableMapping
        ):
            raise ValueError(f"CCDC in {path} must be a YAML mapping")

        text = original
        if folder is not None and "CCDC" not in data:
            # No CCDC section yet: start from the template's.
            if text and not text.endswith("\n"):
                text += "\n"
            text += "CCDC:\n" + self._ccdc_block(template)[1]
        if self._ccdc_block(text) is not None:
            if folder is not None:
                text = self._add_template_ccdc_lines(text, template)
                text, missing = self._fill_ccdc_placeholders(text, folder)
                text = self._set_ccdc_key(
                    text, "CSDHOME", _ccdc_path(folder, "/ccdc-software")
                )
                if missing:
                    logger.warning(
                        "These CCDC paths do not exist, so they are left "
                        "commented in ~/.chemsmart/usersettings.yaml; edit "
                        "and uncomment them if your installation needs "
                        "them: "
                        + "; ".join(f"{k}: {v}" for k, v in missing.items())
                    )
            for key, value in explicit.items():
                text = self._set_ccdc_key(text, key, value)
            if text != original or not path.exists():
                self.chemsmart_dest.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding="utf-8")
            return

        # No block-style CCDC section (missing, or a flow-style mapping such
        # as ``CCDC: {CSDHOME: ...}``): set the keys through YAML.
        if data.get("CCDC") is None:
            data["CCDC"] = {}
        if folder is not None:
            data["CCDC"]["CSDHOME"] = _ccdc_path(folder, "/ccdc-software")
        for key, value in explicit.items():
            data["CCDC"][key] = value
        output = io.StringIO()
        parser.dump(data, output)
        self.chemsmart_dest.mkdir(parents=True, exist_ok=True)
        path.write_text(output.getvalue(), encoding="utf-8")

    @staticmethod
    def _check_ccdc_folder(folder):
        """
        Check that ``folder`` is a CCDC installation folder.

        Returns:
            str: The folder to save. A relative path is made absolute, so
                the saved settings work from any working directory; an
                absolute or ``~`` path is kept as given.

        Raises:
            FileNotFoundError: If ``folder`` is not a directory or has no
                ``ccdc-software`` directory, e.g. when the ``ccdc-software``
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
        """
        Split ``text`` around the body of its top-level ``CCDC:`` block.

        The body is the run of indented, commented or blank lines after a
        block-style ``CCDC:`` line.

        Returns:
            tuple or None: ``(before, body, after)`` strings that join back
                to ``text`` (with a final newline added if it was missing),
                or None if ``text`` has no block-style ``CCDC:`` line, e.g.
                a flow-style ``CCDC: {...}`` mapping.
        """
        if text and not text.endswith("\n"):
            text += "\n"
        lines = text.splitlines(keepends=True)
        header = re.compile(ccdc_block_header_pattern)
        start = next(
            (n for n, line in enumerate(lines) if header.match(line.rstrip())),
            None,
        )
        if start is None:
            return None
        end = start + 1
        while end < len(lines) and (
            lines[end].startswith((" ", "\t", "#")) or not lines[end].strip()
        ):
            end += 1
        return (
            "".join(lines[: start + 1]),
            "".join(lines[start + 1 : end]),
            "".join(lines[end:]),
        )

    @classmethod
    def _add_template_ccdc_lines(cls, text, template):
        """
        Add the template's ``CCDC`` lines whose keys are missing from the
        ``CCDC`` block of ``text``.

        Settings written before the template listed the optional CCDC
        variables have a ``CCDC`` block without them, so ``--folder`` would
        have nothing to fill. Each missing line is copied as in the template,
        commented or not, using the block's indentation: live lines after
        the block's live keys, commented lines at the end of the block.
        Keys already present, commented or not, are left alone.

        Returns:
            str: ``text`` with the missing lines added.
        """
        key_line = re.compile(ccdc_key_line_pattern)
        before, body, after = cls._ccdc_block(text)
        lines = body.splitlines(keepends=True)
        present = {
            match.group(2)
            for match in map(key_line.match, lines)
            if match is not None
        }
        blank = []
        while lines and not lines[-1].strip():
            blank.insert(0, lines.pop())
        indent = next(
            (
                line[: len(line) - len(line.lstrip())]
                for line in lines
                if line.strip() and line.startswith((" ", "\t"))
            ),
            "  ",
        )
        live = 0
        while live < len(lines) and lines[live].startswith((" ", "\t")):
            live += 1

        added_live, added_commented = [], []
        for line in cls._ccdc_block(template)[1].splitlines(keepends=True):
            match = key_line.match(line)
            if match is None or match.group(2) in present:
                continue
            new = match.group(1) + indent + line[match.start(2) :]
            if match.group(1):
                added_commented.append(new)
            else:
                added_live.append(new)
        lines = lines[:live] + added_live + lines[live:] + added_commented
        return before + "".join(lines + blank) + after

    @classmethod
    def _fill_ccdc_placeholders(cls, text, folder):
        """
        Replace the template's ``/path/to/CCDC`` placeholder in the
        ``CCDC`` block of ``text``, which must have a block-style ``CCDC:``
        section.

        In every ``KEY: value`` line of the block, commented or not, a value
        starting with ``/path/to/CCDC`` gets ``folder`` in its place, e.g.
        ``/path/to/CCDC/ccdc-software/gold/GOLD`` becomes
        ``<folder>/ccdc-software/gold/GOLD``. A commented line is
        uncommented if its new path exists, so the variable is exported;
        otherwise it stays commented, since exporting a nonexistent path
        would override the CSD Python API's own defaults. Lines a previous
        run filled with the same ``folder`` are checked again, so a re-run
        after installing a component uncomments its line. Lines outside the
        block are left alone.

        Returns:
            tuple: ``(text, missing)``, where ``missing`` maps each filled
                key whose path does not exist to that path.
        """
        from chemsmart.io.molecules.ccdc import CCDC_FOLDER_PLACEHOLDER

        before, body, after = cls._ccdc_block(text)
        # Also match lines a previous run already filled with this folder,
        # so a re-run uncomments those whose path now exists.
        roots = (CCDC_FOLDER_PLACEHOLDER, folder.rstrip("/\\") or folder)
        line = re.compile(
            ccdc_placeholder_line_pattern.format(
                placeholder="(?:" + "|".join(map(re.escape, roots)) + ")"
            ),
            re.MULTILINE,
        )
        indent = next(
            (
                body_line[: len(body_line) - len(body_line.lstrip())]
                for body_line in body.splitlines()
                if body_line.strip() and body_line.startswith((" ", "\t"))
            ),
            "  ",
        )
        missing = {}

        def fill(match):
            lead = match.group("lead")
            value = _ccdc_path(folder, match.group("rest") or "")
            if not os.path.exists(os.path.expanduser(value)):
                missing[match.group("key")] = value
            elif lead.startswith("#"):
                lead = indent + lead.lstrip("#").lstrip()
            return lead + _yaml_scalar(value)

        return before + line.sub(fill, body) + after, missing

    @classmethod
    def _set_ccdc_key(cls, text, key, value):
        """
        Write ``<key>: <value>`` uncommented in the ``CCDC`` block of
        ``text``.

        Used for values only the user can give, such as
        ``CCDC_MOGUL_INITIALISATION_FILE`` (``mogul.ini`` ships in the
        ``ccdc`` package of whichever Python holds the CSD Python API, which
        need not be CHEMSMART's) and ``CCDC_LICENSING_CONFIGURATION``, and
        for ``CSDHOME``. A live ``key`` line is replaced where it stands;
        otherwise the new line is placed after the block's live keys and
        before its first commented line, with the indentation of those keys
        (two spaces if there are none). Commented ``key`` lines are removed.
        The rest of ``text`` is kept as it is.

        ``text`` must have a block-style ``CCDC:`` section.

        Returns:
            str: ``text`` with the key set.
        """
        before, body, after = cls._ccdc_block(text)
        new_value = _yaml_scalar(value)
        live_line = re.compile(
            ccdc_live_key_line_pattern.format(key=re.escape(key))
        )
        lines = body.splitlines(keepends=True)
        for n, line in enumerate(lines):
            match = live_line.match(line)
            if match:
                lines[n] = f"{match.group('indent')}{key}: {new_value}\n"
                commented = re.compile(
                    ccdc_commented_key_line_pattern.format(key=re.escape(key))
                )
                lines = [line for line in lines if not commented.match(line)]
                return before + "".join(lines) + after
        existing = re.compile(
            ccdc_any_key_line_pattern.format(key=re.escape(key))
        )
        lines = [line for line in lines if not existing.match(line)]
        indent = next(
            (
                line[: len(line) - len(line.lstrip())]
                for line in lines
                if line.strip() and line.startswith((" ", "\t"))
            ),
            "  ",
        )
        insert = 0
        while insert < len(lines) and lines[insert].startswith((" ", "\t")):
            insert += 1
        lines.insert(insert, f"{indent}{key}: {new_value}\n")
        return before + "".join(lines) + after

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
        """
        Root directory of the conda installation, e.g. ``~/miniconda3``,
        ``~/anaconda3`` or ``/opt/conda``.

        Found, in order, from:

        1. the ``conda`` executable on ``PATH`` (:attr:`conda_path`);
        2. ``$CONDA_EXE``, set by ``conda activate`` even where conda's
           own directory is not on ``PATH``;
        3. the Python running chemsmart, when it belongs to a conda
           environment (``sys.prefix`` holds ``conda-meta``): the root is
           ``sys.prefix`` itself for ``base``, or two levels up for
           ``<root>/envs/<name>``.

        Raises :class:`FileNotFoundError` if none of them finds conda.
        """
        try:
            return os.path.dirname(os.path.dirname(self.conda_path))
        except FileNotFoundError:
            pass

        conda_exe = os.environ.get("CONDA_EXE")
        if conda_exe and os.path.exists(conda_exe):
            return os.path.dirname(os.path.dirname(conda_exe))

        prefix = Path(sys.prefix)
        if (prefix / "conda-meta").is_dir():
            root = (
                prefix.parent.parent
                if prefix.parent.name == "envs"
                else prefix
            )
            return str(root)

        raise FileNotFoundError(
            "Conda not found in PATH, $CONDA_EXE or the running Python "
            "environment."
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

    def _add_missing_templates(self) -> None:
        """Copy packaged templates missing from an existing ``~/.chemsmart``.

        Program project folders gain the packaged project files they lack
        (see :class:`chemsmart.cli.update.ProjectUpdater`). A missing
        ``server`` folder is set up by :meth:`setup_server_folder`. Every
        other top-level template entry still absent -- ``usersettings.yaml``,
        or a folder added in a later release -- is copied whole. Existing
        files are never overwritten.
        """
        from chemsmart.cli.update import ProjectUpdateError, ProjectUpdater

        try:
            added = ProjectUpdater(config_dir=self.chemsmart_dest).update()
        except ProjectUpdateError as exc:
            logger.warning(f"{exc}. Run `chemsmart update projects` to retry.")
        else:
            if added:
                logger.info(
                    "Added missing packaged project settings to "
                    f"{self.chemsmart_dest}: {', '.join(added)}"
                )

        try:
            copied = self._copy_missing_top_level_templates()
            if self.setup_server_folder():
                copied += ("server",)
        except OSError as exc:
            logger.warning(
                f"Could not copy missing templates to {self.chemsmart_dest}: "
                f"{exc.strerror or exc}"
            )
            return
        if copied:
            logger.info(
                f"Added missing templates to {self.chemsmart_dest}: "
                f"{', '.join(copied)}"
            )

    def setup_server_folder(self) -> tuple[str, ...]:
        """Set up ``~/.chemsmart/server`` when it is missing.

        Copies the packaged scheduler templates (PBS, SLURM, local, ...) and
        configures the copies for this machine: the chemsmart exports in
        ``SERVER.EXTRA_COMMANDS`` and the conda paths (see
        :class:`chemsmart.cli.update.ServerUpdater`). An existing server
        folder is left untouched; ``chemsmart update server`` updates it.

        Returns:
            Names of the server YAML files copied; empty when the folder
            already existed.
        """
        server_dir = Path(self.chemsmart_server)
        if os.path.lexists(server_dir):
            return ()
        with resources.as_file(
            self.chemsmart_template.joinpath("server")
        ) as src_dir:
            shutil.copytree(src_dir, server_dir)
        copied = tuple(sorted(p.name for p in server_dir.glob("*.yaml")))
        logger.info(f"Copied server templates to {server_dir}")
        self._configure_server_files(server_dir)
        return copied

    def _configure_server_files(self, server_dir: Path) -> None:
        """Point freshly copied server YAML files at this machine; on
        failure warn and leave them as copied."""
        from chemsmart.cli.update import (
            ServerUpdateError,
            ServerUpdater,
            detect_conda_folder,
        )

        try:
            ServerUpdater(
                server_dir=server_dir,
                conda_folder=detect_conda_folder(),
                extra_commands=self.env_vars,
            ).update()
        except (ServerUpdateError, ModuleNotFoundError) as exc:
            logger.warning(
                f"Could not configure the server files in {server_dir}: "
                f"{exc}. Run `chemsmart update server` to retry."
            )

    def _copy_missing_top_level_templates(self) -> tuple[str, ...]:
        """Copy each top-level template file or folder absent from
        ``~/.chemsmart``, except ``server`` (see :meth:`setup_server_folder`);
        return the names copied."""
        copied = []
        with resources.as_file(self.chemsmart_template) as src_dir:
            for source in sorted(
                Path(src_dir).iterdir(), key=lambda p: p.name.casefold()
            ):
                destination = Path(self.chemsmart_dest) / source.name
                # lexists: a dangling symlink is the user's, not missing.
                if source.name == "server" or os.path.lexists(destination):
                    continue
                if source.is_dir():
                    shutil.copytree(source, destination)
                else:
                    shutil.copy2(source, destination)
                copied.append(source.name)
        return tuple(copied)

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
                shutil.copytree(
                    src_dir,
                    self.chemsmart_dest,
                    # server is set up (copied and configured) below
                    ignore=lambda folder, names: (
                        ["server"] if Path(folder) == Path(src_dir) else []
                    ),
                )
            logger.info(f"Copied templates to {self.chemsmart_dest}")
            self.setup_server_folder()
        else:
            logger.info(
                f"Config directory already exists: {self.chemsmart_dest}"
            )
            self._add_missing_templates()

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
        # Do not echo ``value``: it may hold an activation key.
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
        with open(yaml_file, "r", encoding="utf-8") as f:
            lines = f.readlines()
            for line in lines:
                if value_in_file in line:
                    updated_line = line.replace(value_in_file, user_value)
                    new_lines.append(updated_line)
                else:
                    new_lines.append(line)

        with open(yaml_file, "w", encoding="utf-8") as g:
            g.writelines(new_lines)
        logger.info(f"Updated YAML file: {yaml_file}")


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
        lines = yaml_file.read_text(encoding="utf-8").splitlines(keepends=True)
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
        yaml_file.write_text("".join(updated), encoding="utf-8")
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
    Set up the server folder ~/.chemsmart/server.

    When the folder is missing, the packaged scheduler templates (PBS.yaml,
    SLURM.yaml, local.yaml, ...) are copied into it and configured for this
    machine: the chemsmart PATH/PYTHONPATH exports are written into
    SERVER.EXTRA_COMMANDS and conda paths are pointed at the conda found
    via ``which conda``. An existing server folder is left as it is; use
    ``chemsmart update server`` to update its YAML files.

    Examples:
        chemsmart config server
    """
    cfg = ctx.obj["cfg"]
    try:
        copied = cfg.setup_server_folder()
    except OSError as exc:
        raise click.ClickException(
            f"Could not set up {cfg.chemsmart_server}: {exc.strerror or exc}"
        ) from exc
    if copied:
        logger.info(
            f"Set up server folder {cfg.chemsmart_server}: "
            f"{', '.join(copied)}"
        )
    else:
        logger.info(
            f"Server folder already set up: {cfg.chemsmart_server}. "
            "Run `chemsmart update server` to update its YAML files."
        )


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
    required=True,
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
    it does not exist yet, ensures a CCDC mapping exists and sets CSDHOME
    in that mapping to --folder.

    Note that using CCDC deposition numbers additionally requires the
    csd-python-api package to be installed in the Python environment
    running CHEMSMART, and an activated CSD licence.

    CCDC_MOGUL_INITIALISATION_FILE (--mogul-ini) and
    CCDC_LICENSING_CONFIGURATION (--licensing) are uncommented and set
    only if given; otherwise their commented template lines are kept.

    Examples:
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
