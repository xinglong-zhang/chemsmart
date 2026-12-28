import io
import json
import logging
import os
import platform
import shutil
from collections.abc import MutableMapping
from pathlib import Path

import click

from chemsmart.cli.update import (
    ServerUpdateError,
    ServerUpdater,
    TemplateUpdateError,
    TemplateUpdater,
)
from chemsmart.settings.ccdc import CCDCSection, ccdc_path
from chemsmart.settings.settings import PACKAGED_CONFIG_DIR
from chemsmart.settings.user import CHEMSMARTUserSettings
from chemsmart.utils import environment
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
    def chemsmart_template(self) -> Path:
        """The packaged ``.chemsmart`` template directory
        (:data:`chemsmart.settings.settings.PACKAGED_CONFIG_DIR`)."""
        return Path(PACKAGED_CONFIG_DIR)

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
        in the template, see :meth:`CCDCSection.add_missing`); then every
        ``/path/to/CCDC`` placeholder in the block is replaced by ``folder``
        (see :meth:`CCDCSection.fill_placeholders`) and ``CSDHOME`` is set to
        ``<folder>/ccdc-software``. Filled paths that do not exist are
        reported. The rest of the file is kept as it is.

        ``mogul_ini`` sets ``CCDC_MOGUL_INITIALISATION_FILE`` and
        ``licensing`` sets ``CCDC_LICENSING_CONFIGURATION``, each written
        uncommented after the live CCDC keys (see :meth:`CCDCSection.set_key`).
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
        template_section = CCDCSection.find(template)
        if folder is not None and "CCDC" not in data:
            # No CCDC section yet: start from the template's.
            if text and not text.endswith("\n"):
                text += "\n"
            text += template_section.new_section()
        section = CCDCSection.find(text)
        if section is not None and section.is_block:
            if folder is not None:
                section.add_missing(template_section)
                missing = section.fill_placeholders(folder)
                section.set_key("CSDHOME", ccdc_path(folder, "/ccdc-software"))
                if missing:
                    logger.warning(
                        "These CCDC paths do not exist, so they are left "
                        "commented in ~/.chemsmart/usersettings.yaml; edit "
                        "and uncomment them if your installation needs "
                        "them: "
                        + "; ".join(f"{k}: {v}" for k, v in missing.items())
                    )
            for key, value in explicit.items():
                section.set_key(key, value)
            if folder is not None or explicit:
                text = section.text
            if text != original or not path.exists():
                self.chemsmart_dest.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding="utf-8")
            return

        # No block-style CCDC section (missing, or a flow-style mapping such
        # as ``CCDC: {CSDHOME: ...}``): set the keys through YAML.
        if data.get("CCDC") is None:
            data["CCDC"] = {}
        if folder is not None:
            data["CCDC"]["CSDHOME"] = ccdc_path(folder, "/ccdc-software")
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

    @property
    def chemsmart_package_path(self):
        """Root of the running CHEMSMART installation; see
        :func:`chemsmart.utils.environment.chemsmart_package_path`."""
        return environment.chemsmart_package_path()

    # ------------------------------------------------------------------ #
    # 2. POSIX shell management (bash / zsh / sh)                          #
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
        if not environment.posix_shell_active():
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
        Unix-style ``export`` lines that put CHEMSMART on ``PATH`` (and
        ``PYTHONPATH`` for source-checkout / editable installs); ``[]`` on
        native Windows (no POSIX shell). See
        :func:`chemsmart.utils.environment.chemsmart_export_lines`.
        """
        return environment.chemsmart_export_lines(self.chemsmart_package_path)

    def _update_shell_config(self, shell_file: Path) -> None:
        """
        Write the CHEMSMART ``export`` lines into *shell_file* (idempotent).

        Delegates to :func:`chemsmart.utils.io.update_shell_config`.
        """
        # chemsmart.utils.io imports Molecule (ase, rdkit, scipy); load it
        # only when the shell setup runs, not on every CLI start.
        from chemsmart.utils.io import update_shell_config

        update_shell_config(shell_file, self.env_vars)

    # ------------------------------------------------------------------ #
    # 3. Windows PowerShell management                                      #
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

        Returns a ``Set-Alias`` declaration that maps the bare ``chemsmart``
        command to ``chemsmart.exe``, preceded by a ``$env:PYTHONPATH`` line
        for source-checkout or editable installs (omitted when installed in
        ``site-packages``).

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
        alias_line = "Set-Alias -Name chemsmart -Value chemsmart.exe"
        if environment.is_site_packages_path(pkg_path):
            return [alias_line]
        return [
            f'$env:PYTHONPATH = "{pkg_path};$env:PYTHONPATH"',
            alias_line,
        ]

    def _update_powershell_profiles(self, profiles) -> None:
        """
        Write chemsmart initialisation lines to each PowerShell profile,
        replacing any previously written block.

        Delegates to :func:`chemsmart.utils.io.update_powershell_profiles`.
        """
        # chemsmart.utils.io imports Molecule (ase, rdkit, scipy); load it
        # only when the shell setup runs, not on every CLI start.
        from chemsmart.utils.io import update_powershell_profiles

        update_powershell_profiles(profiles, self.ps_env_vars)

    # ------------------------------------------------------------------ #
    # 4. Windows registry management (CMD / plain Windows fallback)         #
    # ------------------------------------------------------------------ #

    def _update_windows_env(self) -> None:
        """
        Add CHEMSMART paths to the Windows user PATH (and PYTHONPATH for
        source-checkout or editable installs) via the registry.

        This is the fallback for plain CMD sessions that have neither a
        POSIX shell (Git Bash) nor an active PowerShell session.
        Delegates to :func:`chemsmart.utils.environment.update_windows_env`.
        """
        pkg_path = str(self.chemsmart_package_path)
        cli_path = str(Path(pkg_path) / "chemsmart" / "cli")
        scripts_path = str(Path(pkg_path) / "chemsmart" / "scripts")
        if environment.is_site_packages_path(pkg_path):
            environment.update_windows_env(
                [scripts_path],
                None,
                stale_path_entries=(pkg_path, cli_path),
                stale_pythonpath_entries=(pkg_path,),
            )
            return
        paths_to_add = [
            pkg_path,
            cli_path,
            scripts_path,
        ]
        environment.update_windows_env(paths_to_add, pkg_path)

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

    def _copy_templates(self) -> tuple[str, ...]:
        """Copy every packaged template missing from the configuration
        folder: all top-level entries but ``server`` with
        :class:`chemsmart.cli.update.TemplateUpdater` (existing files are
        never overwritten), then a missing ``server`` folder with
        :meth:`setup_server_folder`.

        Returns:
            Names of the top-level entries that received content.

        Raises:
            TemplateUpdateError: If a template cannot be copied safely.
            OSError: If the server folder cannot be set up.
        """
        copied = TemplateUpdater(config_dir=self.chemsmart_dest).update()
        if self.setup_server_folder():
            copied += ("server",)
        return copied

    def _add_missing_templates(self) -> None:
        """Copy packaged templates missing from an existing configuration
        folder (see :meth:`_copy_templates`); on failure warn and carry on,
        so the rest of ``chemsmart config`` still runs."""
        try:
            copied = self._copy_templates()
        except (TemplateUpdateError, OSError) as exc:
            reason = getattr(exc, "strerror", None) or exc
            logger.warning(
                f"Could not copy missing templates to {self.chemsmart_dest}: "
                f"{reason}. Run `chemsmart config` again to retry."
            )
            return
        if copied:
            logger.info(
                f"Added missing templates to {self.chemsmart_dest}: "
                f"{', '.join(copied)}"
            )

    def setup_server_folder(self) -> tuple[str, ...]:
        """Set up the ``server`` configuration folder when it is missing.

        Copies the packaged scheduler templates (PBS, SLURM, local, ...) and
        configures the copies for this machine: the CHEMSMART exports in
        ``SERVER.EXTRA_COMMANDS`` and the conda paths (see
        :meth:`chemsmart.cli.update.ServerUpdater.for_this_machine`). An
        existing server folder is left untouched; ``chemsmart update
        server`` updates it.

        Returns:
            Names of the server YAML files copied; empty when the folder
            already existed.

        Raises:
            TemplateUpdateError: If a template cannot be copied safely.
            OSError: If the folder cannot be created or written.
        """
        server_dir = Path(self.chemsmart_server)
        # lexists: a dangling symlink is the user's, not a missing folder.
        if os.path.lexists(server_dir):
            return ()
        try:
            TemplateUpdater().copy_missing(
                self.chemsmart_template / "server", server_dir
            )
        except BaseException:
            # The folder did not exist; remove the partial copy so a retry
            # sets it up again instead of finding it "already set up".
            shutil.rmtree(server_dir, ignore_errors=True)
            raise
        copied = tuple(sorted(p.name for p in server_dir.glob("*.yaml")))
        logger.info(f"Copied server templates to {server_dir}")
        self._configure_server_files(server_dir)
        return copied

    def _configure_server_files(self, server_dir: Path) -> None:
        """Point freshly copied server YAML files at this machine; on
        failure warn and leave them as copied."""
        try:
            ServerUpdater.for_this_machine(server_dir=server_dir).update()
        except (ServerUpdateError, ModuleNotFoundError) as exc:
            logger.warning(
                f"Could not configure the server files in {server_dir}: "
                f"{exc}. Run `chemsmart update server` to retry."
            )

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
            self._copy_templates()
            logger.info(f"Copied templates to {self.chemsmart_dest}")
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
    machine: the CHEMSMART PATH/PYTHONPATH exports are written into
    SERVER.EXTRA_COMMANDS and conda paths are pointed at the conda
    installation in use. An existing server folder is left as it is; use
    ``chemsmart update server`` to update its YAML files.

    Examples:
        chemsmart config server
    """
    cfg = ctx.obj["cfg"]
    try:
        copied = cfg.setup_server_folder()
    except (TemplateUpdateError, OSError) as exc:
        reason = getattr(exc, "strerror", None) or exc
        raise click.ClickException(
            f"Could not set up {cfg.chemsmart_server}: {reason}"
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
