"""The machine and the running CHEMSMART installation.

Where CHEMSMART is installed, whether it lives in ``site-packages``, which
conda the machine uses, and the ``export`` lines that put CHEMSMART on
``PATH`` (and ``PYTHONPATH`` for source-checkout / editable installs). Used
by ``chemsmart config`` and ``chemsmart update``, and by anything else that
writes these values into user files.
"""

import logging
import ntpath
import os
import platform
import posixpath
import shutil
import site
import sys
import sysconfig
from pathlib import Path

logger = logging.getLogger(__name__)

_SITE_PACKAGES_DIR_NAMES = frozenset({"site-packages", "dist-packages"})


def chemsmart_package_path() -> str:
    """Root folder of the running CHEMSMART installation: the folder that
    holds the ``chemsmart`` package (a checkout's top-level folder, or
    ``site-packages`` for a non-editable install)."""
    path = os.path.abspath(Path(__file__).resolve().parent / ".." / "..")
    logger.debug(f"CHEMSMART package path: {path}")
    return path


def _normalize_site_compare_path(raw_path: str) -> str | None:
    """Normalize a non-empty path for cross-platform site-directory checks."""
    if not raw_path or not raw_path.strip():
        return None
    if os.name != "nt" and (
        "\\" in raw_path
        or (
            len(raw_path) >= 2 and raw_path[0].isalpha() and raw_path[1] == ":"
        )
    ):
        if not ntpath.isabs(raw_path):
            return None
        return (
            ntpath.normcase(ntpath.normpath(raw_path))
            .replace("\\", "/")
            .rstrip("/")
        )
    if (
        os.name == "nt"
        and raw_path.startswith("/")
        and not raw_path.startswith("//")
    ):
        return posixpath.normpath(raw_path).rstrip("/")
    return (
        os.path.normcase(os.path.realpath(os.path.abspath(raw_path)))
        .replace("\\", "/")
        .rstrip("/")
    )


def is_site_packages_path(path: str | os.PathLike) -> bool:
    """Whether ``path`` is a Python ``site-packages`` or ``dist-packages``
    directory.

    Recognizes both Unix (``/``) and Windows (``\\``) separators on any host
    OS by checking the final path segment, and cross-checks against the
    running Python's ``purelib``, ``platlib``, and ``site`` package
    directories.
    """
    raw = os.fsdecode(os.fspath(path))
    normalized = raw.replace("\\", "/").rstrip("/")
    if not normalized:
        return False
    if normalized.rsplit("/", 1)[-1].lower() in _SITE_PACKAGES_DIR_NAMES:
        return True

    target = _normalize_site_compare_path(raw)
    if not target:
        return False

    candidates: list[str] = []
    for scheme_key in ("purelib", "platlib"):
        candidate = sysconfig.get_path(scheme_key)
        if isinstance(candidate, str) and candidate:
            candidates.append(candidate)
    try:
        site_dirs = site.getsitepackages()
    except AttributeError:
        site_dirs = ()
    if site_dirs:
        candidates.extend(
            directory
            for directory in site_dirs
            if isinstance(directory, str) and directory
        )
    try:
        user_site = site.getusersitepackages()
    except AttributeError:
        user_site = None
    if isinstance(user_site, str) and user_site:
        candidates.append(user_site)

    return any(
        _normalize_site_compare_path(candidate) == target
        for candidate in candidates
    )


def posix_shell_active() -> bool:
    """Whether a POSIX shell is in use: always outside Windows, and on
    Windows only under Git Bash / MSYS2, which set ``SHELL``."""
    return platform.system() != "Windows" or bool(os.environ.get("SHELL"))


def chemsmart_export_lines(package_path: str | None = None) -> list[str]:
    """The ``export`` lines that put CHEMSMART on ``PATH`` (and
    ``PYTHONPATH`` for source-checkout / editable installs).

    When CHEMSMART is installed in ``site-packages`` or ``dist-packages``,
    Python already imports ``chemsmart`` without ``PYTHONPATH`` and pip's
    entry-point wrapper provides ``chemsmart`` on ``PATH``, so only
    ``chemsmart/scripts`` is exported to ``PATH``.

    Args:
        package_path: CHEMSMART installation folder; defaults to
            :func:`chemsmart_package_path`.

    Returns:
        The export lines for a POSIX shell (one line for a
        ``site-packages`` install, four lines for a source checkout or
        editable install), or ``[]`` on native Windows (no POSIX shell).
    """
    if not posix_shell_active():
        return []
    root = package_path or chemsmart_package_path()
    if is_site_packages_path(root):
        return [f'export PATH="{root}/chemsmart/scripts:$PATH"']
    return [
        f'export PATH="{root}:$PATH"',
        f'export PATH="{root}/chemsmart/cli:$PATH"',
        f'export PATH="{root}/chemsmart/scripts:$PATH"',
        f'export PYTHONPATH="{root}:$PYTHONPATH"',
    ]


def conda_executable() -> str:
    """Path of the ``conda`` executable on ``PATH``.

    Works on Linux, macOS, Windows Git Bash and the Anaconda / Miniconda
    PowerShell Prompt, all of which put conda on ``PATH``.

    Raises:
        FileNotFoundError: If conda is not on ``PATH``.
    """
    path = shutil.which("conda")
    if path is None or not os.path.exists(path):
        raise FileNotFoundError(
            "Conda not found in PATH. "
            "Ensure conda is installed and its 'Scripts' / 'bin' "
            "directory is on PATH."
        )
    return path


def _is_conda_root(folder: Path) -> bool:
    """Whether a folder holds ``etc/profile.d/conda.sh``, the file that job
    scripts source."""
    return (folder / "etc" / "profile.d" / "conda.sh").is_file()


def _conda_root_of(executable: str) -> str | None:
    """Return the conda installation that a ``conda`` executable, or a link
    to it, belongs to; None when it is not inside one.

    The path is tried as given first, so that an installation reached
    through a linked folder keeps the name the user knows it by.
    """
    path = Path(executable)
    for candidate in (path, path.resolve()):
        root = candidate.parent.parent
        if _is_conda_root(root):
            return str(root)
    return None


def conda_folder() -> str:
    """Root folder of the conda installation, e.g. ``~/miniconda3``,
    ``~/anaconda3`` or ``/opt/conda``.

    Found, in order, from:

    1. the conda environment running CHEMSMART (``sys.prefix`` holds
       ``conda-meta``), since jobs activate that environment: the root is
       ``sys.prefix`` itself for ``base``, or two levels up for
       ``<root>/envs/<name>``;
    2. ``$CONDA_EXE``, set by the conda initialised in the current shell;
    3. the ``conda`` executable on ``PATH``, as ``which conda`` finds it
       (:func:`conda_executable`).

    A folder counts only if it holds ``etc/profile.d/conda.sh``, which jobs
    source. This rules out environments kept outside the installation, as
    with a shared conda that users cannot write to, and wrapper scripts
    named ``conda``.

    Raises:
        FileNotFoundError: If none of them finds conda.
    """
    prefix = Path(sys.prefix)
    if (prefix / "conda-meta").is_dir():
        root = prefix.parent.parent if prefix.parent.name == "envs" else prefix
        if _is_conda_root(root):
            return str(root)

    conda_exe = os.environ.get("CONDA_EXE")
    if conda_exe and (root := _conda_root_of(conda_exe)):
        return root

    try:
        root = _conda_root_of(conda_executable())
    except FileNotFoundError:
        root = None
    if root is None:
        raise FileNotFoundError(
            "No conda installation with etc/profile.d/conda.sh found from "
            "the running Python environment, $CONDA_EXE or PATH."
        )
    return root


def find_conda_folder() -> str | None:
    """:func:`conda_folder`, or None with a logged explanation when conda
    cannot be found."""
    try:
        return conda_folder()
    except FileNotFoundError:
        logger.info(
            "Conda not found; conda paths in server YAML files are "
            "left unchanged. Add conda to your PATH and re-run, or edit the "
            "conda paths in the server YAML files manually."
        )
        return None
