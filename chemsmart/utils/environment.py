"""The machine and the running CHEMSMART installation.

Where CHEMSMART is installed, which conda the machine uses, and the
``export`` lines that put CHEMSMART on ``PATH``/``PYTHONPATH``. Used by
``chemsmart config`` and ``chemsmart update``, and by anything else that
writes these values into user files.
"""

import logging
import os
import platform
import shutil
import sys
from pathlib import Path

logger = logging.getLogger(__name__)


def chemsmart_package_path() -> str:
    """Root folder of the running CHEMSMART installation: the folder that
    holds the ``chemsmart`` package (a checkout's top-level folder)."""
    path = os.path.abspath(Path(__file__).resolve().parent / ".." / "..")
    logger.debug(f"CHEMSMART package path: {path}")
    return path


def posix_shell_active() -> bool:
    """Whether a POSIX shell is in use: always outside Windows, and on
    Windows only under Git Bash / MSYS2, which set ``SHELL``."""
    return platform.system() != "Windows" or bool(os.environ.get("SHELL"))


def chemsmart_export_lines(package_path: str | None = None) -> list[str]:
    """The ``export`` lines that put CHEMSMART on ``PATH``/``PYTHONPATH``.

    Args:
        package_path: CHEMSMART installation folder; defaults to
            :func:`chemsmart_package_path`.

    Returns:
        The four export lines, or ``[]`` on native Windows (no POSIX
        shell).
    """
    if not posix_shell_active():
        return []
    root = package_path or chemsmart_package_path()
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
