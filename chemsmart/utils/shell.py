"""Edit shell text that CHEMSMART writes into user files.

Used for the ``export`` lines that put CHEMSMART on ``PATH``/``PYTHONPATH``
in a shell startup file (``~/.bashrc``, ``~/.zshrc``, ...) and in the
``SERVER.EXTRA_COMMANDS`` block of server YAML files, and for the conda
paths in those files. Also reads the variables that ``ENVARS`` blocks export.
"""

import logging
import os
import platform
import re
import shlex
from collections.abc import Mapping, Sequence

from chemsmart.utils.repattern import (
    chemsmart_export_line_pattern,
    chemsmart_tool_path_export_pattern,
    conda_activate_env_path_pattern,
    conda_sh_source_pattern,
    shell_assignment_pattern,
    shell_home_pattern,
    shell_only_expansion_pattern,
    shell_safe_path_pattern,
    shell_variable_line_pattern,
    shell_variable_pattern,
)

logger = logging.getLogger(__name__)


def write_commands_after_marker(
    text: str, marker: str, commands: Sequence[str]
) -> str:
    """Write ``commands`` once after the first line starting with ``marker``.

    ``text`` should be only the block that CHEMSMART manages, because lines
    that ``commands`` supersede are removed throughout it: earlier copies of
    the commands (compared without surrounding whitespace), and CHEMSMART
    PATH/PYTHONPATH exports written for any other installation folder, such
    as a template's ``~/bin/chemsmart`` placeholder or a previous checkout
    (see :func:`stale_chemsmart_export`). Re-running therefore never piles
    them up, and the exports always follow the running CHEMSMART.

    The commands take the marker line's indentation, and only lines with
    that indentation are removed: a deeper one may be all that an ``if``
    holds, which is invalid without it. A marker that is itself commented
    out (``#     #marker``) does not count.

    Text without the marker, or an empty ``commands``, is returned
    unchanged.
    """
    lines = text.splitlines(keepends=True)
    marker_index = next(
        (i for i, line in enumerate(lines) if is_marker_line(line, marker)),
        None,
    )
    if marker_index is None or not commands:
        return text

    marker_line = lines[marker_index]
    indent = leading_whitespace(marker_line)
    wanted = {command.strip() for command in commands}
    is_stale = stale_chemsmart_export(lines)
    updated: list[str] = []
    for i, line in enumerate(lines):
        if (
            i != marker_index
            and leading_whitespace(line) == indent
            and (line.strip() in wanted or is_stale(line))
        ):
            continue  # superseded; the commands follow the marker
        updated.append(line if line.endswith("\n") else line + "\n")
        if i == marker_index:
            updated.extend(f"{indent}{command}\n" for command in commands)
    return "".join(updated)


def leading_whitespace(line: str) -> str:
    """Return the indentation of a line."""
    return line[: len(line) - len(line.lstrip())]


def is_marker_line(line: str, marker: str) -> bool:
    """Whether a line starts with ``marker``, after any indentation."""
    return line.lstrip().startswith(marker)


def stale_chemsmart_export(lines: Sequence[str]):
    """Return a predicate matching CHEMSMART exports of any install folder.

    Install folders are taken from the ``export PATH=<root>/chemsmart/cli``
    and ``.../scripts`` lines present, so a folder whose name is not
    ``chemsmart`` is found too; the predicate then matches all four
    exports (PATH to the folder, its cli/ and scripts/, and PYTHONPATH)
    for those folders.
    """
    roots = {
        match.group("root")
        for line in lines
        if (match := re.match(chemsmart_tool_path_export_pattern, line))
    }
    patterns = [
        re.compile(chemsmart_export_line_pattern.format(root=re.escape(root)))
        for root in roots
    ]
    return lambda line: any(pattern.match(line) for pattern in patterns)


def update_conda_paths(text: str, conda_folder: str) -> str:
    """Point the conda installation used in shell text at ``conda_folder``.

    Rewrites the installation folder in ``source <root>/etc/profile.d/
    conda.sh`` lines, whatever ``<root>`` was (template placeholder, another
    user's conda, anaconda vs miniconda), and in ``conda activate
    <root>/envs/<env>`` lines of an installation that ``text`` sources.

    Other environments are left alone: those given by name, which resolve
    against whichever conda was sourced, and those kept outside the
    installation (``~/.conda/envs/<env>``, ``/scratch/me/envs/<env>``),
    which do not move with it.

    Quoted paths stay quoted, and others are quoted if the new folder needs
    it (``/opt/Conda Root``). A path inside a longer quoted string, which
    cannot be quoted again, is then left alone.
    """
    installations = {
        _expanded_folder(match["root"])
        for match in re.finditer(conda_sh_source_pattern, text)
    }

    def replace(match: re.Match) -> str:
        if _expanded_folder(match["root"]) not in installations:
            return match.group()
        quote = match["quote"] or ""
        folder = conda_folder
        if not re.fullmatch(shell_safe_path_pattern, folder):
            before = match.string[: match.start()].rpartition("\n")[2]
            if not quote and any(before.count(q) % 2 for q in "\"'"):
                return match.group()
            if quote != "'" or "'" in folder:
                # not "'", which would stop "$NAME" in the rest of the path
                quote = '"'
                folder = re.sub(r'([$`"])', r"\\\1", folder)
        return match["lead"] + quote + folder + match["tail"] + quote

    for pattern in (conda_sh_source_pattern, conda_activate_env_path_pattern):
        text = re.sub(pattern, replace, text)
    return text


def _expanded_folder(folder: str) -> str:
    """Return a folder with ``~`` and ``$HOME`` expanded, to compare it."""
    return os.path.normpath(os.path.expanduser(os.path.expandvars(folder)))


def exported_variables(
    text: str, environ: Mapping[str, str] | None = None
) -> dict[str, str]:
    """Return the variables that shell text exports.

    Reads ``export NAME=value`` lines, and ``NAME=value`` lines for the
    exports that refer to them, as a shell does: quotes and comments are
    removed, and ``~``, ``$NAME`` and ``${NAME}`` are replaced, the last two
    by the value from an earlier line or from ``environ``, or by nothing if
    the variable is not set. Unlike in a shell, this is also done within
    single quotes.

    An assignment is skipped with a warning if only a shell can work it out,
    such as ``export PATH=$(brew --prefix)/bin:$PATH``, if it refers to one
    skipped before, or if it is not valid. Other lines are ignored, so an
    ``export`` inside an ``if`` block always counts.

    Args:
        text: Shell text, such as the ``ENVARS`` block of a server file.
        environ: Variables that are already set; defaults to the
            environment of this process.
    """
    variables = _ShellVariables(os.environ if environ is None else environ)
    for line in text.splitlines():
        if re.match(shell_variable_line_pattern, line):
            variables.read(line)
    return variables.exported


class _ShellVariables:
    """The variables of a shell, while it reads lines that set them."""

    def __init__(self, environ: Mapping[str, str]):
        self.exported: dict[str, str] = {}
        self._environ = environ
        self._home = environ.get("HOME") or os.path.expanduser("~")
        self._values: dict[str, str] = {}  # set so far, exported or not
        self._unknown: set[str] = set()  # skipped, so without a value

    def read(self, line: str) -> None:
        """Read a line of one or more commands."""
        try:
            words = _shell_words(line)
        except ValueError as exc:  # e.g. a quote that is not closed
            logger.warning(f"Skipping invalid line {line!r}: {exc}")
            return
        command: list[str] = []
        for word in (*words, ";"):
            if word not in (";", "&&"):
                command.append(word)
            elif command[:1] == ["export"]:
                self._export(command[1:], line)
                command = []
            else:
                self._assign(command, line)
                command = []

    def _export(self, words: list[str], line: str) -> None:
        """Run ``export`` with ``words``, e.g. ``["A=1", "B"]``."""
        # The shell works out all values before it sets the first.
        values = self._expanded(words, line)
        self._values.update(values)
        self.exported.update(values)
        for name in words:
            if name in self._values:  # "export NAME", set before
                self.exported[name] = self._values[name]

    def _assign(self, words: list[str], line: str) -> None:
        """Run ``A=1 B=2``, which sets the variables one by one."""
        if any(map(self._needs_shell, words)):
            self._expanded(words, line)  # warns and forgets the variables
            return
        if not all(re.fullmatch(shell_assignment_pattern, w) for w in words):
            return  # "A=1 program" sets A for that program only
        for word in words:
            values = self._expanded([word], line)
            self._values.update(values)
            for name, value in values.items():
                if name in self.exported or name in self._environ:
                    self.exported[name] = value

    def _expanded(self, words: list[str], line: str) -> dict[str, str]:
        """Return the values that ``words`` assign; none if a shell is
        needed for any of them."""
        assignments = {
            match["name"]: match["value"]
            for word in words
            if (match := re.fullmatch(shell_assignment_pattern, word))
        }
        if any(map(self._needs_shell, words)):
            logger.warning(
                f"Skipping {line!r}: CHEMSMART cannot run shell commands or "
                "expressions. Write the value out instead."
            )
            for name in assignments:
                self._values.pop(name, None)
                self.exported.pop(name, None)
                if name not in self._environ:
                    self._unknown.add(name)
            return {}
        self._unknown.difference_update(assignments)
        return {
            name: self._expand(value) for name, value in assignments.items()
        }

    def _needs_shell(self, word: str) -> bool:
        """Whether only a shell can work out ``word``."""
        return bool(re.search(shell_only_expansion_pattern, word)) or any(
            (match["name"] or match["braced"]) in self._unknown
            for match in re.finditer(shell_variable_pattern, word)
        )

    def _expand(self, value: str) -> str:
        """Replace ``~`` and variables in ``value``."""
        value = re.sub(shell_home_pattern, lambda _: self._home, value)
        return re.sub(shell_variable_pattern, self._value_of, value)

    def _value_of(self, match: re.Match) -> str:
        """Return the value of a matched variable, empty if not set."""
        name = match["name"] or match["braced"]
        return self._values.get(name, self._environ.get(name, ""))


def _shell_words(line: str) -> list[str]:
    """Split a shell line into words, without quotes and comments."""
    lexer = shlex.shlex(line, posix=True, punctuation_chars=";")
    lexer.whitespace_split = True
    if platform.system() == "Windows":
        lexer.escape = ""  # keep the backslashes of Windows paths
    return list(lexer)
