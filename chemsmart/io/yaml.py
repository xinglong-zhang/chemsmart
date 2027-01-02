import itertools
import logging
import os
import re
from collections.abc import Iterable, Sequence
from pathlib import Path

import yaml

from chemsmart.utils.mixins import YAMLFileMixin
from chemsmart.utils.repattern import (
    yaml_commented_key_pattern,
    yaml_commented_section_pattern,
    yaml_literal_block_key_pattern,
    yaml_top_level_key_pattern,
)
from chemsmart.utils.shell import leading_whitespace

logger = logging.getLogger(__name__)

# Line above the template keys added as comments to a YAML file.
COMMENTED_KEYS_NOTE = (
    "# Optional settings from the template; uncomment and edit if needed:"
)


def update_obstacle(path: Path, with_read_only: bool = False) -> str | None:
    """Return why the YAML file of a user must not be updated, or None.

    A read-only file has to be checked for, since replacing it with a new
    file needs write access to the folder only. The user may have protected
    it because calculations use it.

    Args:
        path: The YAML file.
        with_read_only: Accept a read-only file of the user. Symbolic links
            and read-only files of other users are still refused.
    """
    if path.is_symlink():
        return (
            "\nThe file is a symbolic link; replace it with a copy to have it "
            "updated"
        )
    if not os.path.exists(path) or os.access(path, os.W_OK):
        return None
    # Windows has no getuid
    if hasattr(os, "getuid") and path.stat().st_uid != os.getuid():
        return "\nThe file is read-only and belongs to another user"
    if with_read_only:
        return None
    return "\nThe file is read-only; use --with-read-only to update it"


def round_trip_yaml(explicit_null=False):
    """Create a comment-preserving YAML parser and emitter for configuration.

    Args:
        explicit_null: Write a null value as ``Null``. ruamel writes nothing
            (``EXEFOLDER:``), so ``EXEFOLDER: Null  # note`` would lose its
            ``Null`` on rewrite.
    """
    from ruamel.yaml import YAML
    from ruamel.yaml.representer import RoundTripRepresenter

    parser = YAML()
    if explicit_null:

        class ExplicitNullRepresenter(RoundTripRepresenter):
            """Own subclass, as representers are registered on the class."""

        ExplicitNullRepresenter.add_representer(
            type(None),
            lambda representer, _: representer.represent_scalar(
                "tag:yaml.org,2002:null", "Null"
            ),
        )
        parser.Representer = ExplicitNullRepresenter
    parser.preserve_quotes = True
    parser.indent(mapping=4, sequence=4, offset=2)
    parser.width = 4096
    return parser


def commented_yaml_keys(lines: Iterable[str]) -> set[str]:
    """Return the keys that are commented out (``# ENVARS: |``)."""
    return {
        match.group("key")
        for line in lines
        if (match := re.match(yaml_commented_key_pattern, line))
    }


def commented_yaml_sections(text: str) -> set[str]:
    """Return the top-level sections that are commented out (``#PYSCF:``)."""
    return {
        match.group("key")
        for line in text.splitlines()
        if (match := re.match(yaml_commented_section_pattern, line))
    }


def yaml_scalar(value):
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


class YAMLSection:
    """The lines of one top-level section (``GAUSSIAN:``) in YAML text.

    For edits that a YAML parser cannot make, such as finding and adding
    commented-out keys, and that leave the rest of the text as written.
    Use :meth:`find` to locate a section, and :attr:`text` for the whole
    text after editing.
    """

    # Indentation of keys added to a section that has none.
    DEFAULT_INDENT = " " * 4

    def __init__(self, lines: list[str], start: int, stop: int):
        """
        Args:
            lines: Lines of the whole text, without line ends.
            start: Index of the section's ``NAME:`` line.
            stop: Index after its last line.
        """
        self._lines = lines
        self._start = start
        self._stop = stop

    @classmethod
    def find(cls, text: str, name: str) -> "YAMLSection | None":
        """Return section ``name`` of ``text``, up to the next top-level
        key, or None when it is not found."""
        lines = text.splitlines()
        header = re.compile(yaml_top_level_key_pattern.format(re.escape(name)))
        start = next(
            (i for i, line in enumerate(lines) if header.match(line)), None
        )
        if start is None:
            return None
        stop = next(
            (
                i
                for i in range(start + 1, len(lines))
                if lines[i][:1].strip() and lines[i][0] not in "#}]"
            ),
            len(lines),
        )
        return cls(lines, start, stop)

    @property
    def text(self) -> str:
        """The whole text, ending in a newline."""
        return "\n".join(self._lines) + "\n"

    @property
    def lines(self) -> tuple[str, ...]:
        """The section's lines, from its ``NAME:`` line."""
        return tuple(self._lines[self._start : self._stop])

    @property
    def is_flow(self) -> bool:
        """Whether the section is written in braces, ``NAME: {...}``, and so
        cannot take a further line of YAML other than a comment."""
        return "{" in self.lines[0].split("#")[0]

    @property
    def indent(self) -> str:
        """Indentation of the section's keys."""
        return next(
            (
                leading_whitespace(line)
                for line in self.lines[1:]
                if line[:1].isspace()
                and line.strip()
                and not line.lstrip().startswith("#")
            ),
            self.DEFAULT_INDENT,
        )

    @property
    def commented_keys(self) -> set[str]:
        """Keys of the section that are commented out."""
        return commented_yaml_keys(self.lines)

    def literal_block(self, key: str) -> tuple[str, ...]:
        """Return the indented lines below ``key: |``; empty when the
        section has no such block."""
        start, stop = self._literal_block_range(key)
        return self.lines[start:stop]

    def replace_literal_block(self, key: str, lines: Sequence[str]) -> None:
        """Replace the lines below ``key: |``, given with indentation."""
        start, stop = self._literal_block_range(key)
        self._lines[self._start + start : self._start + stop] = lines
        self._stop += len(lines) - (stop - start)

    def _literal_block_range(self, key: str) -> tuple[int, int]:
        """Return where the block of ``key`` starts and stops in
        :attr:`lines`; the same index twice when there is none."""
        header = re.compile(yaml_literal_block_key_pattern.format(key))
        for start, line in enumerate(self.lines, 1):
            if match := header.match(line):
                block = itertools.takewhile(
                    lambda line: not line.strip()
                    or len(leading_whitespace(line)) > len(match["indent"]),
                    self.lines[start:],
                )
                return start, start + len(tuple(block))
        return 0, 0

    @property
    def own_lines(self) -> tuple[str, ...]:
        """:attr:`lines` without blank lines and unindented comments at the
        end, as those introduce the next section."""
        return self.lines[: self._own_stop]

    @property
    def _own_stop(self) -> int:
        """Index in :attr:`lines` after the last line that is neither blank
        nor an unindented comment."""
        return 1 + max(
            i
            for i, line in enumerate(self.lines)
            if line.strip() and not line.startswith("#")
        )

    def entry(self, key: str) -> "YAMLSection | None":
        """Return the lines of ``key`` in this section, with those indented
        below it, or None when it has no line of its own.

        Both share the text, but only the one edited stays valid.
        """
        header = re.compile(
            re.escape(self.indent)
            + yaml_top_level_key_pattern.format(re.escape(key)).lstrip("^")
        )
        for start, line in enumerate(self.lines[1:], 1):
            if header.match(line):
                stop = start + 1
                for i, below in enumerate(self.lines[stop:], stop + 1):
                    if not below.strip():
                        continue
                    if len(leading_whitespace(below)) <= len(self.indent):
                        break
                    stop = i
                return YAMLSection(
                    self._lines, self._start + start, self._start + stop
                )
        return None

    def rename(self, name: str) -> None:
        """Change the name of the section, keeping the rest of its line."""
        line = self._lines[self._start]
        self._lines[self._start] = name + line[line.index(":") :]

    def append(self, new_lines: Iterable[str], comment: str = "") -> None:
        """Add lines, given without indentation, at the end of the section.

        They go above any unindented comment, as that introduces the next
        section. ``comment`` is put before the indentation of each line.
        """
        self._insert(
            self._own_stop,
            [comment + self.indent + line for line in new_lines],
        )

    def _insert(self, position: int, new_lines: Sequence[str]) -> None:
        position += self._start
        self._lines[position:position] = new_lines
        self._stop += len(new_lines)


class YAMLFile(YAMLFileMixin):
    """
    A class for handling YAML files with file I/O operations.

    This class provides functionality to read and write YAML files,
    inheriting common YAML operations from YAMLFileMixin.
    """

    def __init__(self, filename):
        """
        Initialize YAMLFile with a filename.

        Args:
            filename (str): Path to the YAML file to be processed.
        """
        self.filename = filename
