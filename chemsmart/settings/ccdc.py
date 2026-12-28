"""The ``CCDC`` section of ``usersettings.yaml``, edited as text.

It holds the environment variables of the CSD Python API, most of them
commented out. ``chemsmart config ccdc`` fills them in for a CCDC
installation, and ``chemsmart update server`` adds those that newer
templates list.
"""

import os
import re

from chemsmart.io.yaml import YAMLSection, yaml_scalar
from chemsmart.utils.repattern import (
    ccdc_any_key_line_pattern,
    ccdc_block_header_pattern,
    ccdc_commented_key_line_pattern,
    ccdc_key_line_pattern,
    ccdc_live_key_line_pattern,
    ccdc_placeholder_line_pattern,
)


def ccdc_path(folder: str, rest: str) -> str:
    """Join the CCDC installation ``folder`` and a ``/``-led ``rest``."""
    return (folder.rstrip("/\\") or folder) + rest


class CCDCSection(YAMLSection):
    """The ``CCDC:`` section of user settings.

    In a commented line the ``#`` goes before the indentation
    (``#  GOLD_DIR: ...``), so that deleting it leaves a line of the
    section. Apart from :meth:`find`, everything but :attr:`is_block` needs
    a block-style section.
    """

    NAME = "CCDC"
    DEFAULT_INDENT = "  "

    @classmethod
    def find(cls, text: str, name: str = NAME) -> "CCDCSection | None":
        """Return the ``CCDC`` section of ``text``, or None."""
        return super().find(text, name)

    @property
    def is_block(self) -> bool:
        """Whether the keys are on lines of their own, unlike in
        ``CCDC: {CSDHOME: ...}``."""
        return re.match(ccdc_block_header_pattern, self.lines[0]) is not None

    @property
    def keys(self) -> set[str]:
        """Keys of the section, commented out or not."""
        return self.commented_keys | {
            match.group(2)
            for match in map(self._match_key, self._body)
            if match
        }

    def new_section(self, commented: bool = False) -> str:
        """Return this section, of a template, as the text to add to
        settings without one; ``commented`` comments out every line."""
        if not commented:
            return "".join(f"{line}\n" for line in self.lines)
        variables = [
            line[match.start(2) :]
            for line in self._body
            if (match := self._match_key(line))
        ]
        return f"#{self.NAME}:\n" + "".join(
            f"#{self.DEFAULT_INDENT}{line}\n" for line in variables
        )

    def add_missing(
        self, template: "CCDCSection", commented: bool = False
    ) -> tuple[str, ...]:
        """Add the lines of ``template`` whose keys the section lacks.

        Settings written before the template listed the optional variables
        lack them, which leaves ``chemsmart config ccdc`` nothing to fill.
        Live lines go after the section's live keys, and commented ones
        after its last key. Keys already present, commented or not, are left
        alone.

        Args:
            template: The section of the bundled ``usersettings.yaml``.
            commented: Comment out every added line, instead of only those
                commented in the template.

        Returns:
            Names of the keys added.
        """
        present, indent = self.keys, self.indent
        live, comments, added = [], [], []
        for line in template._body:
            match = self._match_key(line)
            if match is None or match.group(2) in present:
                continue
            added.append(match.group(2))
            entry = indent + line[match.start(2) :]
            if commented or match.group(1):
                comments.append("#" + entry)
            else:
                live.append(entry)
        body = self._body
        last_key = max(
            (i for i, line in enumerate(body, 1) if self._match_key(line)),
            default=0,
        )
        end = self._live_end
        split = max(last_key, end)
        self._body = (
            body[:end] + live + body[end:split] + comments + body[split:]
        )
        return tuple(added)

    def fill_placeholders(self, folder: str) -> dict[str, str]:
        """Replace the template's ``/path/to/CCDC`` placeholder by the CCDC
        installation ``folder``.

        In every ``KEY: value`` line, commented or not, a value starting
        with ``/path/to/CCDC`` gets ``folder`` in its place, e.g.
        ``/path/to/CCDC/ccdc-software/gold/GOLD`` becomes
        ``<folder>/ccdc-software/gold/GOLD``. A commented line is
        uncommented if its new path exists, so the variable is exported;
        otherwise it stays commented, since exporting a nonexistent path
        would override the CSD Python API's own defaults. Lines a previous
        run filled with the same ``folder`` are checked again, so a re-run
        after installing a component uncomments its line.

        Returns:
            Each filled key whose path does not exist, with that path.
        """
        from chemsmart.io.molecules.ccdc import CCDC_FOLDER_PLACEHOLDER

        roots = (CCDC_FOLDER_PLACEHOLDER, ccdc_path(folder, ""))
        placeholder_line = re.compile(
            ccdc_placeholder_line_pattern.format(
                placeholder="(?:" + "|".join(map(re.escape, roots)) + ")"
            )
        )
        indent = self.indent
        missing = {}

        def fill(match):
            lead = match.group("lead")
            value = ccdc_path(folder, match.group("rest") or "")
            if not os.path.exists(os.path.expanduser(value)):
                missing[match.group("key")] = value
            elif lead.startswith("#"):
                lead = indent + lead.lstrip("#").lstrip()
            return lead + yaml_scalar(value)

        self._body = [placeholder_line.sub(fill, line) for line in self._body]
        return missing

    def set_key(self, key: str, value: str) -> None:
        """Write ``<key>: <value>`` uncommented.

        Used for ``CSDHOME`` and for values only the user can give, such as
        ``CCDC_MOGUL_INITIALISATION_FILE`` (``mogul.ini`` ships in the
        ``ccdc`` package of whichever Python holds the CSD Python API, which
        need not be CHEMSMART's) and ``CCDC_LICENSING_CONFIGURATION``. A live
        ``key`` line is replaced where it stands; otherwise the new line is
        placed after the section's live keys, with their indentation.
        Commented ``key`` lines are removed.
        """
        name = re.escape(key)
        live = re.compile(ccdc_live_key_line_pattern.format(key=name))
        body = self._body
        for i, line in enumerate(body):
            if match := live.match(line):
                body[i] = f"{match.group('indent')}{key}: {yaml_scalar(value)}"
                commented = ccdc_commented_key_line_pattern.format(key=name)
                self._body = [x for x in body if not re.match(commented, x)]
                return
        existing = ccdc_any_key_line_pattern.format(key=name)
        self._body = [line for line in body if not re.match(existing, line)]
        self._insert(
            1 + self._live_end, [f"{self.indent}{key}: {yaml_scalar(value)}"]
        )

    @property
    def _body(self) -> list[str]:
        """The lines below ``CCDC:``."""
        return self._lines[self._start + 1 : self._stop]

    @_body.setter
    def _body(self, lines: list[str]) -> None:
        self._lines[self._start + 1 : self._stop] = lines
        self._stop = self._start + 1 + len(lines)

    @property
    def _live_end(self) -> int:
        """Index in the body after its leading uncommented lines."""
        body = self._body
        return next(
            (i for i, line in enumerate(body) if not line[:1].isspace()),
            len(body),
        )

    @staticmethod
    def _match_key(line: str) -> re.Match | None:
        """Match a key line: group 1 is ``#`` or empty, group 2 the key."""
        return re.match(ccdc_key_line_pattern, line)
