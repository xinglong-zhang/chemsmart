"""One project YAML file (``~/.chemsmart/<program>/*.yaml``) and its update
from the bundled templates of its program.

:class:`ProjectFile` works out what the file lacks and edits its text;
:class:`chemsmart.cli.update.ProjectUpdater` selects the files and writes
them.
"""

import itertools
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from chemsmart.io.yaml import (
    COMMENTED_KEYS_NOTE,
    YAMLSection,
    commented_yaml_keys,
    commented_yaml_sections,
)
from chemsmart.utils.repattern import yaml_commented_section_pattern

# Project template used when a file has no template of the same name.
DEFAULT_PROJECT_TEMPLATE = "test.yaml"


@dataclass(frozen=True)
class ProjectTemplate:
    """A bundled project template: its file name, text and loaded YAML."""

    name: str
    text: str
    data: Mapping


@dataclass(frozen=True)
class ProjectUpdateReport:
    """Result of processing one project YAML file.

    Attributes:
        name: File with its program folder, e.g. ``gaussian/my.yaml``.
        commented_keys: ``(section, keys)`` pairs of template settings added
            as comments to sections the file has; ``gas.opt`` stands for
            ``opt`` within ``gas``.
        commented_sections: Template sections added as comments.
        problem: Why the file was not updated, if it could not be.
    """

    name: str
    commented_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
    commented_sections: tuple[str, ...] = ()
    problem: str | None = None

    @property
    def changed(self) -> bool:
        """Whether anything was added to the file."""
        return bool(self.commented_keys or self.commented_sections)

    def summary_lines(self) -> list[str]:
        """Lines describing the update; empty for an up-to-date file."""
        if self.problem:
            return [f"{self.name}:", f"  not updated: {self.problem}"]
        if not self.changed:
            return []
        lines = [f"{self.name}:"]
        lines += [
            f"  added to {section} as comments: {', '.join(keys)}"
            for section, keys in self.commented_keys
        ]
        if self.commented_sections:
            lines.append(
                "  added sections as comments: "
                f"{', '.join(self.commented_sections)}"
            )
        return lines


class ProjectFile:
    """A project YAML file compared with the templates of its program.

    Everything is added as comments: a project sets the level of theory, so
    an active template value could change the user's calculations. Nothing is
    written to disk.

    Attributes:
        name (str): File with its program folder, for the report.
        text (str): Content of the file, edited by :meth:`update`.
        data: Mapping loaded from the file.
        templates: Templates of the program, the one to follow first: that
            of the same name, or else :data:`DEFAULT_PROJECT_TEMPLATE`.
    """

    def __init__(
        self,
        name: str,
        text: str,
        data: Mapping,
        templates: Sequence[ProjectTemplate],
    ):
        self.name = name
        self.text = text
        self.data = data
        self.templates = self._in_order(Path(name).name, templates)
        self._commented_keys: list[tuple[str, tuple[str, ...]]] = []

    @staticmethod
    def _in_order(
        filename: str, templates: Sequence[ProjectTemplate]
    ) -> list[ProjectTemplate]:
        """Sort templates by how well they fit a file of this name."""
        return sorted(
            templates,
            key=lambda template: (
                template.name != filename,
                template.name != DEFAULT_PROJECT_TEMPLATE,
                template.name,
            ),
        )

    def update(self) -> ProjectUpdateReport:
        """Add the settings that the file lacks to :attr:`text`.

        Sections of the file are compared with the first template that has
        them, so ``qmmm`` is updated too in a file that follows a template
        without it. Whole sections are added from the first template only.
        """
        for name, value in self.data.items():
            template = next(
                (t for t in self.templates if name in t.data), None
            )
            if template is not None:
                self._add_keys(
                    (name,),
                    value,
                    template.data[name],
                    YAMLSection.find(template.text, name),
                )
        return ProjectUpdateReport(
            name=self.name,
            commented_keys=tuple(self._commented_keys),
            commented_sections=self._add_sections(),
        )

    def _add_keys(
        self,
        path: tuple[str, ...],
        data,
        template_data,
        template_section: YAMLSection | None,
    ) -> None:
        """Add the template's keys missing from the mapping at ``path``,
        e.g. ``("gas", "opt")``, and from the mappings within it.

        Keys the user has commented out count as present. A null section
        (``gas: Null``) is a choice of the user and gains nothing.
        """
        section = self._section(path)
        if (
            section is None
            or template_section is None
            or not isinstance(data, Mapping)
            or not isinstance(template_data, Mapping)
        ):
            return
        known = set(data) | self._keys_commented_out(section)
        entries = {
            key: entry
            for key in template_data
            if key not in known and (entry := template_section.entry(key))
        }
        if entries:
            lines = [
                f"# {line.removeprefix(template_section.indent)}"
                for entry in entries.values()
                for line in entry.lines
            ]
            if COMMENTED_KEYS_NOTE not in map(str.strip, section.lines):
                lines.insert(0, COMMENTED_KEYS_NOTE)
            section.append(lines)
            self.text = section.text
            self._commented_keys.append((".".join(path), tuple(entries)))

        for key in template_data:
            if key in data:
                self._add_keys(
                    (*path, key),
                    data[key],
                    template_data[key],
                    template_section.entry(key),
                )

    def _add_sections(self) -> tuple[str, ...]:
        """Add the first template's sections that the file lacks at its end,
        commented out so that deleting the first ``#`` of each line restores
        them. Returns their names."""
        template = self.templates[0]
        known = set(self.data) | commented_yaml_sections(self.text)
        missing = tuple(name for name in template.data if name not in known)
        if not missing:
            return ()
        lines = self.text.rstrip().splitlines()
        if COMMENTED_KEYS_NOTE not in lines:
            lines += (
                ["", COMMENTED_KEYS_NOTE] if lines else [COMMENTED_KEYS_NOTE]
            )
        for name in missing:
            section = YAMLSection.find(template.text, name)
            lines += [f"#{line}" for line in section.own_lines]
        self.text = "\n".join(lines) + "\n"
        return missing

    def _section(self, path: tuple[str, ...]) -> YAMLSection | None:
        """Return the lines of the mapping at ``path``, or None if it is not
        a block of its own."""
        section = YAMLSection.find(self.text, path[0])
        for key in path[1:]:
            section = section and section.entry(key)
        return section

    def _keys_commented_out(self, section: YAMLSection) -> set[str]:
        """Return the keys commented out in ``section``, without those of a
        commented-out section below it (``#td:``)."""
        sections = {name for t in self.templates for name in t.data}

        def in_section(line: str) -> bool:
            match = re.match(yaml_commented_section_pattern, line)
            return match is None or match.group("key") not in sections

        return commented_yaml_keys(
            itertools.takewhile(in_section, section.lines)
        )
