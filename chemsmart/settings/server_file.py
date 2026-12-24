"""One server YAML file (``~/.chemsmart/server/*.yaml``) and its update from
the bundled template of its scheduler.

:class:`ServerFile` works out what the file lacks and edits its text;
:class:`chemsmart.cli.update.ServerUpdater` selects the files, asks the user
and writes them.
"""

import copy
import io
from collections.abc import Mapping, MutableMapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from chemsmart.io.yaml import (
    YAMLSection,
    commented_yaml_sections,
    round_trip_yaml,
)
from chemsmart.utils.shell import (
    is_marker_line,
    leading_whitespace,
    stale_chemsmart_export,
    update_conda_paths,
    write_commands_after_marker,
)

RESERVED_TOP_LEVEL_FIELDS = {"SERVER"}
# Server template used when a file's SERVER.SCHEDULER has no template of its
# own, e.g. a local machine with ``SCHEDULER: null``.
DEFAULT_SERVER_TEMPLATE = "local"

# Line of a server template's SERVER.EXTRA_COMMANDS after which the CHEMSMART
# PATH/PYTHONPATH exports are written.
EXTRA_COMMANDS_MARKER = (
    "#extra commands to activate chemsmart environment in submission script"
)

# Line above the template keys added as comments to an existing section.
COMMENTED_KEYS_NOTE = (
    "# Optional settings from the template; uncomment and edit if needed:"
)


class ServerUpdateError(Exception):
    """Raised when a server YAML update cannot be planned or written safely."""


@dataclass(frozen=True)
class ServerUpdateReport:
    """Result of processing one server YAML file.

    Attributes:
        path: Server YAML path that was checked.
        template: Name of the server template the file was compared with.
        added_programs: Top-level program sections copied from the template.
        added_keys: ``(program, keys)`` pairs of template keys added to
            sections the file already had.
        commented_keys: ``(program, keys)`` pairs of template keys added to
            such sections as comments, for the user to uncomment and edit.
        extra_commands_updated: Whether the CHEMSMART exports in
            SERVER.EXTRA_COMMANDS were added or de-duplicated.
        conda_updated: Whether conda paths were pointed at the detected
            conda installation.
        changed: Whether the file content changed.
        skipped_symlink: Whether an update was needed but not made, since
            the file is a symbolic link.
    """

    path: Path
    template: str = DEFAULT_SERVER_TEMPLATE
    added_programs: tuple[str, ...] = ()
    added_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
    commented_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
    extra_commands_updated: bool = False
    conda_updated: bool = False
    changed: bool = False
    skipped_symlink: bool = False

    @property
    def is_up_to_date(self) -> bool:
        """Return True when the file needed no update."""
        return not (self.changed or self.skipped_symlink)

    def summary_lines(self, conda_folder: str | None = None) -> list[str]:
        """Lines describing what the update did to this file.

        Args:
            conda_folder: Conda folder the paths were pointed at, named in
                the conda line when :attr:`conda_updated`.
        """
        lines = [f"{self.path.name} (template {self.template}.yaml):"]
        lines += [f"  added program: {p}" for p in self.added_programs]
        lines += [
            f"  added to {program}: {', '.join(keys)}"
            for program, keys in self.added_keys
        ]
        lines += [
            f"  added to {program} as comments (uncomment and edit if "
            f"needed): {', '.join(keys)}"
            for program, keys in self.commented_keys
        ]
        if self.extra_commands_updated:
            lines.append("  updated CHEMSMART exports in EXTRA_COMMANDS")
        if self.conda_updated:
            lines.append(f"  updated conda paths to {conda_folder}")
        if self.skipped_symlink:
            lines.append(
                "  not updated: the file is a symbolic link; replace it with "
                "a copy to have it updated"
            )
        if self.is_up_to_date:
            lines.append("  already up to date")
        return lines


class ServerFile:
    """A server YAML file compared with its scheduler's template.

    What is missing is worked out on construction; :meth:`update` then edits
    :attr:`text`. Nothing is written to disk.

    Attributes:
        path (Path): Path of the file.
        original_text (str): Content of the file.
        text (str): Content after :meth:`update`.
        data: Round-trip YAML mapping loaded from the file.
        template (str): Name of the template matched to the file.
        template_data: Round-trip YAML mapping loaded from that template.
        missing_programs: Template program sections absent from the file,
            unless commented out.
        missing_keys: ``(section, keys)`` pairs of template keys absent from
            sections the file already has, to be added as they are (a null
            ``EXEFOLDER``, which means "use ``PATH``").
        commented_keys: The other absent keys, to be added as comments.
    """

    def __init__(
        self,
        path: Path,
        text: str,
        data: MutableMapping,
        template: str,
        template_data: Mapping,
    ):
        self.path = path
        self.original_text = text
        self.text = text
        self.data = data
        self.template = template
        self.template_data = template_data
        self.missing_programs: tuple[str, ...] = ()
        self.missing_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
        self.commented_keys: tuple[tuple[str, tuple[str, ...]], ...] = ()
        self._find_missing()

    @property
    def is_symlink(self) -> bool:
        """Whether the file is a symbolic link, which is never updated."""
        return self.path.is_symlink()

    @property
    def missing_programs_with_exefolder(self) -> tuple[str, ...]:
        """Missing programs whose template section has an ``EXEFOLDER``."""
        return tuple(
            program
            for program in self.missing_programs
            if isinstance(self.template_data[program], Mapping)
            and "EXEFOLDER" in self.template_data[program]
        )

    def update(
        self,
        exefolders: Mapping[str, str | None] | None = None,
        extra_commands: Sequence[str] = (),
        conda_folder: str | None = None,
    ) -> ServerUpdateReport:
        """Bring :attr:`text` in line with the template and this machine.

        Args:
            exefolders: ``EXEFOLDER`` of missing programs, in place of the
                template's; None for a null value.
            extra_commands: CHEMSMART export lines written into
                ``SERVER.EXTRA_COMMANDS``.
            conda_folder: Conda installation that conda paths are pointed
                at; None leaves them unchanged.

        Raises:
            ServerUpdateError: If the result cannot be written as YAML.
        """
        if self.missing_programs:
            self._add_programs(exefolders or {})
        self._add_template_keys(extra_commands)

        before = self.text
        self._write_extra_commands(extra_commands)
        extra_commands_updated = self.text != before

        before = self.text
        if conda_folder:
            self.text = update_conda_paths(self.text, conda_folder)
        return ServerUpdateReport(
            path=self.path,
            template=self.template,
            added_programs=self.missing_programs,
            added_keys=self.missing_keys,
            commented_keys=self.commented_keys,
            extra_commands_updated=extra_commands_updated,
            conda_updated=self.text != before,
            changed=self.text != self.original_text,
        )

    def _find_missing(self) -> None:
        """Record the template sections and keys that the file lacks.

        A program present in the file but empty (``PYSCF:``) counts as
        missing, so it receives the whole template section. One that is
        commented out (``#PYSCF:``) is left so. ``SERVER`` describes the
        user's machine, so it is never added as a whole.
        """
        not_added = RESERVED_TOP_LEVEL_FIELDS | (
            commented_yaml_sections(self.original_text) - set(self.data)
        )
        for name in self.template_data:
            if self.data.get(name) is None:
                if name not in not_added:
                    self.missing_programs += (name,)
                continue
            active, commented = self._missing_keys_of(name)
            if active:
                self.missing_keys += ((name, active),)
            if commented:
                self.commented_keys += ((name, commented),)

    def _missing_keys_of(
        self, name: str
    ) -> tuple[tuple[str, ...], tuple[str, ...]]:
        """Return the template keys missing from a section of the file: those
        to add as they are, and those to add as comments.

        Keys the user has commented out count as present.
        """
        data = self.data[name]
        template = self.template_data[name]
        section = YAMLSection.find(self.original_text, name)
        if section is None or not (
            isinstance(data, Mapping) and isinstance(template, Mapping)
        ):
            return (), ()
        known = set(data) | section.commented_keys
        missing = [key for key in template if key not in known]
        active = tuple(
            key
            for key in missing
            if key == "EXEFOLDER"
            and template[key] is None
            and not section.is_flow
        )
        return active, tuple(key for key in missing if key not in active)

    def _add_programs(self, exefolders: Mapping[str, str | None]) -> None:
        """Add the missing program sections, rewriting the YAML."""
        from ruamel.yaml.error import YAMLError

        for program in self.missing_programs:
            section = copy.deepcopy(self.template_data[program])
            if (
                program in exefolders
                and isinstance(section, MutableMapping)
                and "EXEFOLDER" in section
            ):
                section["EXEFOLDER"] = exefolders[program]
            self.data[program] = section
        try:
            self.text = self._dump_yaml(self.data)
        except YAMLError as exc:
            raise ServerUpdateError(
                f"Could not update {self.path.name}: {exc}"
            ) from exc

    def _add_template_keys(self, extra_commands: Sequence[str]) -> None:
        """Add the missing keys to the sections the file already has.

        Works on the text, so the rest of the file stays as it was written.
        """
        active_keys = dict(self.missing_keys)
        commented_keys = dict(self.commented_keys)
        for name in {**active_keys, **commented_keys}:
            section = YAMLSection.find(self.text, name)
            added = self._template_key_lines(
                name, active_keys.get(name, ()), extra_commands
            )
            commented = self._template_key_lines(
                name, commented_keys.get(name, ()), extra_commands
            )
            if commented and COMMENTED_KEYS_NOTE not in map(
                str.strip, section.lines
            ):
                added.append(COMMENTED_KEYS_NOTE)
            section.append(added + [f"# {line}" for line in commented])
            self.text = section.text

    def _template_key_lines(
        self, name: str, keys: Sequence[str], extra_commands: Sequence[str]
    ) -> list[str]:
        """Return the unindented YAML lines of template ``keys``.

        The template's placeholder folders are replaced by the user's own:
        the program's ``EXEFOLDER`` (``~/bin/g16``), so that ``export
        g16root=...`` is right, and that of CHEMSMART in ``EXTRA_COMMANDS``.
        """
        from ruamel.yaml.comments import CommentedMap
        from ruamel.yaml.scalarstring import LiteralScalarString

        template_section = self.template_data[name]
        template_comments = getattr(
            getattr(template_section, "ca", None), "items", {}
        )
        lines: list[str] = []
        for key in keys:
            value = copy.deepcopy(template_section[key])
            if key == "EXTRA_COMMANDS" and isinstance(value, str):
                value = LiteralScalarString(
                    write_commands_after_marker(
                        value, EXTRA_COMMANDS_MARKER, extra_commands
                    )
                )
            entry = CommentedMap({key: value})
            key_lines = self._dump_yaml(entry).splitlines()
            slots = template_comments.get(key)
            if len(key_lines) == 1 and slots and slots[2]:
                # keep "# note", not the lines before the next section
                note = slots[2].value.split("\n", 1)[0].strip()
                key_lines[0] += f"  {note}" if note else ""
            lines += key_lines
        placeholder = template_section.get("EXEFOLDER")
        folder = self.data[name].get("EXEFOLDER")
        if placeholder and folder:
            lines = [
                line.replace(str(placeholder), str(folder)) for line in lines
            ]
        return lines

    def _write_extra_commands(self, commands: Sequence[str]) -> None:
        """Write the CHEMSMART exports into ``SERVER.EXTRA_COMMANDS``,
        replacing earlier ones there; the rest of the file is left alone.

        They go below :data:`EXTRA_COMMANDS_MARKER`. A block of an older
        file may lack it; it is then added above the first CHEMSMART export,
        so that the exports are replaced in place. A block with neither is
        the user's own and is left alone.
        """
        section = YAMLSection.find(self.text, "SERVER")
        if section is None or not commands:
            return
        block = list(section.literal_block("EXTRA_COMMANDS"))
        if not any(is_marker_line(x, EXTRA_COMMANDS_MARKER) for x in block):
            is_export = stale_chemsmart_export(block)
            first = next(
                (i for i, x in enumerate(block) if is_export(x)), None
            )
            if first is None:
                return
            marker = leading_whitespace(block[first]) + EXTRA_COMMANDS_MARKER
            block.insert(first, marker)
        text = "".join(f"{line}\n" for line in block)
        updated = write_commands_after_marker(
            text, EXTRA_COMMANDS_MARKER, commands
        ).splitlines()
        if updated != list(section.literal_block("EXTRA_COMMANDS")):
            section.replace_literal_block("EXTRA_COMMANDS", updated)
            self.text = section.text

    @staticmethod
    def _dump_yaml(data: Mapping) -> str:
        """Serialize a round-trip YAML mapping to text."""
        stream = io.StringIO()
        round_trip_yaml(explicit_null=True).dump(data, stream)
        return stream.getvalue()
