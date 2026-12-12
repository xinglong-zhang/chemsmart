import ast
import logging
import re

import click

from chemsmart.utils.utils import (
    get_list_from_string_range,
    get_range_from_list,
)

logger = logging.getLogger(__name__)


def build_jobs(ctx, job_cls, settings, skip_completed, kwargs):
    """Build one or more jobs from molecules stored on the Click context."""
    jobrunner = ctx.obj["jobrunner"]
    molecules = ctx.obj["molecules"]
    molecule_indices = ctx.obj["molecule_indices"]
    label = ctx.obj["label"]

    if len(molecules) > 1 and molecule_indices is not None:
        jobs = []
        for molecule, idx in zip(molecules, molecule_indices):
            # Preserve one output directory per selected structure.
            molecule_label = f"{label}_idx{idx}"
            logger.info(f"Creating job {molecule_label}")
            jobs.append(
                job_cls(
                    molecule=molecule,
                    settings=settings,
                    label=molecule_label,
                    jobrunner=jobrunner,
                    skip_completed=skip_completed,
                    **kwargs,
                )
            )
        return jobs

    molecule = molecules[-1]
    logger.info(f"Creating job {label}")
    return job_cls(
        molecule=molecule,
        settings=settings,
        label=label,
        jobrunner=jobrunner,
        skip_completed=skip_completed,
        **kwargs,
    )


def parse_fragment_option(value, name):
    """Parse a CLI list of integers, such as '[1,-1]' or '1,-1'."""
    if value is None:
        return None
    try:
        values = ast.literal_eval(value.strip())
    except (ValueError, SyntaxError) as exc:
        raise click.BadParameter(
            f"Expected a list of integers such as '[1,-1]'. Got {value!r}.",
            param_hint=name,
        ) from exc
    if type(values) is int:
        values = [values]
    if not isinstance(values, (list, tuple)) or not values:
        raise click.BadParameter(
            "Expected at least one integer.", param_hint=name
        )
    for index, item in enumerate(values, start=1):
        if type(item) is not int:
            raise click.BadParameter(
                f"Value {index} ({str(item)!r}) must be an integer.",
                param_hint=name,
            )
    return list(values)


def parse_fragment_ids(value, num_atoms):
    """Convert ordered atom groups to fragment IDs in the input atom order."""
    if not value.lstrip().startswith("["):
        return parse_fragment_option(value, "--fragment-ids")

    value = value.strip()
    if not re.fullmatch(
        r"\[\s*\[[^\[\]]*\](?:\s*,\s*\[[^\[\]]*\])*\s*\]", value
    ):
        raise click.BadParameter(
            "Expected atom groups such as '[[1,4-10],[2,3]]'.",
            param_hint="--fragment-ids",
        )
    ids_by_atom = {}
    groups = re.findall(r"\[([^\[\]]*)\]", value)
    for fragment_id, group in enumerate(groups, start=1):
        try:
            atom_indices = get_list_from_string_range(
                group, max_index=num_atoms
            )
        except ValueError as exc:
            raise click.BadParameter(
                f"Fragment {fragment_id} has invalid atom indices. {exc}",
                param_hint="--fragment-ids",
            ) from exc
        for atom_index in atom_indices:
            if atom_index in ids_by_atom:
                raise click.BadParameter(
                    f"Atom {atom_index} is listed more than once.",
                    param_hint="--fragment-ids",
                )
            ids_by_atom[atom_index] = fragment_id
    missing = [
        index for index in range(1, num_atoms + 1) if index not in ids_by_atom
    ]
    if missing:
        missing_indices = ", ".join(get_range_from_list(missing))
        raise click.BadParameter(
            f"Missing atom indices {missing_indices}. "
            f"Assign all {num_atoms} atoms to fragment groups.",
            param_hint="--fragment-ids",
        )
    return [ids_by_atom[index] for index in range(1, num_atoms + 1)]
