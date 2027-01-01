import ast
import logging
import re

import click

from chemsmart.jobs.batch import prepare_batch_jobs
from chemsmart.utils.labels import JobLabel
from chemsmart.utils.utils import (
    convert_list_to_gaussian_frozen_list,
    get_list_from_string_range,
    get_range_from_list,
)

logger = logging.getLogger(__name__)


def job_label_from_context(ctx):
    """The command's :class:`JobLabel`, with its parts.

    Group commands store it as ``ctx.obj["job_label"]`` next to its text
    ``ctx.obj["label"]``. When there is none, or a subcommand has since
    changed the text, the text is taken whole as the base, so an index is
    added after it: a label is never parsed.
    """
    label = ctx.obj["label"]
    job_label = ctx.obj.get("job_label")
    if job_label is not None and str(job_label) == label:
        return job_label
    return JobLabel(base=label)


def build_jobs(
    ctx,
    job_cls,
    settings,
    skip_completed,
    kwargs,
    *,
    batch_cls=None,
    finalize_label=None,
    prepare_molecule=None,
):
    """Build one or more jobs from molecules stored on the Click context.

    Args:
        batch_cls: ``BatchJob`` subclass that collects the jobs of several
            selected structures, so ``chemsmart sub`` submits them as one
            scheduler array whose tasks each replay a single ``--index``.
            When None, several structures are returned as a plain list.
        finalize_label: Function taking and returning a
            :class:`~chemsmart.utils.labels.JobLabel`, e.g. adding a
            single-point solvent qualifier. Labels are
            ``finalize_label(label).indexed(N)``, so the index follows the
            base (``mol_idx2_sp_smd_water``), and the batch label is
            ``finalize_label(label)`` plus ``_batch``. An array task
            replays its final label and applies the function again, so the
            function must leave an already-finalized label unchanged.
        prepare_molecule: Function returning the molecule a job runs on,
            given a selected structure, e.g. a copy with frozen atoms set.
            It must not modify its argument, which other jobs may share.
    """
    # Optional: `run` and `sub` attach a runner to the returned job anyway.
    jobrunner = ctx.obj.get("jobrunner")
    molecules = ctx.obj["molecules"]
    molecule_indices = ctx.obj["molecule_indices"]
    label = job_label_from_context(ctx)
    if finalize_label is None:

        def finalize_label(job_label):
            return job_label

    if prepare_molecule is None:

        def prepare_molecule(molecule):
            return molecule

    if len(molecules) > 1 and molecule_indices is not None:
        jobs = []
        for molecule, idx in zip(molecules, molecule_indices):
            # Preserve one output directory per selected structure.
            molecule_label = str(finalize_label(label).indexed(idx))
            logger.info(f"Creating job {molecule_label}")
            jobs.append(
                job_cls(
                    molecule=prepare_molecule(molecule),
                    settings=settings,
                    label=molecule_label,
                    jobrunner=jobrunner,
                    skip_completed=skip_completed,
                    **kwargs,
                )
            )
        if batch_cls is None:
            return jobs

        rewrite_cli = prepare_batch_jobs(
            jobs,
            molecule_indices,
            job_token=ctx.info_name,
            filepath=ctx.obj.get("filename"),
            # A top-level command (nciplot) has its own -i, after its name;
            # an engine subcommand (opt) gets it from the group before.
            options_follow_token=any(
                param.name == "index" for param in ctx.command.params
            ),
        )
        # Name the batch like its jobs, so e.g. gas-phase and solvated
        # single points from one file get different array scripts.
        return batch_cls(
            jobs=jobs,
            label=f"{finalize_label(label)}_batch",
            jobrunner=jobrunner,
            rewrite_cli=rewrite_cli,
        )

    molecule = molecules[-1]
    label = str(finalize_label(label))
    logger.info(f"Creating job {label}")
    return job_cls(
        molecule=prepare_molecule(molecule),
        settings=settings,
        label=label,
        jobrunner=jobrunner,
        skip_completed=skip_completed,
        **kwargs,
    )


# Kind of structure each job type needs: "ts", or None for what the job that
# produced it was looking for. Other job types are not checked.
REQUIRED_STRUCTURES = {"sp": None, "td": None, "resp": None, "irc": "ts"}


def check_source_frequencies(ctx, jobtype, last_only=False):
    """Stop if a structure to run has the wrong number of imaginary modes.

    Structures without frequencies only give a warning, since they cannot be
    checked.

    Args:
        jobtype (str | None): Job type to run on the structure. Types that
            are not in ``REQUIRED_STRUCTURES`` are not checked.
        last_only (bool): Whether the command runs only the last selected
            structure, rather than all that ``-i`` selects.
    """
    from chemsmart.analysis.checks import FrequencyCheck
    from chemsmart.database.utils import is_chemsmart_database

    jobtype = jobtype.lower() if jobtype else None
    filename = ctx.obj.get("filename")
    molecules = ctx.obj.get("molecules")
    if jobtype not in REQUIRED_STRUCTURES or not filename or not molecules:
        return
    if last_only or ctx.obj.get("molecule_indices") is None:
        molecules = molecules[-1:]

    required = REQUIRED_STRUCTURES[jobtype]
    if is_chemsmart_database(filename):
        options = ctx.parent.params
        checks = [
            FrequencyCheck.from_database(
                filename,
                molecule,
                record_index=options.get("record_index"),
                record_id=options.get("record_id"),
                structure_id=options.get("structure_id"),
                required=required,
            )
            for molecule in molecules
        ]
    else:
        checks = [
            FrequencyCheck.from_file(filename, molecule, required=required)
            for molecule in molecules
        ]

    warnings = []
    for check in checks:
        if not check.passed:
            if check.has_all_frequencies:
                advice = "Optimize the structure again"
            elif is_chemsmart_database(filename):
                advice = "Assemble the database again"
            else:
                advice = "Check that the file is complete"
            raise click.ClickException(
                f"{check.message} {advice}, or use "
                f"--no-checks-on-frequencies after '{ctx.info_name}' to "
                f"run anyway."
            )
        if check.applies and not check.has_frequencies:
            warnings.append(check.message)
    for message in dict.fromkeys(warnings):  # once for several structures
        logger.warning(message)


def freeze_atoms_on_copy(freeze_atoms):
    """Return a ``prepare_molecule`` hook for ``build_jobs`` that freezes atoms.

    The hook gives a copy of each structure, with the 1-indexed atoms in
    ``freeze_atoms`` (e.g. ``"1-3,5"``) frozen, or a plain copy when
    ``freeze_atoms`` is None. Copying keeps structures that several jobs
    share unchanged.
    """
    frozen_atoms = (
        None
        if freeze_atoms is None
        else get_list_from_string_range(freeze_atoms)
    )

    def prepare_molecule(molecule):
        molecule = molecule.copy()
        if frozen_atoms is not None:
            molecule.frozen_atoms = convert_list_to_gaussian_frozen_list(
                frozen_atoms, molecule
            )
        return molecule

    return prepare_molecule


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
