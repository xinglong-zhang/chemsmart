"""Build Gaussian fragment guesses with optional wavefunction stabilization."""

import click
from click.core import ParameterSource

from chemsmart.cli.gaussian.gaussian import (
    click_gaussian_irc_options,
    click_gaussian_jobtype_options,
    click_gaussian_stability_option,
    gaussian,
)
from chemsmart.cli.job import click_frequency_check_options, click_job_options
from chemsmart.cli.utils import (
    check_source_frequencies,
    job_label_from_context,
    parse_fragment_ids,
    parse_fragment_option,
)
from chemsmart.io.gaussian.input import Gaussian16Input
from chemsmart.jobs.gaussian.fragment import GaussianFragmentJob
from chemsmart.jobs.gaussian.settings import GaussianFragmentJobSettings
from chemsmart.utils.cli import (
    MyCommand,
    get_setting_from_jobtype_for_gaussian,
    update_irc_label,
)


@gaussian.command("fragment", cls=MyCommand)
@click_job_options
@click_frequency_check_options
@click_gaussian_jobtype_options
@click_gaussian_irc_options
@click.option(
    "-fi",
    "--fragment-ids",
    help="Groups of 1-based atom indices, e.g. '[[1,4-10],[2,3]]'.",
)
@click.option(
    "-fc",
    "--fragment-charges",
    help="Charges in fragment order, e.g. '[1,-1]'.",
)
@click.option(
    "-fm",
    "--fragment-multiplicities",
    help="Signed multiplicities in fragment order, e.g. '[2,-2]'.",
)
@click_gaussian_stability_option
@click.pass_context
def fragment(
    ctx,
    jobtype,
    fragment_ids,
    fragment_charges,
    fragment_multiplicities,
    stable,
    coordinates,
    step_size,
    num_steps,
    predictor,
    recorrect,
    recalc_step,
    direction,
    maxpoints,
    maxcycles,
    stepsize,
    flat_irc,
    checks_on_frequencies,
    **kwargs,
):
    """Fragment guess -> stability step -> task.

    Read fragments from .com/.gjf, or supply all three fragment options.
    Every continuation uses the same checkpoint and Guess=Read.

    Supported continuations: opt, ts, modred, scan, sp, irc, td, wbi, nci.
    """
    if checks_on_frequencies:
        check_source_frequencies(ctx, jobtype)

    if jobtype is None:
        raise click.BadParameter(
            "Provide -j/--jobtype, as for a link job.", param_hint="--jobtype"
        )
    jobtype = jobtype.lower()
    if jobtype not in GaussianFragmentJobSettings.CONTINUATION_TYPES:
        raise click.BadParameter(
            f"Unsupported job type: {jobtype}", param_hint="--jobtype"
        )
    try:
        settings = get_setting_from_jobtype_for_gaussian(
            ctx.obj["project_settings"],
            jobtype,
            coordinates,
            step_size,
            num_steps,
        )
    except (AssertionError, SyntaxError, ValueError) as exc:
        raise click.UsageError(str(exc)) from exc
    if settings is None:
        raise click.UsageError(
            f"The selected Gaussian project has no settings for '{jobtype}'."
        )
    settings = settings.merge(
        ctx.obj["job_settings"], keywords=ctx.obj["keywords"]
    )
    input_ids = None
    charges = parse_fragment_option(fragment_charges, "--fragment-charges")
    multiplicities = parse_fragment_option(
        fragment_multiplicities, "--fragment-multiplicities"
    )
    filename = ctx.obj.get("filename")
    source = None
    if filename and filename.lower().endswith(Gaussian16Input.EXTENSIONS):
        source = Gaussian16Input(filename)
        try:
            if fragment_ids is None:
                input_ids = source.fragment_ids
            if charges is None or multiplicities is None:
                pairs = source.fragment_charge_multiplicities
                if pairs:
                    input_charges, input_multiplicities = zip(*pairs)
                    if charges is None:
                        charges = input_charges
                    if multiplicities is None:
                        multiplicities = input_multiplicities
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
    settings_kwargs = settings.__dict__.copy()
    if jobtype == "irc":
        irc_options = dict(
            predictor=predictor,
            recorrect=recorrect,
            recalc_step=recalc_step,
            direction=direction,
            maxpoints=maxpoints,
            maxcycles=maxcycles,
            stepsize=stepsize,
            flat_irc=flat_irc,
        )
        # A replayed Click default would override the IRC project setting.
        recorded_options = ctx.obj["subcommand"][-1]["kwargs"]
        for name, value in irc_options.items():
            if ctx.get_parameter_source(name) == ParameterSource.DEFAULT:
                recorded_options.pop(name, None)
            else:
                settings_kwargs[name] = value
    molecules = ctx.obj["molecules"]
    if not molecules:
        raise click.UsageError(
            "Select at least one structure for the fragment job."
        )
    indices = ctx.obj.get("molecule_indices")
    selected = (
        list(zip(molecules, indices))
        if indices is not None
        else [(molecules[-1], None)]
    )
    jobs = []
    for molecule, index in selected:
        prefix = f"Structure {index}. " if index is not None else ""
        try:
            ids = (
                input_ids
                if fragment_ids is None
                else parse_fragment_ids(fragment_ids, molecule.num_atoms)
            )
            fragment_settings = GaussianFragmentJobSettings(
                fragment_ids=ids,
                fragment_charges=charges,
                fragment_multiplicities=multiplicities,
                stable=stable,
                **settings_kwargs,
            )
            job_type_part = (
                update_irc_label(
                    label="irc",
                    direction=fragment_settings.direction,
                    flat_irc=fragment_settings.flat_irc
                    and fragment_settings.direction is not None,
                )
                if jobtype == "irc"
                else jobtype
            )
            # the structure index, if any, follows the base:
            # mol_idx2_opt_fragment
            label = str(
                job_label_from_context(ctx)
                .with_parts(job_type_part, "fragment")
                .indexed(index)
            )
            jobs.append(
                GaussianFragmentJob(
                    molecule=molecule,
                    settings=fragment_settings,
                    label=label,
                    jobrunner=ctx.obj["jobrunner"],
                    submission_index=index,
                    **kwargs,
                )
            )
        except click.BadParameter as exc:
            exc.message = prefix + exc.message
            raise
        except ValueError as exc:
            raise click.ClickException(f"{prefix}{exc}") from exc
    return jobs if len(jobs) > 1 else jobs[0]
