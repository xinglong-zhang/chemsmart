"""Reusable Click options for Iterate input commands."""

import functools

import click

from chemsmart.jobs.iterate.settings import (
    DEFAULT_OUTPUT_MODE,
    ITERATE_OUTPUT_MODES,
    normalize_output_mode,
    resolve_iterate_outputfile,
)


def click_iterate_execution_options(f):
    """Common execution options for Iterate input commands."""

    @click.option(
        "--output-mode",
        default=DEFAULT_OUTPUT_MODE,
        type=click.Choice(
            list(ITERATE_OUTPUT_MODES),
            case_sensitive=False,
        ),
        show_default=True,
        help="Output delivery mode: 'merged' writes a single multi-structure "
        ".xyz file; 'zip' writes a compressed .zip archive containing one "
        "<label>.xyz entry per combination.",
    )
    @click.option(
        "-t",
        "--timeout",
        default=120,
        type=click.IntRange(min=1),
        show_default=True,
        help="Timeout in seconds for each worker process.",
    )
    @click.option(
        "-cm",
        "--combination-mode",
        default="independent",
        type=click.Choice(
            ["independent", "global"],
            case_sensitive=False,
        ),
        show_default=True,
        help="Combination strategy for skeleton slots. "
        "Each slot specifies a group number; only substituents belonging to "
        "that group are candidates for the slot. "
        "Each position includes a 'None' (keep original) option. "
        "'independent' (default): each slot is expanded separately. "
        "'global': all slots combined via single Cartesian product.",
    )
    @click.option(
        "-o",
        "--outputfile",
        default=None,
        type=str,
        help="Output path or stem (.xyz in merged mode, .zip in zip mode). "
        "Defaults to <configuration_stem>_iterate for YAML input and "
        "iterate_iterate for direct input.",
    )
    @functools.wraps(f)
    def wrapper_iterate_execution_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_iterate_execution_options


def click_iterate_combination_options(f):
    """Common combination-generation options for Iterate inputs."""

    @click.option(
        "-mins",
        "--min-substituted-sites",
        default=None,
        type=click.IntRange(min=1),
        help="Minimum number of substituted skeleton attachment sites per "
        "combination. Unset defaults to 1.",
    )
    @click.option(
        "-maxs",
        "--max-substituted-sites",
        default=None,
        type=click.IntRange(min=0),
        help="Maximum number of substituted skeleton attachment sites per "
        "combination. Unset or 0 means unlimited.",
    )
    @click.option(
        "-es",
        "--exact-substituted-sites",
        default=None,
        type=click.IntRange(min=1),
        help="Exact number of substituted skeleton attachment sites per "
        "combination. Cannot be combined with -mins or -maxs.",
    )
    @functools.wraps(f)
    def wrapper_iterate_combination_options(*args, **kwargs):
        return f(*args, **kwargs)

    return wrapper_iterate_combination_options


def validate_iterate_combination_options(
    ctx,
    *,
    min_substituted_sites: int | None,
    max_substituted_sites: int | None,
    exact_substituted_sites: int | None,
) -> None:
    """Validate Iterate substituted-site combination options."""
    source_min = ctx.get_parameter_source("min_substituted_sites")
    source_max = ctx.get_parameter_source("max_substituted_sites")
    source_exact = ctx.get_parameter_source("exact_substituted_sites")

    has_min = (
        source_min == click.core.ParameterSource.COMMANDLINE
        or min_substituted_sites is not None
    )
    has_max = (
        source_max == click.core.ParameterSource.COMMANDLINE
        or max_substituted_sites is not None
    )
    has_exact = (
        source_exact == click.core.ParameterSource.COMMANDLINE
        or exact_substituted_sites is not None
    )

    if has_exact and (has_min or has_max):
        raise click.UsageError(
            "Option '-es' / '--exact-substituted-sites' cannot be combined "
            "with '-mins' / '--min-substituted-sites' or "
            "'-maxs' / '--max-substituted-sites'."
        )

    if (
        min_substituted_sites is not None
        and max_substituted_sites is not None
        and max_substituted_sites > 0
        and min_substituted_sites > max_substituted_sites
    ):
        raise click.UsageError(
            f"Option '-mins' / '--min-substituted-sites' "
            f"({min_substituted_sites}) cannot be greater than "
            f"'-maxs' / '--max-substituted-sites' ({max_substituted_sites})."
        )


def validate_iterate_output_path(
    *,
    outputfile: str | None,
    output_mode: str,
) -> str:
    """Validate ``--output-mode`` and optional ``-o/--outputfile`` path."""
    try:
        normalized_mode = normalize_output_mode(output_mode)
        if outputfile is not None:
            resolve_iterate_outputfile(outputfile, normalized_mode)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc
    return normalized_mode
