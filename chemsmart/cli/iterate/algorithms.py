"""Shared Iterate algorithm CLI subcommands."""

import click

from chemsmart.jobs.iterate.settings import (
    ETKDG_FORCE_FIELDS,
    JLGO_QUALITY_MODES,
    get_algorithm_spec,
)
from chemsmart.utils.cli import MyCommand

ALGORITHM_OVERRIDE_HELP = """\
The algorithm subcommand selects the final algorithm. If the input config
selects the same algorithm, CLI options that are not passed keep the input
config values. If the CLI switches to a different algorithm, options from the
other algorithm are discarded and this algorithm starts from its defaults.
Explicit CLI options always have the highest priority.
"""

JLGO_HELP = (
    "Run Joint Lagrange Geometry Optimization (JLGO).\n\n"
    "JLGO attaches one or more substituents in a single joint optimization. "
    "It is\n"
    "useful when substituent placements should be optimized together instead "
    "of\n"
    "independently sampled by ETKDG.\n\n"
    f"{ALGORITHM_OVERRIDE_HELP}"
    "Example:\n\n"
    "\b\n"
    "chemsmart run iterate yaml -f config.yaml jlgo --max-starts 16\n"
    "chemsmart run iterate direct -skf core.gjf -skg '[1]' "
    "-subf Me.gjf -subi 1 -subg '[1]' jlgo --max-starts 16\n"
)

ETKDG_HELP = (
    "Optimize substituent positions with the RDKit ETKDGv3 algorithm.\n\n"
    "ETKDG embeds candidate substituent geometries with RDKit distance "
    "geometry. The\n"
    "default local mode keeps skeleton atoms fixed and re-embeds the "
    "substituent;\n"
    "``--global`` re-embeds the whole molecule.\n\n"
    f"{ALGORITHM_OVERRIDE_HELP}"
    "Example:\n\n"
    "\b\n"
    "chemsmart run iterate yaml -f config.yaml etkdg --num-conformers 50\n"
    "chemsmart run iterate direct -skf core.gjf -skg '[1]' "
    "-subf Me.gjf -subi 1 -subg '[1]' etkdg --num-conformers 50\n"
)

# Canonical mapping from Click parameter name -> AlgorithmSpec option key.
ALGORITHM_CLI_OPTION_MAPS: dict[str, dict[str, str]] = {
    "jlgo": {
        "quality_mode": "quality_mode",
        "adaptive_sampling": "use_adaptive_sampling",
        "link_sphere_samples": "n_link_sphere",
        "orientation_sphere_samples": "n_orientation_sphere",
        "axial_samples": "n_axial",
        "candidate_pool_size": "candidate_pool_size",
        "preselect": "preselect",
        "beam_width": "beam_width",
        "max_starts": "max_starts",
        "slsqp_maxiter": "slsqp_maxiter",
    },
    "etkdg": {
        "global": "use_global_optimization",
        "num_conformers": "num_conformers",
        "random_seed": "random_seed",
        "max_iterations": "max_iterations",
        "random_coords": "use_random_coordinates",
        "enforce_chirality": "enforce_chirality",
        "force_field": "force_field",
    },
}


def collect_cli_options(algorithm_name: str, cli_values: dict) -> dict:
    """Map explicitly passed Click values to spec keys, rejecting extras."""
    if algorithm_name not in ALGORITHM_CLI_OPTION_MAPS:
        raise ValueError(f"Unknown CLI algorithm '{algorithm_name}'.")
    option_map = ALGORITHM_CLI_OPTION_MAPS[algorithm_name]
    unexpected = set(cli_values) - set(option_map)
    if unexpected:
        raise ValueError(
            f"Unexpected CLI parameter(s) for algorithm '{algorithm_name}': "
            f"{sorted(unexpected)}."
        )
    return {
        option_map[param_name]: value
        for param_name, value in cli_values.items()
        if value is not None
    }


def register_iterate_algorithm_commands(parent, build_job):
    """Register shared Iterate algorithm subcommands on an input group."""
    jlgo_defaults = get_algorithm_spec("jlgo").default_options
    etkdg_defaults = get_algorithm_spec("etkdg").default_options

    jlgo_adaptive_default = (
        "--adaptive-sampling"
        if jlgo_defaults["use_adaptive_sampling"]
        else "--no-adaptive-sampling"
    )
    etkdg_embed_default = (
        "global" if etkdg_defaults["use_global_optimization"] else "local"
    )
    etkdg_random_coords_default = (
        "--random-coords"
        if etkdg_defaults["use_random_coordinates"]
        else "--no-random-coords"
    )
    etkdg_chirality_default = (
        "--enforce-chirality"
        if etkdg_defaults["enforce_chirality"]
        else "--no-enforce-chirality"
    )

    @parent.command(name="jlgo", cls=MyCommand, help=JLGO_HELP)
    @click.option(
        "--quality-mode",
        type=click.Choice(list(JLGO_QUALITY_MODES)),
        default=None,
        help=(
            "Structural quality policy "
            f"(default: {jlgo_defaults['quality_mode']}). strict rejects "
            "quality failures; warn finishes the search and exports the best "
            "hard-feasible candidate if none passes; off disables quality "
            "rejection and repair. Metrics are retained in the run report."
        ),
    )
    @click.option(
        "--adaptive-sampling/--no-adaptive-sampling",
        default=None,
        help=(
            "Run a fixed coarse sampling stage first; the six full-stage "
            "sampling/pruning options (--link-sphere-samples, "
            "--orientation-sphere-samples, --axial-samples, "
            "--candidate-pool-size, --preselect, --beam-width) only take "
            "effect when the coarse stage does not produce an acceptable "
            f"optimized structure (default: {jlgo_adaptive_default}). "
            "--max-starts and --slsqp-maxiter always apply. Use "
            "--no-adaptive-sampling to always apply the full sampling "
            "parameters."
        ),
    )
    @click.option(
        "--link-sphere-samples",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Full-stage number of linking-atom bond-sphere position samples "
            f"(default: {jlgo_defaults['n_link_sphere']})."
        ),
    )
    @click.option(
        "--orientation-sphere-samples",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Full-stage number of substituent principal-axis direction "
            f"samples (default: {jlgo_defaults['n_orientation_sphere']})."
        ),
    )
    @click.option(
        "--axial-samples",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Number of axial rotations per orientation direction "
            f"(default: {jlgo_defaults['n_axial']})."
        ),
    )
    @click.option(
        "--candidate-pool-size",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Per-substituent candidate pool size kept after region exclusion "
            f"(default: {jlgo_defaults['candidate_pool_size']})."
        ),
    )
    @click.option(
        "--preselect",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Top joint combinations fed into greedy start selection "
            f"(default: {jlgo_defaults['preselect']})."
        ),
    )
    @click.option(
        "--beam-width",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Beam width retained per layer during feasible-domain pruning "
            f"(default: {jlgo_defaults['beam_width']})."
        ),
    )
    @click.option(
        "--max-starts",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Maximum number of 6K-dimensional joint starts handed to SLSQP "
            f"(default: {jlgo_defaults['max_starts']})."
        ),
    )
    @click.option(
        "--slsqp-maxiter",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Maximum SLSQP iterations per start "
            f"(default: {jlgo_defaults['slsqp_maxiter']})."
        ),
    )
    @click.pass_context
    def jlgo(ctx, **cli_values):
        """Run Joint Lagrange Geometry Optimization (JLGO)."""
        cli_options = collect_cli_options("jlgo", cli_values)
        return build_job(
            ctx,
            cli_algorithm_name="jlgo",
            cli_options=cli_options,
        )

    @parent.command(name="etkdg", cls=MyCommand, help=ETKDG_HELP)
    @click.option(
        "--global/--local",
        default=None,
        help=(
            f"Embedding mode (default: {etkdg_embed_default}). 'local' keeps "
            "the skeleton fixed and only re-embeds the substituent; 'global' "
            "re-embeds every atom."
        ),
    )
    @click.option(
        "--num-conformers",
        default=None,
        type=click.IntRange(min=1),
        help=(
            "Number of ETKDG conformers to try per attachment; the "
            "lowest-energy one is kept "
            f"(default: {etkdg_defaults['num_conformers']})."
        ),
    )
    @click.option(
        "--random-seed",
        default=None,
        type=int,
        help=(
            "Base RDKit random seed (-1 for a non-reproducible random seed; "
            f"default: {etkdg_defaults['random_seed']})."
        ),
    )
    @click.option(
        "--max-iterations",
        default=None,
        type=click.IntRange(min=0),
        help=(
            "Maximum ETKDG embedding iterations (0 uses the RDKit default; "
            f"default: {etkdg_defaults['max_iterations']})."
        ),
    )
    @click.option(
        "--random-coords/--no-random-coords",
        default=None,
        help=(
            "Start embedding from random coordinates (usually more robust; "
            f"default: {etkdg_random_coords_default})."
        ),
    )
    @click.option(
        "--enforce-chirality/--no-enforce-chirality",
        default=None,
        help=(
            "Enforce the input chirality during embedding "
            f"(default: {etkdg_chirality_default})."
        ),
    )
    @click.option(
        "--force-field",
        default=None,
        type=click.Choice(
            list(ETKDG_FORCE_FIELDS),
            case_sensitive=False,
        ),
        help=(
            "Optional force-field post-optimization after embedding "
            f"(default: {etkdg_defaults['force_field']})."
        ),
    )
    @click.pass_context
    def etkdg(ctx, **cli_values):
        """Optimize substituent positions with the RDKit ETKDGv3 algorithm."""
        cli_options = collect_cli_options("etkdg", cli_values)
        return build_job(
            ctx,
            cli_algorithm_name="etkdg",
            cli_options=cli_options,
        )
