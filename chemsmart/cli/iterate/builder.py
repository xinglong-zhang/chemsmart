"""Input-neutral Iterate job construction."""

import logging
import shlex
import sys

import click

from chemsmart.jobs.iterate.job import IterateJob
from chemsmart.jobs.iterate.settings import (
    IterateJobSettings,
    resolve_algorithm_config,
)
from chemsmart.utils.cli import CtxObjArguments

logger = logging.getLogger(__name__)


def _option_key(param: click.Parameter) -> str:
    """Return the canonical option key for CtxObjArguments."""
    for opt in getattr(param, "opts", ()):
        if opt.startswith("--"):
            return opt[2:].replace("-", "_")
    return param.name


def _reconstruct_command_line(ctx) -> str:
    """Reconstruct the full CLI invocation from Click context metadata."""
    subcommands = (ctx.obj or {}).get("subcommand")
    if not subcommands:
        return " ".join(sys.argv)

    commands = list(subcommands)
    names = {cmd["name"] for cmd in commands}

    # ``run`` is a plain click.Group (not MyGroup), so it does not append
    # itself to ctx.obj["subcommand"]. Populate its metadata from the Click
    # parent chain when present so CtxObjArguments includes run-level options
    # (e.g. --server, --num-cores) and links ``iterate`` to its parent even
    # when ``run(cli_args)`` is invoked without ``prog_name`` (where Click
    # sets ``info_name`` to ``os.path.basename(sys.argv[0])``).
    parent = ctx
    while parent is not None:
        if (
            getattr(parent.command, "name", None) == "run"
            and "run" not in names
        ):
            run_info_name = parent.info_name
            commands = [
                (
                    {**cmd, "parent": "run"}
                    if cmd.get("parent") == run_info_name
                    else cmd
                )
                for cmd in commands
            ]
            run_cmd = {
                "name": "run",
                "parent": None,
                "kwargs": {
                    _option_key(param): {
                        "value": parent.params.get(param.name),
                        "nargs": param.nargs,
                        "is_multiple": getattr(param, "multiple", False),
                        "type": param.type,
                        "is_flag": getattr(param, "is_flag", False),
                        "is_argument": isinstance(param, click.Argument),
                        "secondary_opts": param.secondary_opts,
                    }
                    for param in parent.command.params
                    if param.name in parent.params
                },
            }
            commands.insert(0, run_cmd)
            names.add("run")
            break
        parent = parent.parent

    entry_point = (
        "run"
        if "run" in names
        else (
            "sub"
            if "sub" in names
            else "iterate" if "iterate" in names else None
        )
    )
    reconstructed = CtxObjArguments(
        commands, entry_point=entry_point
    ).reconstruct_command_line()
    return shlex.join(["chemsmart", *reconstructed])


def build_iterate_job(
    ctx, cli_algorithm_name=None, cli_options=None
) -> IterateJob:
    """Build an Iterate job from an already normalized input config."""
    data = ctx.obj["iterate"]
    config = data.get("config")
    if config is None:
        raise click.ClickException(
            "Iterate input adapter did not provide a normalized config."
        )

    nprocs = ctx.obj["jobrunner"].num_cores
    if nprocs < 1:
        raise click.BadParameter(
            "must be at least 1",
            param_hint="'-n' / '--num-cores'",
        )

    try:
        algorithm_config = resolve_algorithm_config(
            yaml_algorithm=config.get("algorithm"),
            cli_algorithm_name=cli_algorithm_name,
            cli_options=cli_options,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc))

    logger.debug(f"  Skeletons: {len(config['skeletons'])}")
    logger.debug(f"  Substituents: {len(config['substituents'])}")
    logger.debug(
        f"Using algorithm '{algorithm_config.name}' "
        f"with options {algorithm_config.options}"
    )
    logger.debug(f"  Combination mode: {data['combination_mode']}")

    job_settings = IterateJobSettings(
        config_file=data.get("config_file"),
        algorithm_config=algorithm_config,
        combination_mode=data["combination_mode"],
        min_substituted_sites=data.get("min_substituted_sites"),
        max_substituted_sites=data.get("max_substituted_sites"),
        exact_substituted_sites=data.get("exact_substituted_sites"),
    )
    job_settings.skeleton_list = config["skeletons"]
    job_settings.substituent_list = config["substituents"]

    job = IterateJob(
        settings=job_settings,
        jobrunner=ctx.obj.get("jobrunner"),
        nprocs=nprocs,
        timeout=data["timeout"],
        outputfile=data["outputfile"],
        separate_outputs=data["separate_outputs"],
        output_directory=data["directory"],
        command_line=_reconstruct_command_line(ctx),
        show_worker_logs=logger.isEnabledFor(logging.DEBUG),
        skip_completed=data["skip_completed"],
    )

    logger.debug(f"Created IterateJob with {nprocs} process(es)")
    return job
