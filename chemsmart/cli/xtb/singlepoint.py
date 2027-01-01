import logging

import click

from chemsmart.cli.job import (
    click_frequency_check_options,
    click_job_options,
)
from chemsmart.cli.utils import build_jobs, check_source_frequencies
from chemsmart.cli.xtb.xtb import xtb
from chemsmart.utils.cli import MyCommand
from chemsmart.utils.utils import check_charge_and_multiplicity

logger = logging.getLogger(__name__)


@xtb.command("sp", cls=MyCommand)
@click_job_options
@click_frequency_check_options
@click.pass_context
def sp(ctx, skip_completed, checks_on_frequencies, **kwargs):
    """Run xTB single point calculations."""
    if checks_on_frequencies:
        check_source_frequencies(ctx, "sp")

    sp_settings = ctx.obj["project_settings"].sp_settings()
    sp_settings = sp_settings.merge(
        ctx.obj["job_settings"], keywords=ctx.obj["keywords"]
    )
    check_charge_and_multiplicity(sp_settings)
    logger.info(f"Final xTB sp settings: {sp_settings.__dict__}")

    from chemsmart.jobs.xtb.batch import XTBBatchJob
    from chemsmart.jobs.xtb.singlepoint import XTBSinglePointJob
    from chemsmart.utils.cli import sp_label_qualifier

    return build_jobs(
        ctx,
        XTBSinglePointJob,
        sp_settings,
        skip_completed,
        kwargs,
        batch_cls=XTBBatchJob,
        finalize_label=lambda label: label.qualified(
            sp_label_qualifier(sp_settings)
        ),
    )
