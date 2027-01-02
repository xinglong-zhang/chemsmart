import logging
import os

import yaml

from chemsmart.settings.user import PROJECT_DEFAULTS_NAME
from chemsmart.utils.utils import update_dict_with_existing_keys

logger = logging.getLogger(__name__)

# Older names of project YAML sections, still accepted, and their new names.
OLD_PROJECT_SECTION_NAMES = {"gas": "opt", "solv": "sp"}


class MolecularJobSettings:
    """Common base job settings for molecular
    systems using Gaussian and ORCA jobs."""

    def __init__(
        self,
        ab_initio=None,
        functional=None,
        dispersion=None,
        basis=None,
        semiempirical=None,
        defgrid=None,
        charge=None,
        multiplicity=None,
        freq=True,
        numfreq=False,
        jobtype=None,
        title=None,
        solvent_model=None,
        solvent_id=None,
        additional_route_parameters=None,
        route_to_be_written=None,
        modred=None,
        gen_genecp_file=None,
        heavy_elements=None,
        heavy_elements_basis=None,
        light_elements_basis=None,
        custom_solvent=None,
        forces=False,
        input_string=None,
        **kwargs,
    ):
        self.ab_initio = ab_initio
        self.functional = functional
        self.dispersion = dispersion
        self.basis = basis
        self.semiempirical = semiempirical
        self.defgrid = defgrid
        self.charge = charge
        self.multiplicity = multiplicity
        self.freq = freq
        self.numfreq = numfreq
        self.jobtype = jobtype
        self.title = title
        self.solvent_model = solvent_model
        self.solvent_id = solvent_id
        self.additional_route_parameters = additional_route_parameters
        self.route_to_be_written = route_to_be_written
        self.modred = modred
        self.gen_genecp_file = gen_genecp_file
        self.heavy_elements = heavy_elements
        self.heavy_elements_basis = heavy_elements_basis
        self.light_elements_basis = light_elements_basis

        if custom_solvent is not None:
            if not isinstance(custom_solvent, str):
                raise ValueError(
                    "Custom solvent parameters must be a string! It can be either a string"
                    "giving the path of the custom solvent file or the custom solvent parameters"
                    "in free string format."
                )
            if os.path.exists(custom_solvent) and os.path.isfile(
                custom_solvent
            ):
                self.set_custom_solvent_via_file(custom_solvent)
            else:
                self.custom_solvent = custom_solvent
            # check that the last line of custom_solvent
            # is empty, if not, add an empty line
            if self.custom_solvent[-1] != "\n":
                self.custom_solvent += "\n"
            logger.debug(f"Custom solvent parameters: {self.custom_solvent}")
        else:
            self.custom_solvent = None

        self.forces = forces
        self.input_string = input_string

    def remove_solvent(self):
        self.solvent_model = None
        self.solvent_id = None
        self.custom_solvent = None

    def update_solvent(self, solvent_model=None, solvent_id=None):
        """Update solvent model and solvent identity for implicit solvation.

        Solvent models available: ['pcm', 'iefpcm',
        'cpcm', 'smd', 'dipole', 'ipcm', 'scipcm'].
        """
        # update only if not None; do not update to default value of None
        if solvent_model is not None:
            self._check_solvent(solvent_model)
            self.solvent_model = solvent_model

        if solvent_id is not None:
            self.solvent_id = solvent_id

    def _check_solvent(self, solvent_model):
        pass

    def modify_solvent(self, remove_solvent=False, **kwargs):
        if not remove_solvent:
            self.update_solvent(**kwargs)
        else:
            self.remove_solvent()

    def set_custom_solvent_via_file(self, filename):
        if not os.path.exists(os.path.expanduser(filename)):
            raise ValueError(f"File {filename} does not exist!")

        # path to the file for custom_solvent parameters
        with open(filename, encoding="utf-8") as f:
            lines = f.readlines()

        lines = [line.strip() for line in lines]

        self.custom_solvent = "\n".join(lines)

    @classmethod
    def from_dict(cls, settings_dict):
        return cls(**settings_dict)

    @classmethod
    def from_database(
        cls,
        filepath,
        record_index=None,
        record_id=None,
        structure_index="-1",
        structure_id=None,
    ):
        """Create job settings from a chemsmart database file.

        With record selectors (record_index/record_id), this reconstructs
        source metadata from the selected record and charge/multiplicity from
        the selected structure.
        With a global structure selector (structure_id), this uses defaults
        and fills only charge/multiplicity from the selected structure.
        """
        from chemsmart.database.database import Database
        from chemsmart.database.utils import resolve_record
        from chemsmart.utils.utils import string2index_1based

        if not os.path.isfile(filepath):
            raise FileNotFoundError(f"Database file not found: {filepath}")

        db = Database(filepath)
        record_selected = record_index is not None or record_id is not None
        if structure_id is not None and record_selected:
            raise ValueError(
                "Use either structure_id or record_index/record_id, not both."
            )

        settings = cls.default()

        if structure_id is not None:
            full_sid = db.get_structure_by_partial_id(structure_id)
            structure = db.get_structure(full_sid)
            if structure is None:
                raise ValueError(
                    f"No structure found with ID '{structure_id}'."
                )
            settings.charge = structure.get("charge")
            settings.multiplicity = structure.get("multiplicity")
            settings.title = (
                "Job prepared from chemsmart database "
                f"{os.path.basename(filepath)}"
            )
            logger.info(
                "Created JobSettings from database: "
                f"charge={settings.charge}, "
                f"multiplicity={settings.multiplicity}"
            )
            return settings

        record = resolve_record(
            db,
            record_index=record_index,
            record_id=record_id,
            return_list=False,
        )
        if record is None:
            return None

        meta = record.get("meta", {})
        molecules = record.get("molecules", [])
        selected_index = string2index_1based(str(structure_index))
        if isinstance(selected_index, slice):
            raise ValueError(
                "Database-aware jobs support one structure at a time."
            )
        try:
            structure = molecules[selected_index] if molecules else {}
        except IndexError as exc:
            raise ValueError(
                f"Structure index {structure_index} out of range for "
                "selected record."
            ) from exc
        settings.charge = structure.get("charge")
        settings.multiplicity = structure.get("multiplicity")
        settings.functional = meta.get("method")
        settings.basis = meta.get("basis")
        settings.jobtype = meta.get("jobtype")
        settings.solvent_model = meta.get("solvent_model")
        settings.solvent_id = meta.get("solvent_id")
        settings.custom_solvent = meta.get("custom_solvent")
        settings.title = (
            "Job prepared from chemsmart database "
            f"{os.path.basename(filepath)}"
        )
        logger.info(
            "Created JobSettings from database: "
            f"charge={settings.charge}, "
            f"multiplicity={settings.multiplicity}"
        )
        return settings


def rename_old_project_sections(project_config, filename):
    """Return ``project_config`` with ``gas``/``solv`` named ``opt``/``sp``.

    Args:
        project_config (dict): Sections of a project YAML.
        filename (str): Path to the YAML, for the error message.

    Raises:
        ValueError: If a section is given under both names.
    """
    for old, new in OLD_PROJECT_SECTION_NAMES.items():
        if old in project_config and new in project_config:
            raise ValueError(
                f"Project {filename} has both '{new}' and '{old}', which is "
                f"the older name of the same section. Keep only '{new}'."
            )
    return {
        OLD_PROJECT_SECTION_NAMES.get(name, name): section
        for name, section in project_config.items()
    }


def read_molecular_job_yaml(
    filename, job_settings_class=None, opt_jobs=None, sp_jobs=None
):
    """Read a project YAML into one settings dict per jobtype.

    Args:
        filename: Path to the project YAML.
        job_settings_class: The program's job-settings class (e.g.
            ``GaussianJobSettings``); its ``default()`` supplies the
            built-in defaults and so the keys a project may use. ``None``
            starts from no defaults.
        opt_jobs: Jobtypes fed by the ``opt:`` section (older name
            ``gas:``). ``None`` keeps the historical Gaussian/ORCA list, so
            existing callers are unaffected.
        sp_jobs: Jobtypes fed by the ``sp:`` section (older name ``solv:``).
            ``None`` keeps ``["sp"]``.

    A program that supports only a few jobtypes should pass its own lists
    rather than inheriting the 15-entry default, which would fabricate
    configs for jobtypes it cannot run.
    """
    # The program's built-in defaults set which keys a project may use; a
    # ``defaults.yaml`` beside the project file overrides their values (and
    # may add keys). It must not narrow the keys: a project using a key it
    # omits (e.g. ORCA ``scf_tol``) would otherwise be rejected.
    file_directory = os.path.dirname(filename)
    default_file = os.path.join(
        file_directory, f"{PROJECT_DEFAULTS_NAME}.yaml"
    )
    default_config = (
        dict(job_settings_class.default().__dict__)
        if job_settings_class is not None
        else {}
    )
    if os.path.exists(default_file):
        with open(default_file, encoding="utf-8") as f:
            default_config.update(yaml.safe_load(f) or {})
    else:
        logger.debug(
            f"No defaults.yaml beside {filename}; using the built-in "
            "defaults only."
        )
    logger.debug(f"Using the following pre-set defaults: \n{default_config}")

    # job types
    if opt_jobs is None:
        opt_jobs = [
            "opt",
            "modred",
            "ts",
            "irc",
            "scan",
            "nci",
            "crest",
            "dias",
            "resp",
            "set",
            "traj",
            "uvvis",
            "wbi",
            "neb",  # NEB uses opt settings, with NEB options from CLI
        ]
    else:
        opt_jobs = list(opt_jobs)
    sp_job = ["sp"] if sp_jobs is None else list(sp_jobs)
    td_job = ["td"]
    qmmm_job = ["qmmm"]
    all_jobs = opt_jobs + sp_job + td_job

    # read in project config
    with open(filename, encoding="utf-8") as f:
        project_config = yaml.safe_load(f) or {}
        logger.debug(
            f"Project settings from yaml {filename}: \n{project_config}"
        )

    project_config = rename_old_project_sections(project_config, filename)

    # populate job settings for different jobs
    all_project_configs = {}  # store all job settings in a dict

    sp_config = project_config.get("sp", None)
    opt_config = project_config.get("opt", None)
    qmmm_config = project_config.get("qmmm", None)

    if opt_config is None and sp_config is None:
        raise ValueError(
            f"Project {filename} has no settings under 'opt' or 'sp' (older "
            "names 'gas' and 'solv')."
        )
    if "sp" not in project_config:
        raise ValueError(
            f"Project {filename} has no 'sp' section (older name 'solv'). "
            "Add one, or write 'sp: Null' to use the 'opt' settings for all "
            "jobs."
        )

    if opt_config is None or sp_config is None:
        # one of the two is Null (or opt is absent): the other configures
        # all jobs, except td and qmmm with a section of their own
        if opt_config is None:
            shared_config = sp_config
            missing, used = (
                "'opt' (older name 'gas')",
                "'sp' (older name 'solv')",
            )
        else:
            shared_config = opt_config
            missing, used = (
                "'sp' (older name 'solv')",
                "'opt' (older name 'gas')",
            )
        own_sections = [
            name for name in ("td", "qmmm") if project_config.get(name)
        ]
        exceptions = (
            f" except {' and '.join(own_sections)}" if own_sections else ""
        )
        logger.info(
            f"Project {filename} has no {missing} settings: all "
            f"jobs{exceptions} use its {used} settings, including solvent "
            "and freq."
        )
        for job in all_jobs:
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], shared_config
            )
    else:
        # opt settings exist - also sp settings exist
        for job in opt_jobs:  # jobs using opt config
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], opt_config
            )
            try:
                # Try updating with opt_config first
                all_project_configs[job] = update_dict_with_existing_keys(
                    all_project_configs[job], opt_config
                )
            except Exception as e:
                logger.warning(
                    f"Updating job '{job}' with opt_config failed ({e}). "
                    f"Falling back to qmmm_config."
                )
                # Fallback: try updating with qmmm_config
                all_project_configs[job] = update_dict_with_existing_keys(
                    all_project_configs[job], qmmm_config
                )
        for job in sp_job:  # jobs using sp config
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            # turn off freq calculation for single point calculations
            all_project_configs[job]["freq"] = False
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], sp_config
            )

    # check if td settings exist (optional)
    if "td" in project_config:
        td_config = project_config["td"]
        for job in td_job:  # jobs using td config s
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], td_config
            )

    # check if qmmm settings exist (optional)
    if "qmmm" in project_config:
        qmmm_config = project_config["qmmm"]
        for job in qmmm_job:  # jobs using qmmm config
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            all_project_configs[job]["jobtype"] = job  # update jobtype
            logger.debug(
                f"Updating qmmm job settings: {all_project_configs[job]} with {qmmm_config}"
            )
            for k, v in qmmm_config.items():
                logger.debug(f"Updating qmmm job settings: {k} with {v}")
                all_project_configs[job][k] = v

    return all_project_configs
