import logging
import os

import yaml

from chemsmart.utils.utils import update_dict_with_existing_keys

logger = logging.getLogger(__name__)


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


def read_molecular_job_yaml(
    filename, program="gaussian", gas_phase_jobs=None, sp_jobs=None
):
    """Read a project YAML into one settings dict per jobtype.

    Args:
        filename: Path to the project YAML.
        program: Program whose settings class supplies the default schema.
        gas_phase_jobs: Jobtypes fed by the ``gas:`` section. ``None`` keeps
            the historical Gaussian/ORCA list, so existing callers are
            unaffected.
        sp_jobs: Jobtypes fed by the ``solv:`` section. ``None`` keeps
            ``["sp"]``.

    A program that supports only a few jobtypes should pass its own lists
    rather than inheriting the 15-entry default, which would fabricate
    configs for jobtypes it cannot run.
    """
    # The program's built-in defaults set which keys a project may use; a
    # ``defaults.yaml`` beside the project file overrides their values (and
    # may add keys). It must not narrow the keys: the packaged templates ship
    # one, so a project using a key it omits (e.g. ORCA ``scf_tol``) would
    # otherwise be rejected.
    file_directory = os.path.dirname(filename)
    default_file = os.path.join(file_directory, "defaults.yaml")
    default_config = {}
    if program == "gaussian":
        from chemsmart.settings.gaussian import GaussianJobSettings

        default_config = dict(GaussianJobSettings.default().__dict__)
    elif program == "orca":
        from chemsmart.settings.orca import ORCAJobSettings

        default_config = dict(ORCAJobSettings.default().__dict__)
    elif program == "pyscf":
        from chemsmart.jobs.pyscf.settings import PySCFJobSettings

        default_config = dict(PySCFJobSettings.default().__dict__)
    elif program == "xtb":
        from chemsmart.jobs.xtb.settings import XTBJobSettings

        default_config = dict(XTBJobSettings.default().__dict__)
    # other programs may be implemented in future
    if os.path.exists(default_file):
        with open(default_file, encoding="utf-8") as f:
            default_config.update(yaml.safe_load(f) or {})
    else:
        logger.debug(
            f"No defaults.yaml beside {filename}; using the built-in "
            f"{program} defaults."
        )
    logger.debug(f"Using the following pre-set defaults: \n{default_config}")

    # job types
    if gas_phase_jobs is None:
        gas_phase_jobs = [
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
            "neb",  # NEB uses gas settings, with NEB options from CLI
        ]
    else:
        gas_phase_jobs = list(gas_phase_jobs)
    sp_job = ["sp"] if sp_jobs is None else list(sp_jobs)
    td_job = ["td"]
    qmmm_job = ["qmmm"]
    all_jobs = gas_phase_jobs + sp_job + td_job

    # read in project config
    with open(filename, encoding="utf-8") as f:
        project_config = yaml.safe_load(f)
        logger.debug(
            f"Project settings from yaml {filename}: \n{project_config}"
        )

    # populate job settings for different jobs
    all_project_configs = {}  # store all job settings in a dict

    # check if solv settings exist
    solv_config = project_config.get("solv", None)

    # check if separate gas phase settings exist
    gas_config = project_config.get("gas", None)
    qmmm_config = project_config.get("qmmm", None)

    if gas_config is None:
        # no settings for gas phase; using
        # implicit solvation model for all jobs
        # (except td and qmmm, which will use their own configurations)
        for job in all_jobs:
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], solv_config
            )
    else:
        # settings for gas phase exist - also solv settings exist
        for job in gas_phase_jobs:  # jobs using gas config
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], gas_config
            )
            try:
                # Try updating with gas_config first
                all_project_configs[job] = update_dict_with_existing_keys(
                    all_project_configs[job], gas_config
                )
            except Exception as e:
                logger.warning(
                    f"Updating job '{job}' with gas_config failed ({e}). "
                    f"Falling back to qmmm_config."
                )
                # Fallback: try updating with qmmm_config
                all_project_configs[job] = update_dict_with_existing_keys(
                    all_project_configs[job], qmmm_config
                )
        for job in sp_job:  # jobs using solv config
            all_project_configs[job] = (
                default_config.copy()
            )  # populate defaults
            # turn off freq calculation for single point calculations
            all_project_configs[job]["freq"] = False
            all_project_configs[job]["jobtype"] = job  # update jobtype
            all_project_configs[job] = update_dict_with_existing_keys(
                all_project_configs[job], solv_config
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
