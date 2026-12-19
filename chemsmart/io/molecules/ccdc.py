"""
Retrieve structures from the Cambridge Crystallographic Data Centre
(CCDC) by deposition number.

Two retrieval routes are supported, tried in order:

1. Local CSD Python API (preferred): if the licensed ``ccdc`` package
   (CSD Python API) is installed and activated, the structure is
   retrieved directly from the local CSD installation. In this case
   :meth:`CCDCReader.get_molecule` returns the deposited *discrete
   molecule* (e.g., one benzene molecule for CCDC 725244), which is
   what is normally needed as input for molecular quantum chemistry
   jobs.

   The CSD Python API requires a valid CSD licence. Depending on the
   installation, environment variables pointing to the CSD data and
   software may be needed (see the CSD Python API installation notes:
   https://downloads.ccdc.cam.ac.uk/documentation/API/installation_notes.html).
   These can be provided to CHEMSMART in the ``CCDC`` mapping of
   ``~/.chemsmart/usersettings.yaml`` (set ``CSDHOME`` with
   ``chemsmart config ccdc --folder <folder>``; see the documentation
   for the other variables); the variables are exported into the environment before the ``ccdc``
   package is imported.
2. HTTP CIF retrieval is available only with a configured direct CIF
   endpoint. Molecule retrieval additionally requires explicit opt-in to
   asymmetric-unit parsing, which can return an incomplete molecule.

"""

import logging
import os
import tempfile
from pathlib import Path
from tempfile import gettempdir

import requests
from requests.exceptions import HTTPError as RequestsHTTPError
from requests.exceptions import RequestException, Timeout
from tenacity import (
    retry,
    retry_if_exception_type,
    stop_after_attempt,
    wait_exponential,
)

logger = logging.getLogger(__name__)

# An automated CIF endpoint must be explicitly configured. The CCDC Access
# Structures search page is not a direct CIF download API.
CCDC_CIF_URL_TEMPLATE = os.environ.get("CCDC_CIF_URL_TEMPLATE")

# Placeholder for the CCDC installation folder (containing ``ccdc-software``
# and ``ccdc-data``) in the usersettings.yaml template. It is replaced by
# `chemsmart config ccdc --folder <folder>`, and values still under it are
# never exported.
CCDC_FOLDER_PLACEHOLDER = "/path/to/CCDC"
SITE_PACKAGES_PLACEHOLDER = "/path/to/site-packages"


def is_ccdc_placeholder(value):
    """Return True if ``value`` is, or lies under, a template placeholder
    (including the template's licence server ``SERVER-NAME:PORT``)."""
    value = str(value)
    return any(
        value == placeholder or value.startswith(placeholder + "/")
        for placeholder in (CCDC_FOLDER_PLACEHOLDER, SITE_PACKAGES_PLACEHOLDER)
    ) or value.endswith("//SERVER-NAME:PORT")


CSD_API_UNAVAILABLE_HINT = (
    "The licensed CSD Python API is unavailable. Install and activate it "
    "and configure CCDC settings with "
    "`chemsmart config ccdc --folder <CCDC_FOLDER>`. "
    "Alternatively download a CIF from https://www.ccdc.cam.ac.uk/structures/ "
    "and read it explicitly with Molecule.from_cif_file; it represents an "
    "asymmetric unit and may be an incomplete molecule."
)


def configure_csd_environment(envars=None):
    """
    Configure environment variables required by the CSD Python API.

    Reads environment variable definitions from the optional ``CCDC``
    mapping in the CHEMSMART user configuration file
    ``~/.chemsmart/usersettings.yaml`` and exports them into the process
    environment, so that the licensed CSD Python API (``ccdc`` package)
    can locate the CSD data and software. Values may contain ``~`` and
    ``$VARIABLES``, which are expanded. Variables that are already
    defined in the shell environment take precedence and are NOT
    overwritten.

    Args:
        envars (dict, optional): Mapping of CSD environment variable
            names to values. If None, the ``CCDC`` mapping is read from
            ``~/.chemsmart/usersettings.yaml`` via
            :class:`chemsmart.settings.user.CHEMSMARTUserSettings`.

    Returns:
        dict: Mapping of configured environment variables (empty dict
            if no ``CCDC`` section is configured).

    Raises:
        ValueError: If the ``CCDC`` section is not a flat mapping of
            variable names to values.
    """
    if envars is None:
        from chemsmart.settings.user import CHEMSMARTUserSettings

        envars = CHEMSMARTUserSettings().ccdc_envars

    if not isinstance(envars, dict):
        raise ValueError(
            "Invalid CSD environment configuration in "
            "~/.chemsmart/usersettings.yaml: expected the CCDC section "
            "to be a mapping of environment variable names to values, "
            "e.g. 'CCDC: {CSDHOME: /path/to/CCDC/ccdc-software}'."
        )

    env = {}
    for key, value in envars.items():
        if value is None:
            continue
        if is_ccdc_placeholder(value):
            logger.debug(
                f"{key} is still the template placeholder {value}; not "
                "exporting it. Set it with `chemsmart config ccdc "
                "--folder <folder>` or edit ~/.chemsmart/usersettings.yaml."
            )
            continue
        # expand ~ and $VARIABLES in the value
        env[str(key)] = os.path.expandvars(os.path.expanduser(str(value)))

    for key, value in env.items():
        if key in os.environ:
            # Name the variable only: values such as
            # CCDC_LICENSING_CONFIGURATION may hold an activation key.
            logger.debug(
                f"Keeping the existing environment variable {key} instead "
                "of the value from ~/.chemsmart/usersettings.yaml."
            )
        else:
            os.environ[key] = value

    if env:
        logger.info(
            f"Loaded {len(env)} CSD environment variable(s) from "
            f"~/.chemsmart/usersettings.yaml: {sorted(env)}"
        )
    else:
        logger.debug(
            "No CSD environment variables configured in the CCDC "
            "section of ~/.chemsmart/usersettings.yaml; using the "
            "current shell environment for the CSD Python API."
        )
    return env


class CCDCReader:
    """
    Reader for structures deposited in the CCDC/CSD, identified by
    CCDC deposition number.

    The reader owns the deposition number and the retrieval options
    (caching, HTTP timeout), so the same instance can export the CIF
    file and build the corresponding :class:`Molecule` without
    re-supplying these parameters.

    Args:
        deposition_number (str or int): CCDC deposition number
            (e.g., 1428476).
        cache (bool): Whether to cache downloaded/exported CIF files
            on disk. Default is True.
        timeout (int): Request timeout in seconds (HTTP route only).
            Default is 30.
        cache_dir (str or Path, optional): Directory for cached CIF files.

    Example:
        >>> reader = CCDCReader(725244)  # benzene
        >>> molecule = reader.get_molecule()
        >>> print(molecule.chemical_formula)  # 'C6H6'
    """

    DEFAULT_CACHE_DIR = Path(gettempdir()) / "chemsmart_ccdc_cache"

    def __init__(
        self, deposition_number, cache=True, timeout=30, cache_dir=None
    ):
        self.deposition_number = self._validate_deposition_number(
            deposition_number
        )
        self.cache = cache
        self.timeout = timeout
        self.cache_dir = (
            Path(cache_dir)
            if cache_dir is not None
            else self.DEFAULT_CACHE_DIR
        )

    @property
    def cached_file(self):
        """Path for the HTTP CIF cache; accessing it creates no files."""
        return self.cache_dir / f"{self.deposition_number}.cif"

    @property
    def _csd_cached_file(self):
        return self.cache_dir / f"{self.deposition_number}.csd.cif"

    @staticmethod
    def csd_api_available():
        """
        Check whether the local CSD Python API is installed and licensed.

        Environment variables from the CHEMSMART user configuration
        (the ``CCDC`` mapping in ``~/.chemsmart/usersettings.yaml``) are
        loaded before the check, see :func:`configure_csd_environment`.

        Returns:
            bool: True if the ``ccdc`` package can be imported and its
                licence check passes, False otherwise.
        """
        configure_csd_environment()
        try:
            import ccdc  # noqa: F401
        except ImportError as e:
            # csd-python-api is not installed in this Python environment
            logger.debug(
                f"CSD Python API (ccdc package) is not installed: {e}"
            )
            return False
        except RuntimeError as e:
            # csd-python-api is installed, but the CSD licence check failed
            logger.debug(f"CSD Python API licence check failed: {e}")
            return False
        return True

    @staticmethod
    def _validate_deposition_number(deposition_number):
        number = str(deposition_number).strip()
        if not number.isascii() or not number.isdecimal() or int(number) <= 0:
            raise ValueError(
                f"Invalid CCDC deposition number: {deposition_number}. "
                "Must be a positive integer."
            )
        return str(int(number))

    def get_molecule(self, fail_silently=False, allow_asymmetric_unit=False):
        """Retrieve a discrete molecule, or explicitly opt into CIF parsing.

        The CIF fallback returns an asymmetric unit, which may contain only
        part of a molecule. Uncached temporary files are removed after parsing.
        """
        from chemsmart.io.molecules.structure import Molecule

        try:
            if self.csd_api_available():
                entries = self._search_csd_entries()
                return self._molecule_from_csd_entry(entries[0])
            if not allow_asymmetric_unit:
                raise ValueError(CSD_API_UNAVAILABLE_HINT)
            logger.warning(
                "Reading an asymmetric unit; the molecule may be incomplete."
            )
            cif_path = self._fetch_http_cif()
            try:
                return Molecule.from_cif_file(cif_path)
            finally:
                if not self.cache:
                    Path(cif_path).unlink(missing_ok=True)
        except (ValueError, RequestException) as exc:
            if fail_silently:
                logger.info("CCDC retrieval failed: %s", exc)
                return None
            raise ValueError(
                f"Failed to retrieve structure from CCDC deposition "
                f"{self.deposition_number}: {exc}"
            ) from exc

    def fetch_cif(self):
        """Return a CIF path, preferring the local CSD over HTTP.

        With cache=False the caller owns the returned temporary file and must
        delete it when finished. Local and HTTP cache files are kept separate.
        """
        if self.csd_api_available():
            if self.cache and self._csd_cached_file.is_file():
                return str(self._csd_cached_file)
            return self._export_cif_via_csd_api()
        return self._fetch_http_cif()

    def _fetch_http_cif(self):
        if self.cache and self.cached_file.is_file():
            return str(self.cached_file)
        return self._download_cif_via_http()

    def _search_csd_entries(self):
        """
        Search the local CSD for entries matching this deposition
        number.

        Returns:
            list: List of ``ccdc.entry.Entry`` objects matching the
                deposition number.

        Raises:
            ValueError: If no structure in the CSD matches the
                deposition number.
        """
        from ccdc.search import TextNumericSearch

        searcher = TextNumericSearch()
        searcher.add_ccdc_number(int(self.deposition_number))
        hits = searcher.search()

        if not hits:
            raise ValueError(
                f"No structure found in the CSD for CCDC deposition "
                f"number {self.deposition_number}. Please verify the "
                "deposition number is correct."
            )

        if len(hits) > 1:
            logger.info(
                f"CCDC deposition {self.deposition_number} matched "
                f"{len(hits)} CSD entries; using the first entry: "
                f"{hits[0].entry.identifier}"
            )
        return [hit.entry for hit in hits]

    def _export_cif_via_csd_api(self):
        """
        Export the crystal structure of the matching CSD entry to a
        CIF file using the local CSD Python API.

        Returns:
            str: Path to the exported CIF file.
        """
        from ccdc.io import CrystalWriter

        entries = self._search_csd_entries()
        entry = entries[0]

        if self.cache:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            path = self._csd_cached_file
        else:
            with tempfile.NamedTemporaryFile(
                suffix=".cif", delete=False
            ) as tmp:
                path = Path(tmp.name)
        try:
            with CrystalWriter(str(path)) as writer:
                writer.write(entry.crystal)
        except Exception:
            if not self.cache:
                path.unlink(missing_ok=True)
            raise
        return str(path)

    @staticmethod
    def _molecule_from_csd_entry(entry):
        """
        Build a Molecule object from the discrete molecule of a CSD
        entry.

        Unlike parsing the exported CIF (which yields the
        crystallographic asymmetric unit), this uses ``entry.molecule``
        and therefore returns the deposited discrete molecule with its
        full set of atoms.

        Args:
            entry (ccdc.entry.Entry): A CSD entry.

        Returns:
            Molecule: Molecule object with symbols and 3D positions.

        Raises:
            ValueError: If the entry has no 3D coordinates.
        """
        from ase import Atoms

        from chemsmart.io.molecules.atoms import AtomsChargeMultiplicity

        csd_molecule = entry.molecule
        symbols = [atom.atomic_symbol for atom in csd_molecule.atoms]

        positions = []
        for atom in csd_molecule.atoms:
            if atom.coordinates is None:
                raise ValueError(
                    f"CSD entry {entry.identifier} has no 3D coordinates "
                    f"for atom {atom.label}; cannot build a 3D structure."
                )
            positions.append(tuple(atom.coordinates))

        logger.debug(
            f"Building molecule from CSD entry {entry.identifier} "
            f"({len(symbols)} atoms)"
        )
        ase_atoms = Atoms(symbols=symbols, positions=positions)
        return AtomsChargeMultiplicity.from_atoms(ase_atoms).to_molecule()

    @retry(
        reraise=True,
        stop=stop_after_attempt(3),  # Retry up to 3 times
        wait=wait_exponential(
            multiplier=1, min=2, max=10
        ),  # Wait 2, 4, then 8 seconds
        retry=retry_if_exception_type(Timeout),  # Retry on timeout
        before_sleep=lambda retry_state: logger.debug(
            f"Retrying CCDC download (attempt "
            f"{retry_state.attempt_number}) "
            f"after {retry_state.idle_for}s..."
        ),
    )
    def _download_cif_via_http(self):
        """
        Download the CIF file from the CCDC web service via HTTP.

        Returns:
            str: Path to the downloaded CIF file.

        Raises:
            ValueError: If the structure is not found, access is denied,
                or the downloaded content is not a valid CIF file.
            requests.exceptions.Timeout: If the request times out
                (after retries).
            requests.exceptions.RequestException: For other network
                issues.
        """
        if (
            not CCDC_CIF_URL_TEMPLATE
            or "{deposition_number}" not in CCDC_CIF_URL_TEMPLATE
        ):
            raise ValueError(
                "No direct CIF download endpoint is configured. Set "
                "CCDC_CIF_URL_TEMPLATE to a verified CIF endpoint containing "
                "{deposition_number}, or download the CIF manually from "
                "https://www.ccdc.cam.ac.uk/structures/."
            )
        url = CCDC_CIF_URL_TEMPLATE.format(
            deposition_number=self.deposition_number
        )

        logger.info(
            f"Downloading CIF file for CCDC deposition "
            f"{self.deposition_number}"
        )

        try:
            response = requests.get(url, timeout=self.timeout)
            response.raise_for_status()

            content = response.text
            if not content or len(content.strip()) == 0:
                raise ValueError(
                    f"Empty response received for deposition "
                    f"{self.deposition_number}. The structure may not "
                    "exist or may not be publicly available."
                )

            # Validate CIF format by attempting to parse it
            self._validate_cif_content(content)

            if self.cache:
                self.cache_dir.mkdir(parents=True, exist_ok=True)
                with open(self.cached_file, "w", encoding="utf-8") as f:
                    f.write(content)
                logger.info(
                    f"Cached CIF file for CCDC {self.deposition_number} "
                    f"at {self.cached_file}"
                )
                return str(self.cached_file)

            # Save to temporary file
            temp_file = tempfile.NamedTemporaryFile(
                mode="w", suffix=".cif", delete=False, encoding="utf-8"
            )
            try:
                with temp_file:
                    temp_file.write(content)
            except Exception:
                Path(temp_file.name).unlink(missing_ok=True)
                raise
            return temp_file.name

        except RequestsHTTPError as e:
            if e.response.status_code == 404:
                raise ValueError(
                    f"CCDC deposition {self.deposition_number} not "
                    "found. Please verify the deposition number is "
                    "correct."
                ) from e
            elif e.response.status_code in [400, 403]:
                raise ValueError(
                    f"Access denied or invalid request for CCDC "
                    f"deposition {self.deposition_number}. The "
                    "structure may require authentication or may not "
                    "be publicly available."
                ) from e
            else:
                logger.error(
                    f"HTTP error {e.response.status_code} fetching CCDC "
                    f"{self.deposition_number}: {e}"
                )
                raise
        except Timeout as e:
            logger.warning(
                f"Timeout fetching CCDC deposition "
                f"{self.deposition_number}: {e}"
            )
            raise
        except RequestException as e:
            logger.error(
                f"Network error fetching CCDC deposition "
                f"{self.deposition_number}: {e}"
            )
            raise

    def _validate_cif_content(self, content):
        """
        Validate that downloaded content is parseable as a CIF file.

        Args:
            content (str): Text content to validate.

        Raises:
            ValueError: If the content cannot be parsed as CIF.
        """
        from chemsmart.io.file import CIFFile

        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".cif", delete=False, encoding="utf-8"
        ) as tmp:
            tmp.write(content)
            tmp_path = tmp.name

        try:
            CIFFile(tmp_path).molecule
        except Exception as e:
            raise ValueError(
                f"Invalid CIF data received for deposition "
                f"{self.deposition_number}. CIF validation failed: {str(e)}"
            ) from e
        finally:
            os.unlink(tmp_path)
