"""
PyMOL job runners for molecular visualization and analysis.

This module implements runners that execute PyMOL-based jobs, including
static visualizations, rotating movies, IRC trajectory animations, NCI
isosurface visualizations, MO plots, and spin density renderings. The
base PyMOLJobRunner provides command construction, environment setup,
and process management; specialized runners extend it with job-specific
commands and post-processing (e.g., FFmpeg movie creation).
"""

import glob
import logging
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from chemsmart.io.molecules.structure import Molecule
from chemsmart.jobs.mol.templates.zhang_group_scientific_styles import (
    PYMOL_SCIENTIFIC_STYLE_COMMANDS,
)
from chemsmart.jobs.runner import JobRunner
from chemsmart.settings.executable import GaussianExecutable
from chemsmart.utils.io import convert_chemsmart_indices_to_pymol_id_indices
from chemsmart.utils.periodictable import PeriodicTable
from chemsmart.utils.repattern import (
    pymol_color_range_pattern,
    pymol_isosurface_pattern,
)
from chemsmart.utils.utils import (
    get_prepend_string_list_from_modred_free_format,
    quote_path,
    run_command,
)

pt = PeriodicTable()

logger = logging.getLogger(__name__)

_DEFAULT_MO_COLOR_POSITIVE = "blue"
_DEFAULT_MO_COLOR_NEGATIVE = "red"


def _resolve_mo_phase_colors(job):
    positive = job.color_positive or _DEFAULT_MO_COLOR_POSITIVE
    negative = job.color_negative or _DEFAULT_MO_COLOR_NEGATIVE
    if job.swap:
        positive, negative = negative, positive
    return positive, negative


def _format_mo_surface_color_commands(positive_color, negative_color):
    lines = []
    for object_name, color, pymol_color_name in (
        ("pos_iso", positive_color, "mo_pos_phase"),
        ("neg_iso", negative_color, "mo_neg_phase"),
    ):
        color = color.strip()
        if color.startswith("["):
            lines.append(f"set_color {pymol_color_name}, {color}")
            lines.append(
                f"set surface_color, {pymol_color_name}, {object_name}"
            )
        else:
            lines.append(f"set surface_color, {color}, {object_name}")
    return "\n".join(lines) + "\n"


_SCIENTIFIC_STYLE_TEMPLATE = "zhang_group_scientific_styles.py"

# Hyphenated CLI names derived from the registry (insertion order preserved).
PYMOL_VISUALIZE_STYLE_CLI_CHOICES = [
    style.replace("_", "-") for style in PYMOL_SCIENTIFIC_STYLE_COMMANDS
]

PYMOL_STYLE_TEMPLATES = {
    "pymol": "zhang_group_pymol_style.py",
    "cylview": "zhang_group_pymol_style.py",
    "cylview_flat": "zhang_group_pymol_style.py",
    **dict.fromkeys(
        PYMOL_SCIENTIFIC_STYLE_COMMANDS,
        _SCIENTIFIC_STYLE_TEMPLATE,
    ),
}


def normalize_pymol_style(style):
    """Return a supported PyMOL style keyword."""
    normalized = (style or "pymol").lower().replace("-", "_")
    if normalized not in PYMOL_STYLE_TEMPLATES:
        raise ValueError(f"The style {style} is not available!")
    return normalized


def is_pymol_derived_style(style):
    """Return True when ``style`` maps to ``zhang_group_scientific_styles.py``."""
    if style is None:
        return False
    return normalize_pymol_style(style) in PYMOL_SCIENTIFIC_STYLE_COMMANDS


class PyMOLJobRunner(JobRunner):
    """
    Job runner for executing PyMOL molecular visualization tasks.

    Provides comprehensive functionality for running PyMOL jobs including
    molecular visualization, animation creation, and specialized analysis
    visualizations. Handles executable detection, command generation,
    and process management for various PyMOL-based tasks.

    Attributes:
        JOBTYPES (list): Supported job type identifiers (set by subclasses).
        PROGRAM (str): Program identifier ('pymol').
        FAKE (bool): Whether this runner operates in fake/test mode.
        SCRATCH (bool): Whether to use scratch directories by default.
        server: Server configuration used for execution.
        scratch (bool): Whether scratch is enabled for this runner.
        scratch_dir (str): Path to scratch directory, if used.
        num_cores (int): Number of CPU cores allocated (from server).
        num_gpus (int): Number of GPUs allocated (from server).
        mem_gb (int): Memory allocation in gigabytes (from server).
    """

    JOBTYPES = []
    PROGRAM = "pymol"
    FAKE = False
    SCRATCH = False

    def __init__(
        self,
        server,
        scratch=None,
        fake=False,
        **kwargs,
    ):
        """
        Initialize the PyMOL job runner.

        Sets up the runner with server configuration and execution
        parameters, defaulting to no scratch directory usage for
        PyMOL jobs unless explicitly specified.

        Args:
            server: Server configuration for job execution.
            scratch (bool or None): ``True``/``False`` force on/off;
                ``None`` uses class ``SCRATCH`` (``False``). CLI jobs should
                use ``JobRunner.from_job``.
            fake: Whether this is a fake runner for testing (default: False).
            **kwargs: Additional arguments passed to parent JobRunner.
        """
        if scratch is None:
            scratch = self.SCRATCH
        super().__init__(server=server, scratch=scratch, fake=fake, **kwargs)
        logger.debug(f"Jobrunner server: {self.server}")
        logger.debug(f"Jobrunner num cores: {self.num_cores}")
        logger.debug(f"Jobrunner num hours: {self.num_hours}")
        logger.debug(f"Jobrunner num gpus: {self.num_gpus}")
        logger.debug(f"Jobrunner mem gb: {self.mem_gb}")
        logger.debug(f"Jobrunner num threads: {self.num_threads}")
        logger.debug(f"Jobrunner scratch: {self.scratch}")

    @property
    def executable(self):
        """
        Get the path to the PyMOL executable.

        Automatically detects PyMOL installation on the system,
        handling platform-specific executable names (pymol.exe on
        Windows, pymol on Unix-like systems).

        Returns:
            str: Path to the PyMOL executable.

        Raises:
            FileNotFoundError: If PyMOL is not found in system PATH.
        """
        pymol_cmd = "pymol.exe" if sys.platform == "win32" else "pymol"
        pymol_path = shutil.which(pymol_cmd)
        if pymol_path is None or not os.path.exists(pymol_path):
            raise FileNotFoundError(
                f"PyMOL executable '{pymol_cmd}' not found in PATH. "
                f"Please install PyMOL!"
            )
        return pymol_path

    @property
    def pymol_templates_path(self):
        """
        Get the path to the PyMOL templates directory.

        Returns:
            Path: Absolute path to the templates directory containing
                  PyMOL visualization style scripts.
        """
        return Path(__file__).resolve().parent / "templates"

    def _prerun(self, job):
        """
        Perform pre-execution setup for the PyMOL job.

        Configures necessary file paths and variables before job
        execution begins.

        Args:
            job: PyMOL job object to configure.
        """
        self._assign_variables(job)

    def _assign_variables(self, job):
        """
        Set up file paths for PyMOL job execution.

        Configures absolute paths for input, output, log, and error
        files based on the job configuration and folder structure.

        Args:
            job: PyMOL job object containing file path information.
        """
        self.running_directory = job.folder
        logger.debug(f"Running directory: {self.running_directory}")

    def _generate_visualization_style_script(self, job):
        """
        Generate or copy the PyMOL visualization style script.

        Copies the default Zhang group PyMOL style script to the job
        directory. Modify the PyMOL style script for job (calls
        self._modify_job_pymol_script() if job.isosurface_value
        or job.range is not None.
        Works for using default zhang_group_pymol_style.py.
        Overwrites existing zhang_group_pymol_style.py style.

        Args:
            job: PyMOL job object containing folder information.

        Returns:
            str: Path to the style script file in the job directory.
        """
        # Define the source and destination file paths
        source_style_file = (
            self.pymol_templates_path / "zhang_group_pymol_style.py"
        )
        dest_style_file = os.path.join(
            job.folder, "zhang_group_pymol_style.py"
        )

        # Check if the style file already exists in the current working
        # directory
        if os.path.exists(dest_style_file):
            logger.warning(
                f"Style file {dest_style_file} already exists! Overwriting..."
            )
        logger.debug(
            f"Copying file from {source_style_file} to {dest_style_file}."
        )
        shutil.copy(source_style_file, dest_style_file)

        # check if job has attribute of isosurface_value or color_range
        if not hasattr(job, "isosurface_value"):
            job.isosurface_value = None
        if not hasattr(job, "color_range"):
            job.color_range = None

        logger.debug(f"Job isosurface_value: {job.isosurface_value}")
        logger.debug(f"Job color_range: {job.color_range}")

        if job.isosurface_value is None and job.color_range is None:
            return dest_style_file
        else:
            return self._modify_job_pymol_script(job, dest_style_file)

    def _modify_job_pymol_script(self, job, style_file_path=None):
        """Modify the PyMOL style script for the job.
        Modifies the PyMOL style script to set the isosurface value
        and color range if they are provided in the job.
        Args:
            job: PyMOL job object containing isosurface and color range.
            style_file_path: Path to the style script file to modify.
            If None, defaults to zhang_group_pymol_style.py in the job folder.
        Returns:
            str: Path to the modified style script file."""

        if style_file_path is None:
            style_file_path = os.path.join(
                job.folder, "zhang_group_pymol_style.py"
            )
        if not os.path.exists(style_file_path):
            raise FileNotFoundError(
                f"Style file {style_file_path} does not exist!"
            )

        with open(style_file_path, "r", encoding="utf-8") as file:
            style_script = file.read()

        new_script = style_script

        if job.isosurface_value is not None:
            new_script = re.sub(
                pymol_isosurface_pattern,
                f"isosurface={job.isosurface_value}",
                new_script,
            )

        if job.color_range is not None:
            new_script = re.sub(
                pymol_color_range_pattern,
                f"range={job.color_range}",
                new_script,
            )

        if new_script != style_script:
            logger.warning(
                f"Modifying style file {style_file_path} "
                f"for job {job.label}."
            )
            with open(style_file_path, "w", encoding="utf-8") as file:
                file.write(new_script)

        return style_file_path

    def _get_gaussian_executable(self, job):
        """
        Get the Gaussian executable path for cube file generation.

        Retrieves the Gaussian executable configuration needed for
        generating cube files from formatted checkpoint files.

        Args:
            job: PyMOL MO job object.

        Returns:
            str: Path to the Gaussian executable directory.
        """
        logger.info(
            f"Obtaining Gaussian executable from server: {self.server.name}"
        )
        gaussian_exe = GaussianExecutable.from_servername(self.server.name)
        gaussian_exe_path = gaussian_exe.executable_folder
        return gaussian_exe_path

    def _generate_fchk_file(self, job):
        """
        Generate the formatted checkpoint file from Gaussian checkpoint.

        Uses Gaussian's formchk utility to convert binary checkpoint
        files to formatted checkpoint files required for cube generation.

        Args:
            job: Job object containing checkpoint file information.

        Raises:
            FileNotFoundError: If the required .chk file is not found.
        """
        chk_file_path = os.path.join(job.folder, f"{job.source_basename}.chk")
        fchk_file_path = os.path.join(
            job.folder, f"{job.source_basename}.fchk"
        )
        if not os.path.exists(chk_file_path) and not os.path.exists(
            fchk_file_path
        ):
            raise FileNotFoundError(
                f".chk or .fchk file is required but not found at {chk_file_path} or {fchk_file_path}!"
            )

        gaussian_exe = self._get_gaussian_executable(job)
        if os.path.exists(fchk_file_path):
            logger.info(
                f".fchk file {job.source_basename}.fchk already exists.\n"
                f"Skipping generation of .fchk file."
            )
            pass
        else:
            # generate .fchk file from .chk file
            logger.info(
                f"Generating .fchk file from {job.source_basename}.chk"
            )
            fchk_command = f"{gaussian_exe}/formchk {job.source_basename}.chk"
            run_command(fchk_command)

    def _write_input(self, job):
        """
        Write molecular structure data to XYZ input file.

        Creates an XYZ coordinate file from the job's molecular data,
        handling both single molecules and lists of molecules with
        appropriate formatting and logging.

        Args:
            job: PyMOL job object containing molecular structure data.

        Raises:
            ValueError: If the molecule object is not of correct type.
        """
        # write to .xyz file if the supplied file is not .xyz
        if not os.path.exists(job.inputfile):
            mol = job.molecule
            # if mol is a list of molecules, then write to .xyz for all
            # molecules
            if isinstance(mol, list):
                if isinstance(mol[0], Molecule):
                    logger.info(
                        f"Writing list of molecules: {mol} to {job.inputfile}"
                    )
                    for m in mol:
                        m.write(job.inputfile, format="xyz", mode="a")
                else:
                    raise ValueError(
                        f"Object {mol[0]} is not of Molecule type!"
                    )
            elif isinstance(mol, Molecule):
                logger.info(f"Writing Molecule to {job.inputfile}.")
                mol.write(job.inputfile, format="xyz", mode="w")
            else:
                raise ValueError(f"Object {mol} is not of Molecule type!")
        else:
            logger.warning(
                f"File {job.inputfile} already exists!\n"
                f"Will proceed to visualize this file instead!"
            )

    def _update_os_environ(self, job):
        """
        Update operating system environment variables.

        PyMOL jobs typically don't require special environment
        variable configuration, so this method is a no-op.

        Args:
            job: PyMOL job object (unused for PyMOL).
        """
        # no envs to update for pymol
        pass

    def _get_visualization_command(self, job):
        """
        Generate the base PyMOL visualization command.

        Constructs the initial PyMOL command with input file and
        style script parameters, handling file path quoting and
        command-line options.

        Args:
            job: PyMOL job object with visualization parameters.

        Returns:
            str: Base PyMOL command string for execution.
        """
        exe = quote_path(self.executable)
        input_file = quote_path(job.inputfile)
        command = f"{exe} {input_file}"

        # Get style file
        if job.pymol_script is None:
            logger.info(
                f"No style file supplied for job {job.label}."
                f"Using default zhang_group_pymol_style.py."
            )
            job_pymol_script = self._generate_visualization_style_script(job)
            if os.path.exists(job_pymol_script):
                command += f" -r {quote_path(job_pymol_script)}"
        else:
            # using user-defined style file
            assert os.path.exists(
                job.pymol_script
            ), f"Supplied PyMOL Style file {job.pymol_script} does not exist!"
            command += f" -r {quote_path(job.pymol_script)}"

        if job.quiet_mode:
            command += " -q"
        if job.command_line_only:
            command += " -c"
        return command

    def _setup_style(self, job, command):
        """
        Configure PyMOL visualization style commands.

        Adds style-specific PyMOL commands to the command string,
        supporting different visualization styles like pymol and cylview.

        Args:
            job: PyMOL job object with style configuration.
            command: Base command string to extend.

        Returns:
            str: Command string with style configuration added.

        Raises:
            ValueError: If an unsupported style is specified.
        """
        # Handle the -d argument (PyMOL commands)

        if job.style is None:
            # defaults to using zhang_group_pymol_style if not specified
            if os.path.exists("zhang_group_pymol_style.py"):
                command += f' -d "pymol_style {job.label}'
            else:
                # no render style and no style file present
                command += ' -d "'
        else:
            style = job.style.lower().replace("-", "_")
            if style == "pymol":
                command += f' -d "pymol_style {job.label}'
            elif style == "cylview":
                command += f' -d "cylview_style {job.label}'
            elif style == "cylview_flat":
                command += f' -d "cylview_flat_style {job.label}'
            else:
                raise ValueError(f"The style {job.style} is not available!")

        return command

    def _setup_viewport(self, command):
        """
        Configure PyMOL viewport dimensions.

        Sets the PyMOL viewport to a standard size for consistent
        visualization output across different systems.

        Args:
            command: Command string to extend with viewport settings.

        Returns:
            str: Command string with viewport configuration added.
        """
        command += "; viewport 800,600"
        return command

    def _add_vdw(self, job, command):
        """
        Add van der Waals surface visualization to PyMOL command.

        Conditionally adds VDW surface representation to the
        molecular visualization if requested in the job configuration.

        Args:
            job: PyMOL job object with VDW settings.
            command: Command string to extend.

        Returns:
            str: Command string with VDW surface added if requested.
        """
        if job.vdw:
            command += f"; add_vdw {job.label}"

        return command

    def _add_coordinates_labels(self, job, command):
        """
        Add coordinate labels for distances, angles, and dihedrals.

        Parses coordinate specifications from the job and adds
        appropriate PyMOL commands for labeling geometric measurements
        like bond distances, angles, and dihedral angles.

        Args:
            job: PyMOL job object with coordinate specifications.
            command: Command string to extend.

        Returns:
            str: Command string with coordinate labels added.
        """
        distances = []
        angles = []
        dihedrals = []
        if job.coordinates:
            prepend_string_list = (
                get_prepend_string_list_from_modred_free_format(
                    input_modred=job.coordinates, program="pymol"
                )
            )
            for prepend_string in prepend_string_list:
                if prepend_string.startswith("B"):
                    distances.append(
                        [int(i) for i in prepend_string.split()[1:]]
                    )
                elif prepend_string.startswith("A"):
                    angles.append([int(i) for i in prepend_string.split()[1:]])
                elif prepend_string.startswith("D"):
                    dihedrals.append(
                        [int(i) for i in prepend_string.split()[1:]]
                    )

            for i, distance in enumerate(distances):
                command += (
                    f"; distance d{i+1}, id {distance[0]}, id {distance[1]}"
                )
            for i, angle in enumerate(angles):
                command += f"; angle a{i+1}, id {angle[0]}, id {angle[1]}, id {angle[2]}"
            for i, dihedral in enumerate(dihedrals):
                command += f"; dihedral di{i+1}, id {dihedral[0]}, id {dihedral[1]}, id {dihedral[2]}, id {dihedral[3]}"
        return command

    def _offset_labels(self, job, command):
        """
        Set label position offset in PyMOL visualization.

        Adjusts the position of text labels relative to atoms or
        measurements for better visual clarity in the output.

        Args:
            job: PyMOL job object (used for consistency).
            command: Command string to extend.
            x: X-axis offset for label positioning (default: -1.2).

        Returns:
            str: Command string with label positioning added.
        """
        if job.label_offset is None:
            return command
        command += f"; set label_position, {job.label_offset}"
        return command

    def _add_zoom_command(self, job, command):
        """
        Add zoom command to fit molecule in PyMOL viewport.

        Ensures the molecular structure is properly centered and
        scaled to fit within the visualization viewport.

        Args:
            job: PyMOL job object (used for consistency).
            command: Command string to extend.

        Returns:
            str: Command string with zoom command added.
        """
        # zoom
        command += "; zoom"
        return command

    def _add_ray_command(self, job, command):
        """
        Add high-resolution ray tracing command if requested.

        Conditionally adds ray tracing for high-quality rendering
        when the trace option is enabled in the job configuration.

        Args:
            job: PyMOL job object with trace settings.
            command: Command string to extend.

        Returns:
            str: Command string with ray tracing added if requested.
        """
        if job.trace:
            command += "; ray 2400,1800"

        return command

    def _add_refresh_command(self, job, command):
        """
        Add refresh command to ensure command completion.

        Forces PyMOL to complete all pending commands before
        proceeding to the next operation.

        Args:
            job: PyMOL job object (used for consistency).
            command: Command string to extend.

        Returns:
            str: Command string with refresh command added.
        """
        command += "; refresh"
        return command

    def _save_pse_command(self, job, command):
        """
        Add save command to write PyMOL session file.

        Appends the command to save the current PyMOL session
        to the specified output file with proper path quoting.

        Args:
            job: PyMOL job object with output file path.
            command: Command string to extend.

        Returns:
            str: Command string with save command added.
        """
        # Append the final PyMOL commands, quoting the output file path
        command += f'; save "{quote_path(job.outputfile)}" '

        return command

    def _quit_command(self, job, command):
        """
        Add quit command to terminate PyMOL session.

        Appends the final quit command to cleanly exit PyMOL
        after all visualization tasks are completed.

        Args:
            job: PyMOL job object (used for consistency).
            command: Command string to extend.

        Returns:
            str: Command string with quit command added.
        """
        # Append the quit command to the PyMOL command
        command += '; quit"'
        return command

    def _create_process(self, job, command, env, append_mode=False):
        """
        Create and execute the PyMOL subprocess.

        Opens output and error files, starts the PyMOL process with
        the constructed command, and waits for completion while
        handling error conditions and logging.

        Args:
            job: PyMOL job object with file paths.
            command: Complete PyMOL command string to execute.
            env: Environment variables for the process.
            append_mode: If True, append to existing
            log/err files instead of overwriting.
                         Used for batch processing to
                         preserve logs from previous batches.

        Returns:
            subprocess.Popen: The completed process object.

        Raises:
            subprocess.CalledProcessError: If PyMOL process fails.
        """
        # Open files for stdout/stderr
        job_errfile = os.path.abspath(job.errfile)
        job_logfile = os.path.abspath(job.logfile)
        file_mode = "a" if append_mode else "w"
        with (
            open(job_errfile, file_mode, encoding="utf-8") as err,
            open(job_logfile, file_mode, encoding="utf-8") as out,
        ):
            logger.info(
                f"Command executed: {command}\n"
                f"Writing log file to: {os.path.abspath(job_logfile)}\n"
                f"And err file to: {job_errfile}"
            )
            # Start PyMOL process
            process = subprocess.Popen(
                shlex.split(command),
                stdin=subprocess.DEVNULL,  # prevent hanging
                stdout=out,
                stderr=err,
                env=env,
                cwd=self.running_directory,
            )
            # Wait for process to complete
            returncode = process.wait()
            logger.debug(f"PyMOL process exited with code {returncode}")

            if process.returncode != 0:
                logger.error(
                    f"PyMOL process failed with return code {process.returncode}"
                )
                raise subprocess.CalledProcessError(
                    process.returncode, command
                )
        return process

    def _job_specific_commands(self, job, command):
        """
        Add job-specific PyMOL commands to the command string.

        This is a base method intended to be overridden by subclasses
        to add specialized PyMOL commands specific to their job type.
        The base implementation returns the command unchanged.

        Args:
            job: PyMOL job object containing job-specific parameters.
            command: Current PyMOL command string to extend.

        Returns:
            str: Extended command string with job-specific commands added.
        """
        return command

    def _get_command(self, job):
        """
        Build the complete PyMOL command for the given job.

        Assembles all required components and commands for the job,
        including style setup, configuration, labels, and any job-specific
        options, into a single PyMOL command string.

        Args:
            job: PyMOL job object.

        Returns:
            str: Complete PyMOL command string for execution.
        """
        command = self._get_visualization_command(job)
        command = self._setup_style(job, command)
        command = self._setup_viewport(command)
        command = self._add_coordinates_labels(job, command)
        command = self._offset_labels(job, command)
        command = self._add_vdw(job, command)
        command = self._add_zoom_command(job, command)
        command = self._job_specific_commands(job, command)
        command = self._hide_hydrogens(job, command)
        command = self._save_pse_command(job, command)
        command = self._quit_command(job, command)
        return command

    def _hide_hydrogens(self, job, command):
        """Hide hydrogen representations after molecular views are shown."""
        if job.hide_hydrogens:
            command += "; hide everything, elem H"
        return command

    def _hide_labels(self, job, command):
        """
        Hide atom and measurement labels in PyMOL visualization.

        Adds command to hide all labels for cleaner visualization,
        particularly useful for specialized analysis views.

        Args:
            job: PyMOL job object (used for consistency).
            command: Command string to extend.

        Returns:
            str: Command string with label hiding added.
        """
        command += "; hide labels"
        return command

    def _get_base_filepath_to_remove(self, job):
        """Get the base filepath for the job to assist in file removal."""
        return Path(job.folder) / job.job_basename


class PyMOLVisualizationJobRunner(PyMOLJobRunner):
    """
    Specialized PyMOL job runner for basic molecular visualization.

    Extends the base PyMOL runner to provide standard molecular
    visualization capabilities with customizable styling, labeling,
    and rendering options for static molecular images.
    """

    JOBTYPES = ["pymol_visualization"]
    HYBRID_BACKGROUND_SIZE_OFFSET = 0.05
    HYBRID_CBA_COLOR_SCHEMES = (
        "cbap",
        "cbac",
        "cbay",
        "cbag",
        "cbam",
        "cbas",
        "cbaw",
        "cbab",
        "cbao",
        "cbak",
    )

    def _job_specific_commands(self, job, command):
        """
        Add job-specific commands for basic visualization.

        Incorporates visualization-specific commands like ray tracing
        that are unique to basic molecular visualization tasks.

        Args:
            job: PyMOL visualization job object.
            command: Command string to extend.

        Returns:
            str: Command string with visualization-specific commands.
        """
        command = self._add_ray_command(job, command)
        return command


class PyMOLPopulationJobRunner(PyMOLVisualizationJobRunner):
    """Run PyMOL in its own interpreter and compose the table in CHEMSMART."""

    JOBTYPES = ["pymol_population"]

    def _write_input(self, job):
        """Write the XYZ inside the temporary PyMOL directory at launch."""

    def _get_command(self, job):
        script = self.pymol_templates_path / "render_population.py"
        return f"{quote_path(self.executable)} -cq {quote_path(str(script))}"

    def _create_process(self, job, command, env, append_mode=False):
        import json
        from tempfile import TemporaryDirectory

        from chemsmart.jobs.mol.population import export_population

        with TemporaryDirectory(dir=job.folder) as directory:
            folder = Path(directory).resolve()
            outputs = {
                path.suffix: path
                for path in job.requested_outputs
                if not job.skip_completed or not path.is_file()
            }
            source = folder / "population.xyz"
            job.molecule.write(str(source), format="xyz", mode="w")
            (folder / "atoms.json").write_text(
                json.dumps(
                    {
                        "source": str(source),
                        "png": ".png" in outputs,
                        "mode": job.population,
                        "rows": job.rows,
                        "display": job.display,
                        "style": (
                            str(
                                self.pymol_templates_path
                                / "zhang_group_pymol_style.py"
                            )
                            if job.display == "labels"
                            else None
                        ),
                    }
                )
            )
            process = super()._create_process(
                job,
                command,
                dict(env or os.environ, CHEMSMART_MAP=str(folder)),
            )
            image = "view.json" if job.display == "table" else "map.png"
            if (".png" in outputs and not (folder / image).exists()) or not (
                folder / "map.pse"
            ).exists():
                raise ValueError(
                    f"PyMOL population rendering failed. Check atom mapping "
                    f"and {job.errfile}."
                )
            export_population(job, folder, outputs)
            return process


class PyMOLHybridVisualizationJobRunner(PyMOLVisualizationJobRunner):
    """Specialized PyMOL job runner for hybrid molecular visualization.

    Extends the base PyMOL runner to provide hybrid molecular
    visualization capabilities with customizable styling, labeling.

    This job runner supports an arbitrary
    number of groups, determined dynamically.
    """

    JOBTYPES = ["pymol_hybrid_visualization"]

    def _prerun(self, job):
        """
        Perform pre-execution setup for the PyMOL job.

        Configures necessary file paths and variables before job
        execution begins.

        Args:
            job: PyMOL job object to configure.
        """
        super()._prerun(job)
        self._assign_variables(job)

    def _job_specific_commands(self, job, command):
        """
        Add job-specific commands for basic visualization.

        Incorporates visualization-specific commands like ray tracing
        that are unique to basic molecular visualization tasks.

        Args:
            job: PyMOL visualization job object.
            command: Command string to extend.

        Returns:
            str: Command string with visualization-specific commands.
        """
        hybrid_pml = self._write_hybrid_pml(job)
        if job.hybrid_mode == "transparent":
            return super()._job_specific_commands(
                job, f"{command}; @{hybrid_pml}"
            )
        command = super()._job_specific_commands(job, command)
        return f"{command}; @{hybrid_pml}"

    def _write_hybrid_pml(self, job):
        """Write the default hybrid style pml if no custom pml is provided.
        Creates a PyMOL script file that sets up
        hybrid visualization style with appropriate
        coloring and transparency settings

        Args:
            job: PyMOL hybrid visualization job instance.

        Return:
            str: Path to the generated PML file.
        """
        pml_file = os.path.join(
            job.folder,
            f"{job.label}.pml",
        )
        if os.path.exists(pml_file):
            logger.warning(f"PML file {pml_file} already exists! Overwriting.")
        with open(pml_file, "w", encoding="utf-8") as f:
            logger.info(f"Writing pml file to {pml_file}")
            if job.hybrid_mode == "transparent":
                self._write_transparent_settings(job, f)
                self._write_transparent_new_colors(job, f)
                if job.colors:
                    self._write_group_cba_colors(job, f)
                else:
                    self._write_palette_colors(job, f)
            else:
                logger.debug("Writing default pymol style..")
                self._write_default_pymol_style(job, f)
                logger.debug("Writing faded colors..")
                self._write_faded_colors(job, f)
                logger.debug("Writing highlighted colors..")
                self._write_highlighted_colors(job, f)
                logger.debug("Writing surface settings..")
                self._write_surface_settings(job, f)
            if job.hide_hydrogens:
                f.write("hide everything, elem H\n")
        return pml_file

    def _write_transparent_settings(self, job, f):
        """Fade background spheres and bonds between background atoms."""
        if job.stick_radius is not None and job.sphere_scale is not None:
            f.write("unset stick_color, all\n")
        self._write_group_selections(job, f)
        f.write(
            f"select ts_core, {self._get_group_selection_str(job)}\n"
            "select ts_bg, not ts_core\n"
            "show sticks, all\n"
            "show spheres, all\n"
            "set sphere_scale, 0.15, all\n"
            "set stick_radius, 0.07, all\n"
            "set stick_transparency, 0, all\n"
            "set sphere_transparency, 0, all\n"
            f"set sphere_transparency, {job.atom_transparency}, ts_bg\n"
            f"set_bond stick_transparency, {job.bond_transparency}, "
            "ts_bg, ts_bg\n"
        )
        if job.stick_radius is not None:
            f.write(
                "set stick_radius, "
                f"{round(job.stick_radius - self.HYBRID_BACKGROUND_SIZE_OFFSET, 10)}"
                ", all\n"
            )
            f.write(f"set stick_radius, {job.stick_radius}, ts_core\n")
        if job.sphere_scale is not None:
            f.write(
                "set sphere_scale, "
                f"{round(job.sphere_scale - self.HYBRID_BACKGROUND_SIZE_OFFSET, 10)}"
                ", all\n"
            )
            f.write(f"set sphere_scale, {job.sphere_scale}, ts_core\n")
        f.write("deselect\n")

    def _write_transparent_new_colors(self, job, f):
        """Recolor specified elements on the transparent background."""
        for element, color in (
            ("C", job.new_color_carbon),
            ("N", job.new_color_nitrogen),
            ("O", job.new_color_oxygen),
            ("P", job.new_color_phosphorus),
            ("S", job.new_color_sulfur),
        ):
            if color is not None:
                f.write(f"set_color light_{element}, {color}\n")
                f.write(f"color light_{element}, ts_bg and elem {element}\n")

    def _write_group_selections(self, job, f):
        """Select the atom IDs for each hybrid group."""
        for i, group in enumerate(job.groups, start=1):
            selection = convert_chemsmart_indices_to_pymol_id_indices(group)
            f.write(f"select group{i}, {selection}\n")

    def _get_group_selection_str(self, job):
        """Get the selection string for all groups in the job.
        Args:
            job: PyMOL hybrid visualization job instance.

        Return:
            str: Selection string for all groups,
            e.g., "group1 or group2 or group3 or group4"""
        selection_str = []
        for i, group in enumerate(job.groups):
            selection_str.append(f"group{i+1}")
        return " or ".join(selection_str)

    def _write_default_pymol_style(self, job, f):
        """Write the pymol style without settings
        for stick color to the pml file."""
        f.write("unset stick_color, all\n")
        f.write("hide everything, all\n")
        f.write("show sticks, all\n")

    def _write_faded_colors(self, job, f):
        """Write the faded colors for non-highlighted
        C, N, O, P in background to the pml file."""
        new_color_carbon = (
            job.new_color_carbon
            if job.new_color_carbon is not None
            else "[0.8, 0.8, 0.9]"
        )
        new_color_nitrogen = (
            job.new_color_nitrogen
            if job.new_color_nitrogen is not None
            else "[0.6, 0.8, 1.0]"
        )
        new_color_oxygen = (
            job.new_color_oxygen
            if job.new_color_oxygen is not None
            else "[1.0, 0.7, 0.7]"
        )
        new_color_phosphorus = job.new_color_phosphorus or "[1.0, 0.85, 0.6]"
        new_color_sulfur = (
            job.new_color_sulfur
            if job.new_color_sulfur is not None
            else "[1.0, 0.7, 0.7]"
        )
        f.write(
            f"set_color light_C, {new_color_carbon}\n"
            f"set_color light_N, {new_color_nitrogen}\n"
            f"set_color light_O, {new_color_oxygen}\n"
            f"set_color light_P, {new_color_phosphorus}\n"
            f"set_color light_S, {new_color_sulfur}\n"
        )
        f.write(
            "color light_C, elem C\n"
            "color light_P, elem P\n"
            "color light_O, elem O\n"
            "color light_N, elem N\n"
            "color light_S, elem S\n"
        )

    def _write_highlighted_colors(self, job, f):
        """
        Write PyMOL commands to highlight and
        color the defined groups in a job.

        Args:
            job: PyMOLHybridVisualizationJob
            instance containing group and color info.
            f: File object to write the PyMOL commands.

        Behavior:
            - Groups are selected using their atom indices (via _get_groups).
            - Colors are applied according to
            the user's specification; if no color
              is specified, a default color scheme is used.
        Notes:
            - The order of colors follows the order of defined groups.
        """
        self._write_group_selections(job, f)

        if job.group_palettes:
            self._write_palette_colors(job, f)
        else:
            self._write_group_cba_colors(job, f)

        # Set transparency for all sticks to 0 (fully opaque)
        f.write("set stick_transparency, 0, all\n")

        # Retrieve the stick radius from the
        # job or use the default value (0.25)
        if job.stick_radius is None:
            stick_radius = 0.25
        else:
            stick_radius = job.stick_radius

        if job.stick_radius is not None:
            f.write(
                "set stick_radius, "
                f"{round(job.stick_radius - self.HYBRID_BACKGROUND_SIZE_OFFSET, 10)}"
                ", all\n"
            )
        f.write(
            f"set stick_radius, {stick_radius}, ({self._get_group_selection_str(job)})\n"
        )
        if job.sphere_scale is not None:
            selection = f"({self._get_group_selection_str(job)})"
            f.write("show spheres, all\n")
            f.write(
                "set sphere_scale, "
                f"{round(job.sphere_scale - self.HYBRID_BACKGROUND_SIZE_OFFSET, 10)}"
                ", all\n"
            )
            f.write(f"show spheres, {selection}\n")
            f.write(f"set sphere_scale, {job.sphere_scale}, {selection}\n")

    def _write_group_cba_colors(self, job, f, color_schemes=None):
        """Apply CBA color schemes to hybrid groups."""
        if color_schemes is None:
            color_schemes = self.HYBRID_CBA_COLOR_SCHEMES

        groups = job.groups
        if len(job.colors) == 0:
            colors = color_schemes
        else:
            colors = list(job.colors) + [
                c for c in color_schemes if c not in job.colors
            ]

        if len(groups) > len(colors):
            logger.warning(
                f"More groups ({len(groups)}) than colors "
                f"defined ({len(colors)}) for {job}.\n"
                f"Will reuse color schemes."
            )
            multiplier = math.ceil(len(groups) / len(colors))
            colors = colors * multiplier

        for i, group in enumerate(job.groups):
            f.write(f"util.{colors[i]} group{i+1}\n")

    def _write_palette_colors(self, job, f):
        """Apply palette colors to matching elements in each group."""
        if not job.group_palettes:
            return
        for i, palette in enumerate(job.group_palettes, start=1):
            for element in sorted(palette):
                color_name = f"palette_g{i}_{element}"
                rgb = palette[element]
                f.write(f"set_color {color_name}, {rgb}\n")
                f.write(f"color {color_name}, group{i} and elem {element}\n")

    def _write_surface_settings(self, job, f):
        """Write PyMOL commands to display and style the molecular surface."""
        if job.surface_color is not None:
            surface_color = job.surface_color
        else:
            surface_color = "grey"
        if job.surface_transparency is not None:
            surface_transparency = job.surface_transparency
        else:
            surface_transparency = "0.7"
        if job.surface_atoms:
            selection = convert_chemsmart_indices_to_pymol_id_indices(
                job.surface_atoms
            )
            f.write(
                f"create surface_atoms, {job.label} and ({selection})\n"
                "hide everything, surface_atoms\n"
                "show surface, surface_atoms\n"
                f"set surface_color, {surface_color}, surface_atoms\n"
                f"set transparency, {surface_transparency}, surface_atoms\n"
            )
            return
        f.write(
            "show surface, all\n"
            f"set surface_color, {surface_color}, all\n"
            f"set transparency, {surface_transparency}, all\n"
        )


class PyMOLScientificStyleVisualizationJobRunner(PyMOLVisualizationJobRunner):
    """PyMOL job runner for derived zhang_group_scientific_styles.py jobs."""

    JOBTYPES = ["pymol_scientific_style_visualization"]

    @staticmethod
    def _format_style_command(job, selection):
        """Build the PyMOL -d command for a derived scientific style.

        ``-c`` coordinate highlights are handled by the shared
        ``_add_coordinates_labels`` path (distance / angle / dihedral
        measurements), matching plain ``visualize -c`` on the main branch.
        Style commands themselves only select the look; they do not re-encode
        bond pairs. Numeric distance labels are hidden inside
        ``zhang_group_scientific_styles.py`` after distances are created.
        """
        style = normalize_pymol_style(job.style)
        render_command = PYMOL_SCIENTIFIC_STYLE_COMMANDS.get(style)
        if render_command is None:
            raise ValueError(f"The style {job.style} is not available!")

        return f"{render_command} {selection}"

    def _generate_visualization_style_script(self, job):
        """Copy zhang_group_scientific_styles.py for derived ``-s`` jobs."""
        template_filename = PYMOL_STYLE_TEMPLATES[
            normalize_pymol_style(job.style)
        ]
        source_style_file = self.pymol_templates_path / template_filename
        dest_style_file = os.path.join(job.folder, template_filename)

        if os.path.exists(dest_style_file):
            logger.warning(
                f"Style file {dest_style_file} already exists! Overwriting..."
            )
        logger.debug(
            f"Copying file from {source_style_file} to {dest_style_file}."
        )
        shutil.copy(source_style_file, dest_style_file)
        return dest_style_file

    def _setup_style(self, job, command):
        """Open the PyMOL ``-d`` script block; render runs after ``-c`` distances."""
        command += ' -d "'
        return command

    def _append_style_render(self, job, command):
        """Append the scientific style render command after ``-c`` measurements."""
        command += f"; {self._format_style_command(job, job.label)}"
        return command

    def _get_command(self, job):
        """Build PyMOL command with distances before style render."""
        command = self._get_visualization_command(job)
        command = self._setup_style(job, command)
        command = self._setup_viewport(command)
        command = self._add_coordinates_labels(job, command)
        command = self._append_style_render(job, command)
        command = self._offset_labels(job, command)
        command = self._add_vdw(job, command)
        command = self._add_zoom_command(job, command)
        command = self._job_specific_commands(job, command)
        command = self._hide_hydrogens(job, command)
        command = self._save_pse_command(job, command)
        command = self._quit_command(job, command)
        return command


class PyMOLMovieJobRunner(PyMOLVisualizationJobRunner):
    """
    Specialized PyMOL job runner for creating molecular animations.

    Extends the visualization runner to generate rotating molecular
    movies with optional ray tracing, handling frame generation
    and video conversion using FFmpeg.
    """

    JOBTYPES = ["pymol_movie"]

    def _setup_style(self, job, command):
        """
        Configure PyMOL style specifically for movie generation.

        Sets up movie-specific styling that works well for animated
        visualizations, using appropriate templates if available.

        Args:
            job: PyMOL movie job object.
            command: Command string to extend.

        Returns:
            str: Command string with movie style configuration.
        """
        if os.path.exists("zhang_group_pymol_style.py"):
            command += f' -d "movie_style {job.job_basename}'
        else:
            # no render style and no style file present
            command += ' -d "'
        return command

    def _job_specific_commands(self, job, command):
        """
        Add movie-specific commands for animation generation.

        Includes rotation setup, frame generation, ray tracing
        configuration, and movie export commands specific to
        creating molecular animations.

        Args:
            job: PyMOL movie job object.
            command: Command string to extend.

        Returns:
            str: Command string with movie-specific commands.
        """
        command = self._get_rotation_command(job, command)
        command = self._set_ray_trace_frames(job, command)
        command = self._add_refresh_command(job, command)
        command = self._export_movie_command(job, command)
        return command

    def _get_rotation_command(self, job, command):
        """
        Add rotation commands for creating molecular movies.

        Sets up PyMOL animation commands to create a 360-degree
        rotation over 180 frames for smooth molecular visualization.

        Args:
            job: PyMOL movie job object.
            command: Command string to extend.

        Returns:
            str: Command string with rotation commands added.
        """
        # rotation commands
        command += "; mset 1, 180"  # 360-degree rotation over 180 frames
        command += "; util.mroll 1, 180, 1"  # rotate about the z-axis
        command += "; set cache_frames, 0"
        return command

    def _set_ray_trace_frames(self, job, command):
        """
        Configure ray tracing for movie frames if requested.

        Enables high-quality ray tracing for each frame when the
        trace option is enabled, producing higher quality animations.

        Args:
            job: PyMOL movie job object with trace settings.
            command: Command string to extend.

        Returns:
            str: Command string with ray tracing configuration.
        """
        if job.trace:
            command += "; set ray_trace_frames, 1; set ray_trace_mode, 1"
        return command

    def _export_movie_command(self, job, command):
        """
        Add command to export individual movie frames as PNG files.

        Configures PyMOL to export each frame of the animation as
        separate PNG files with a consistent naming convention.

        Args:
            job: PyMOL movie job object.
            command: Command string to extend.

        Returns:
            str: Command string with frame export command.
        """
        frame_prefix = os.path.join(job.folder, f"{job.job_basename}_frame_")
        command += f"; mpng {frame_prefix}"
        return command

    def _postrun(self, job, framerate=30):
        """
        Perform post-processing to convert frames to MP4 video.

        Executes FFmpeg conversion of individual PNG frames into
        a compressed MP4 video file with specified frame rate.

        Args:
            job: PyMOL movie job object.
            framerate: Video frame rate in FPS (default: 30).
        """
        self._create_movie(job=job, framerate=framerate)

    def _create_movie(self, job, framerate=30, constant_rate_factor=18):
        """
        Create an MP4 movie from exported PNG frames using FFmpeg.

        Builds and executes an FFmpeg command to convert the per-frame
        PNG images written by PyMOL (via `mpng`) into a compressed MP4
        video next to the session file. Optionally overwrites existing
        MP4 files and removes PNG frames after successful conversion.

        Args:
            job: PyMOL movie job holding folder, label, and overwrite flag.
            framerate (int): Output video framerate in frames per second.
            constant_rate_factor (int): FFmpeg
            CRF value (0–51, lower = better).

        Raises:
            FileNotFoundError: If no PNG frames are found or FFmpeg is missing.
            subprocess.CalledProcessError: If FFmpeg fails to encode the video.
        """
        frame_prefix = os.path.join(job.folder, f"{job.job_basename}_frame_")
        frame_pattern = f"{frame_prefix}%04d.png"
        output_mp4 = (
            os.path.splitext(job.outputfile)[0] + ".mp4"
        )  # Avoid .pse conflict

        # Check if mp4 already exists and include options for overwriting
        if os.path.exists(output_mp4):
            if not job.overwrite:
                logger.warning(
                    f"{output_mp4} already exists. Skipping movie creation."
                )
                return
            else:
                logger.info(f"{output_mp4} exists, but will be overwritten.")

        # Check for PNG files
        png_files = glob.glob(f"{frame_prefix}*.png")
        if not png_files:
            raise FileNotFoundError(
                f"No PNG frames found matching '{frame_prefix}*.png'."
            )

        # Run ffmpeg command
        ffmpeg_cmd = [
            "ffmpeg",
            "-y",  # Overwrite output file if it exists
            "-framerate",
            str(framerate),
            "-i",
            os.path.normpath(frame_pattern),  # Use %04d for ffmpeg
            "-c:v",
            "libx264",  # Uses H.264 codec for compatibility.
            "-pix_fmt",
            "yuv420p",  # ensures compatibility with most video players
            "-crf",
            str(
                constant_rate_factor
            ),  # High quality, adjust as needed (0-51, lower = better)
            os.path.normpath(output_mp4),
        ]
        logger.info(f"Executing FFmpeg command: {' '.join(ffmpeg_cmd)}")
        try:
            subprocess.run(
                ffmpeg_cmd,
                check=True,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            logger.info(f"Movie saved as {output_mp4}")
        except subprocess.CalledProcessError as e:
            logger.error(f"FFmpeg error: {e.stderr}")
            raise
        except FileNotFoundError:
            raise FileNotFoundError(
                "FFmpeg not found. Ensure it’s installed in the environment."
            )

        # Clean up PNG files
        for png_file in png_files:
            os.remove(png_file)
        logger.info("Cleaned up PNG frames.")


class PyMOLIRCMovieJobRunner(PyMOLMovieJobRunner):
    """
    Specialized PyMOL job runner for IRC trajectory animations.

    Extends the movie runner for visualizing Intrinsic Reaction
    Coordinate (IRC) trajectories without rotation, focusing on
    the molecular changes along the reaction path.
    """

    JOBTYPES = ["pymol_ircmovie"]

    def _get_rotation_command(self, job, command):
        """
        Override rotation for IRC movies.

        IRC movies display reaction trajectories and don't need
        rotation effects, so this method returns the command unchanged.

        Args:
            job: PyMOL IRC movie job object.
            command: Command string to return unchanged.

        Returns:
            str: Unmodified command string (no rotation for IRC).
        """
        # no rotation commands for ircmovie
        return command


class PyMOLNCIJobRunner(PyMOLVisualizationJobRunner):
    """
    Specialized PyMOL job runner for NCI (Non-Covalent Interactions) analysis.

    Provides visualization capabilities for non-covalent interaction
    analysis using density and gradient cube files with specialized
    PyMOL commands for isosurface generation and coloring.
    """

    JOBTYPES = ["pymol_nci"]

    def _job_specific_commands(self, job, command):
        """
        Add NCI-specific visualization commands.

        Incorporates commands for loading cube files, hiding labels,
        and generating NCI isosurfaces with appropriate coloring
        for interaction analysis.

        Args:
            job: PyMOL NCI job object.
            command: Command string to extend.

        Returns:
            str: Command string with NCI-specific commands.
        """
        command = self._hide_labels(job, command)
        command = self._load_cube_files(job, command)
        command = self._add_refresh_command(job, command)  # adding sync fails
        command = self._run_nci_command(job, command)
        command = self._add_ray_command(job, command)
        return command

    def _load_cube_files(self, job, command):
        """
        Load density and gradient cube files for NCI analysis.

        Loads the required density and gradient cube files that
        contain the electronic structure data needed for NCI
        visualization and analysis.

        Args:
            job: PyMOL NCI job object.
            command: Command string to extend.

        Returns:
            str: Command string with cube file loading commands.

        Raises:
            AssertionError: If required cube files are not found.
        """
        dens_file = os.path.join(
            job.folder, f"{job.source_basename}-dens.cube"
        )
        grad_file = os.path.join(
            job.folder, f"{job.source_basename}-grad.cube"
        )
        assert os.path.exists(
            dens_file
        ), f"Density cube file {dens_file} not found!"
        assert os.path.exists(
            grad_file
        ), f"Gradient cube file {grad_file} not found!"

        command += f"; load {quote_path(dens_file)}"
        command += f"; load {quote_path(grad_file)}"

        return command

    def _run_nci_command(self, job, command):
        """
        Execute the appropriate NCI visualization command.

        Runs the NCI analysis command with the appropriate mode
        (binary, intermediate, or standard) based on job configuration
        to generate non-covalent interaction visualizations.

        Args:
            job: PyMOL NCI job object with analysis mode settings.
            command: Command string to extend.

        Returns:
            str: Command string with NCI visualization command.
        """
        if job.binary:
            command += f"; nci_binary {job.source_basename}"
        elif job.intermediate:
            command += f"; nci_intermediate {job.source_basename}"
        else:
            command += f"; nci {job.source_basename}"
        return command


class PyMOLMOJobRunner(PyMOLVisualizationJobRunner):
    """
    Specialized PyMOL job runner for molecular orbital visualization.

    Provides visualization capabilities for molecular orbitals by
    integrating with Gaussian calculations to generate cube files
    and create isosurface visualizations of HOMO, LUMO, or specific
    molecular orbitals.
    """

    JOBTYPES = ["pymol_mo"]

    def _prerun(self, job):
        """
        Perform pre-execution setup for molecular orbital visualization.

        Prepares all required artifacts before launching PyMOL by
        assigning file paths, converting the binary checkpoint to
        a formatted checkpoint (.fchk), generating the MO cube file,
        and writing a PML script that defines the isosurfaces.

        Args:
            job: PyMOL MO job object to prepare.
        """
        self._assign_variables(job)
        self._generate_fchk_file(job)
        self._generate_mo_cube_file(job)
        self._write_molecular_orbital_pml(job)

    def _generate_mo_cube_file(self, job):
        """
        Generate a molecular orbital cube file via Gaussian's cubegen.

        Generates a cube file for either a specific MO number, HOMO,
        or LUMO, based on the job settings. Exactly one of these
        options must be selected; otherwise a ValueError is raised.

        Args:
            job: PyMOL MO job object with orbital selection flags.

        Raises:
            ValueError: If zero or multiple orbital selections are provided.
        Returns:
            run cubegen_command and returns None
            cubegen_command generatess the appropriate .cube file
            based on the job type (job.job_basename; nci/spin etc)
            from job.source_basename.fchk file.
        """
        gaussian_exe = self._get_gaussian_executable(job)

        selected = sum(
            [
                job.number is not None,
                job.homo,
                job.lumo,
            ]
        )

        if selected != 1:
            raise ValueError(
                "You must specify exactly one of --number, --homo, or --lumo."
            )

        if os.path.exists(f"{job.job_basename}.cube"):
            logger.info(f"cube file {job.job_basename}.cube already exists.")
            return

        mo_type = None
        if job.number:
            mo_type = f"{job.number}"

        if job.homo:
            mo_type = "HOMO"

        if job.lumo:
            mo_type = "LUMO"

        if mo_type is None:
            raise ValueError(
                f"No MO specified, MO type/number given is: {mo_type}"
            )

        cubegen_command = (
            f"{gaussian_exe}/cubegen 0 MO={mo_type} {job.source_basename}.fchk "
            f"{job.job_basename}.cube 0 h"
        )

        run_command(cubegen_command)

    def _write_molecular_orbital_pml(
        self,
        job,
    ):
        """
        Write a PML script to visualize the MO isosurfaces.

        Creates a PyMOL script that loads the generated MO cube file
        and defines positive/negative isosurfaces with distinct colors
        and a configurable transparency level.

        Args:
            job: PyMOL MO job object.
        """

        pml_file = os.path.join(job.folder, f"{job.mo_basename}.pml")
        if os.path.exists(pml_file):
            logger.warning(f"PML file {pml_file} already exists! Overwriting.")
        positive_color, negative_color = _resolve_mo_phase_colors(job)
        with open(pml_file, "w", encoding="utf-8") as f:
            f.write(f"load {job.mo_basename}.cube\n")
            f.write(
                f"isosurface pos_iso, {job.mo_basename}, {job.isosurface_value}\n"
            )
            f.write(
                f"isosurface neg_iso, {job.mo_basename}, {-job.isosurface_value}\n"
            )
            f.write("print(pos_iso)\n")
            f.write("print(neg_iso)\n")
            f.write(
                _format_mo_surface_color_commands(
                    positive_color,
                    negative_color,
                )
            )
            f.write(f"set transparency, {job.transparency_value}\n")
            f.write(f"set surface_quality, {job.surface_quality}\n")
            f.write(f"set antialias, {job.antialias_value}\n")
            logger.info(f"Wrote PML file: {pml_file}")

    def _job_specific_commands(self, job, command):
        """
        Add MO-specific commands to the PyMOL command string.

        Hides labels, loads the generated PML script, and enables
        ray tracing for higher-quality rendering.

        Args:
            job: PyMOL MO job object.
            command: Existing command string to extend.

        Returns:
            str: Extended command string with MO-specific commands.
        """
        command = self._hide_labels(job, command)
        command = self._call_pml(job, command)
        command = self._add_ray_command(job, command)
        return command

    def _offset_labels(self, job, command):
        """
        No label offsetting for MO visualization.

        Labels are hidden in MO visualizations, so this method
        returns the command unchanged.

        Args:
            job: PyMOL MO job object (unused).
            command: Current command string.

        Returns:
            str: Unmodified command string.
        """
        return command

    def _call_pml(self, job, command):
        """
        Load the generated PML script for MO visualization.

        Adds a PyMOL command to load the PML script that configures
        MO isosurfaces and styling.

        Args:
            job: PyMOL MO job object.
            command: Current command string to extend.

        Returns:
            str: Extended command string with PML load command.
        """
        pml_file = os.path.join(job.folder, f"{job.mo_basename}.pml")
        command += f"; load {quote_path(pml_file)}"
        return command


class PyMOLSpinJobRunner(PyMOLVisualizationJobRunner):
    """
    PyMOL job runner for spin density visualization.

    Specialized runner for creating spin density visualizations using
    PyMOL. Generates spin density cube files from Gaussian calculations
    and creates PyMOL sessions with isosurface representations.
    """

    JOBTYPES = ["pymol_spin"]

    def _prerun(self, job):
        """
        Execute pre-run setup for spin density visualization.

        Performs all necessary setup steps including variable assignment,
        fchk file generation, spin cube file generation, and PML script
        creation before PyMOL execution.

        Args:
            job: PyMOL spin job instance to prepare.
        """
        self._assign_variables(job)
        self._generate_fchk_file(job)
        self._generate_spin_cube_file(job)
        self._write_spin_density_pml(job)

    def _generate_spin_cube_file(self, job):
        """
        Generate the spin density cube file.

        Uses Gaussian's cubegen utility to create a cube file containing
        spin density data from the formatted checkpoint file.

        Args:
            job: PyMOL spin job instance containing grid parameters.
        """
        gaussian_exe = self._get_gaussian_executable(job)

        cubegen_command = f"{gaussian_exe}/cubegen 0 spin {job.source_basename}.fchk {job.job_basename}.cube {job.npts}"
        run_command(cubegen_command)

    def _write_spin_density_pml(self, job):
        """
        Write the .pml file based on the .cube file.

        Creates a PyMOL script file that loads the spin density cube
        file and sets up positive/negative isosurfaces with appropriate
        coloring and transparency settings.

        Args:
            job: PyMOL spin job instance.
        """

        pml_file = os.path.join(job.folder, f"{job.spin_basename}.pml")
        if os.path.exists(pml_file):
            logger.warning(f"PML file {pml_file} already exists. Overwriting.")
        with open(pml_file, "w", encoding="utf-8") as f:
            f.write(f"load {job.spin_basename}.cube\n")
            f.write(
                f"isosurface pos_iso_spin, {job.spin_basename}, {job.isosurface_value}\n"
            )
            f.write(
                f"isosurface neg_iso_spin, {job.spin_basename}, {-job.isosurface_value}\n"
            )
            f.write(
                f"ramp_new ramp, {job.spin_basename}, [{-job.isosurface_value},{job.isosurface_value}], [red, blue]\n"
            )
            f.write("set surface_color, ramp, pos_iso_spin\n")
            f.write("set surface_color, ramp, neg_iso_spin\n")
            f.write(f"set transparency, {job.transparency_value}\n")
            f.write(f"set surface_quality, {job.surface_quality}\n")
            f.write(f"set antialias, {job.antialias_value}\n")
            f.write(f"set ray_trace_mode, {job.ray_trace_mode}\n")
            logger.info(f"Wrote PML file: {pml_file}")

    def _job_specific_commands(self, job, command):
        """
        Add job-specific commands for spin density visualization.

        Configures PyMOL commands specific to spin density visualization
        including label hiding, PML file loading, and ray tracing setup.

        Args:
            job: PyMOL spin job instance.
            command: Current command string to extend.

        Returns:
            str: Extended command string with spin-specific commands.
        """
        command = self._hide_labels(job, command)
        command = self._call_pml(job, command)
        command = self._add_ray_command(job, command)
        return command

    def _offset_labels(self, job, command):
        """
        Handle label offset for spin density visualization.

        Label offsetting is not needed for spin density visualization
        as labels are typically hidden for this type of visualization.

        Args:
            job: PyMOL spin job instance.
            command: Current command string.

        Returns:
            str: Unchanged command string.
        """
        # not needed for spin density visualization
        return command

    def _call_pml(self, job, command):
        """
        Call the PML file for spin density visualization.

        Adds PyMOL command to load the generated PML script containing
        spin density isosurface setup and visualization settings.

        Args:
            job: PyMOL spin job instance.
            command: Current command string to extend.

        Returns:
            str: Extended command string with PML loading command.
        """
        pml_file = os.path.join(job.folder, f"{job.spin_basename}.pml")
        command += f"; load {quote_path(pml_file)}"
        return command


class PyMOLAlignJobRunner(PyMOLJobRunner):
    JOBTYPES = ["pymol_align"]
    MAX_MOLECULES_PER_BATCH = 100  # Maximum molecules per batch

    def _write_input(self, job):
        """Prepare input files and check if batch processing is needed"""
        job.xyz_absolute_paths = []
        job.mol_names = []
        mol = job.molecule
        mol_list = mol if isinstance(mol, list) else [mol]

        # Check if batch processing is needed
        total_molecules = len(mol_list)
        if total_molecules > self.MAX_MOLECULES_PER_BATCH:
            logger.info(
                f"Enabling batch processing: {total_molecules} molecules will be processed in {(total_molecules + self.MAX_MOLECULES_PER_BATCH - 1) // self.MAX_MOLECULES_PER_BATCH} batches"
            )
            job.use_batch_processing = True
            job.total_batches = (
                total_molecules + self.MAX_MOLECULES_PER_BATCH - 1
            ) // self.MAX_MOLECULES_PER_BATCH
        else:
            job.use_batch_processing = False
            job.total_batches = 1

        # Write all XYZ files
        for m in mol_list:
            if not isinstance(m, Molecule):
                raise ValueError(f"Object {m} is not of Molecule type!")
            if not hasattr(m, "name"):
                raise ValueError("Molecule object missing .name attribute!")
            name = m.name
            xyz_path = os.path.join(job.folder, f"{name}.xyz")
            abs_xyz_path = os.path.abspath(xyz_path)
            if os.path.exists(abs_xyz_path):
                logger.info(f"File {abs_xyz_path} exists, skipping write.")
            else:
                m.write(abs_xyz_path, format="xyz", mode="w")
                logger.info(f"Writing molecule {name} to {abs_xyz_path}")
            job.xyz_absolute_paths.append(abs_xyz_path)
            job.mol_names.append(name)

    def run(self, job, **kwargs):
        """Execute alignment task with batch processing support"""
        # Execute preprocessing and input preparation
        # first to set batch processing flag
        self._prerun(job)
        self._write_input(job)

        # Now check if batch processing is needed
        if hasattr(job, "use_batch_processing") and job.use_batch_processing:
            # Use batch processing
            logger.info(
                f"Starting batch processing: {len(job.xyz_absolute_paths)} molecules in {job.total_batches} batches"
            )
            return self._run_batch_processing(job, **kwargs)
        else:
            # Use original single batch processing - execute all
            # steps to ensure consistency with original behavior
            logger.info(
                f"Using single batch processing: {len(job.xyz_absolute_paths)} molecules"
            )
            command = self._get_command(job)
            env = self._update_os_environ(job)
            process = self._create_process(job, command, env)
            self._run(process, **kwargs)  # Wait for process to complete
            self._postrun(job)
            self._postrun_cleanup(job)  # Clean up error files etc
            return job

    def _run_batch_processing(self, job, **kwargs):
        """Main batch processing logic"""
        # _prerun and _write_input have already been called in run method
        xyz_paths = job.xyz_absolute_paths
        mol_names = job.mol_names

        # Process each batch in sequence
        for batch_idx in range(job.total_batches):
            start_idx = batch_idx * self.MAX_MOLECULES_PER_BATCH
            end_idx = min(
                (batch_idx + 1) * self.MAX_MOLECULES_PER_BATCH, len(xyz_paths)
            )

            batch_paths = xyz_paths[start_idx:end_idx]
            batch_names = mol_names[start_idx:end_idx]

            logger.info(
                f"Processing batch {batch_idx + 1}/{job.total_batches}: {len(batch_paths)} molecules"
            )

            # Create and execute independent command for this batch
            self._execute_batch(job, batch_idx, batch_paths, batch_names)

        self._postrun(job)
        self._postrun_cleanup(job)  # Ensure error files etc are cleaned up
        return job

    def _execute_batch(self, job, batch_idx, batch_paths, batch_names):
        """Execute single batch - cumulative save to same PSE file"""
        # All batches save to the same PSE file
        final_pse = os.path.join(job.folder, f"{job.label}.pse")

        # Build PyMOL command
        exe = quote_path(self.executable)

        if batch_idx == 0:
            # First batch: load molecules directly
            first_mol = quote_path(batch_paths[0])
            command = f"{exe} {first_mol}"

            # Load additional molecules
            if len(batch_paths) > 1:
                for path in batch_paths[1:]:
                    command += f" {quote_path(path)}"
        else:
            # Subsequent batches: open existing PSE file first
            command = f"{exe} {quote_path(final_pse)}"

        # All batches need to add style script to
        # ensure pymol_style function is available
        command = self._add_style_script(job, command)

        # Add PyMOL options
        if job.quiet_mode:
            command += " -q"
        if job.command_line_only:
            command += " -c"

        # Build PyMOL command strings
        pymol_commands = []

        if batch_idx == 0:
            # First batch: apply style and alignment to all molecules
            # Apply style to each molecule
            for name in batch_names:
                if job.style is None or job.style.lower() == "pymol":
                    pymol_commands.append(f"pymol_style {name}")
                elif job.style.lower() == "cylview":
                    pymol_commands.append(f"cylview_style {name}")
                elif job.style.lower().replace("-", "_") == "cylview_flat":
                    pymol_commands.append(f"cylview_flat_style {name}")
                else:
                    raise ValueError(
                        f"The style {job.style} is not available!"
                    )

            # Alignment commands - align all to GLOBAL
            # first molecule (not batch first molecule)
            global_ref = job.mol_names[
                0
            ]  # Always use global first molecule as reference
            align_cmds = []
            for name in batch_names:
                if (
                    name != global_ref
                ):  # Don't align the reference molecule to itself
                    align_cmds.append(f"align {name}, {global_ref}")
            if align_cmds:
                pymol_commands.extend(align_cmds)
        else:
            # Subsequent batches: load new molecules, apply
            # style, and align to global first molecule
            for i, path in enumerate(batch_paths):
                pymol_commands.append(f"load {quote_path(path)}")
                # Apply style to each newly loaded molecule
                name = batch_names[i]
                if job.style is None or job.style.lower() == "pymol":
                    pymol_commands.append(f"pymol_style {name}")
                elif job.style.lower() == "cylview":
                    pymol_commands.append(f"cylview_style {name}")
                elif job.style.lower().replace("-", "_") == "cylview_flat":
                    pymol_commands.append(f"cylview_flat_style {name}")
                else:
                    raise ValueError(
                        f"The style {job.style} is not available!"
                    )

            # Align to global first molecule (job.mol_names[0])
            global_ref = job.mol_names[0]
            for name in batch_names:
                pymol_commands.append(f"align {name}, {global_ref}")

        # Save to same PSE file and quit
        pymol_commands.append("viewport 800, 600")
        pymol_commands.append("zoom")
        pymol_commands.append(f"save {quote_path(final_pse)}")
        pymol_commands.append("quit")

        # Combine all commands
        pymol_cmd_string = "; ".join(pymol_commands)
        command += f' -d "{pymol_cmd_string}"'

        logger.info(
            f"Executing batch {batch_idx + 1}/{job.total_batches}: {len(batch_names)} molecules"
        )

        # Execute command
        try:
            env = os.environ.copy()
            # Use append mode for batches after the first one to preserve logs
            append_logs = batch_idx > 0
            process = self._create_process(
                job, command, env, append_mode=append_logs
            )
            # Wait for process to complete
            self._run(process)
            if process.returncode != 0:
                logger.error(
                    f"Batch {batch_idx + 1} execution failed, return code: {process.returncode}"
                )
                raise RuntimeError(f"Batch {batch_idx + 1} execution failed")
            else:
                logger.info(
                    f"Batch {batch_idx + 1} executed successfully, cumulative save to: {final_pse}"
                )
        except Exception as e:
            logger.error(f"Error executing batch {batch_idx + 1}: {e}")
            raise

    def _add_style_script(self, job, command):
        """Add style script to command"""
        if job.pymol_script is None:
            style_file_path = os.path.join(
                job.folder, "zhang_group_pymol_style.py"
            )
            if os.path.exists(style_file_path):
                job_pymol_script = style_file_path
            else:
                logger.info("Using default style file")
                job_pymol_script = self._generate_visualization_style_script(
                    job
                )
            if os.path.exists(job_pymol_script):
                command += f" -r {quote_path(job_pymol_script)}"
        else:
            if not os.path.exists(job.pymol_script):
                raise FileNotFoundError(
                    f"Specified PyMOL style file does not exist: {job.pymol_script}"
                )
            command += f" -r {quote_path(job.pymol_script)}"
        return command

    def _get_visualization_command(self, job):
        """Generate visualization command for non-batch processing"""
        exe = quote_path(self.executable)
        xyz_paths = job.xyz_absolute_paths
        if not xyz_paths:
            raise ValueError(
                "No XYZ files found. Ensure _write_input is called first."
            )

        first_mol = quote_path(xyz_paths[0])
        load_cmds = [quote_path(path) for path in xyz_paths[1:]]
        command = f"{exe} {first_mol}"
        if load_cmds:
            command += f" {' '.join(load_cmds)}"

        # Add style script
        command = self._add_style_script(job, command)

        if job.quiet_mode:
            command += " -q"
        if job.command_line_only:
            command += " -c"
        return command

    def _setup_style(self, job, command):
        """Set up style commands"""
        molnames = job.mol_names
        if job.style is None or job.style.lower() == "pymol":
            style_cmds = "; ".join(
                [f"pymol_style {name}" for name in molnames]
            )
            command += f' -d "{style_cmds}'
        elif job.style.lower() == "cylview":
            style_cmds = "; ".join(
                [f"cylview_style {name}" for name in molnames]
            )
            command += f' -d "{style_cmds}'
        elif job.style.lower().replace("-", "_") == "cylview_flat":
            style_cmds = "; ".join(
                [f"cylview_flat_style {name}" for name in molnames]
            )
            command += f' -d "{style_cmds}'
        else:
            raise ValueError(f"The style {job.style} is not available!")
        return command

    def _job_specific_commands(self, job, command):
        """Add alignment-specific commands"""
        command = self._align_command(job, command)
        return command

    def _align_command(self, job, command):
        """Add alignment commands"""
        molnames = job.mol_names
        align_cmds = []
        for i in range(1, len(molnames)):
            align_cmds.append(f"align {molnames[i]}, {molnames[0]}")
        if align_cmds:
            pymol_cmds = "; ".join(align_cmds)
            command += f"; {pymol_cmds}"
        return command
