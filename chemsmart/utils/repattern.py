eV_pattern = r"([\d\.]+) eV"
nm_pattern = r"([\d\.]+) nm"
f_pattern = r"f=([\d\.]+)"
float_pattern = r"[-]?\d*\.\d+|\d+"
integer_pattern = r"^\+?\d+$"  # Non-negative integer (incl. 0)
# optional leading + allowed
float_pattern_with_exponential = (
    r"[+-]?(?:(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?|\d+(?:[eE][+-]?\d+))"
)
orca_line_integer_followed_by_floats = (
    rf"^\s*[+-]?\d+(?:\s+{float_pattern_with_exponential})+\s*$"
)
raw_energy_value_pattern = r"(-\d+\.\d+)"

element_token = r"[A-Z][a-z]?"
orca_mayer_population_analysis_line_pattern = rf"^\s*(?:\+?\d+)\s+{element_token}(?:\s+{float_pattern_with_exponential}){{6}}\s*$"

xyz_filename_pattern = r"([^\s\"']+\.xyz\b)"
allxyz_filename_pattern = r"([^\s\"']+\.allxyz\b)"
# \b ensures that the match ends right after xyz
# and is not followed by something like: xyz1, xyzabc xyz_thing
# It will match if .xyz is followed by: a
# space, a quote, end of line, punctuation

# Pattern to match the solvent name in a %cosmors solventfilename line, e.g.:
#   solventfilename "water"
# Captures the name (without quotes).  Used to locate the corresponding
# .cosmorsxyz file (name + ".cosmorsxyz") and copy it to scratch.
solventfilename_block_pattern = r'(?i)solventfilename\s+"([^"]+)"'

normal_mode_pattern = r"\s*(\d+)\s+(\d+)((?:\s+[+-]?\d*\.\d+)+)\s*"
frozen_coordinates_pattern = (
    r"\s*([A-Z][a-z]?)\s+(-1|0)\s+(-?\d+\.\d*)\s+(-?\d+\.\d*)\s+(-?\d+\.\d*)"
)
scf_energy_pattern = r"SCF Done:\s+E\([^)]*\)\s*=\s*([-.\d]+)"
gaussian_charge_multiplicity_pattern = (
    r"Charge\s*=\s*([+-]?\d+)\s+Multiplicity\s*=\s*([+-]?\d+)(?:\s|$)"
)
td_energy_pattern = (
    r"^Total Energy,\s*E\(TD-HF/TD-DFT\)\s*=\s*"
    r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)\s*$"
)
spin_squared_pattern = (
    r"S\*\*2 before annihilation\s+([-+0-9.DEde]+),"
    r"\s+after\s+([-+0-9.DEde]+)"
)
mp2_energy_pattern = r"EUMP2\s*=\s*(.*)"
oniom_gridpoint_pattern = r"ONIOM:\s+gridpoint\s+(\d+)\s+method:\s+(\w+)\s+system:\s+(\w+)\s+energy:\s+([+-]?\d*\.\d+|\d+)"
oniom_energy_pattern = r"ONIOM:\s+extrapolated energy\s*=\s*(.*)"
xyz_energy_pattern = r"Energy\(Hartree\):\s*(-?\d+\.\d+)"

# standard coordinate pattern with (symbol x y z)
standard_coord_pattern = (
    r"\s*[A-Z][a-z]?\s+-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s*"
)

"""
An example of the relevant part of the output describing the structure is:
        | 20> * xyz 0 1
        | 21> O -0.00000000323406
        0.00000000000000 0.08734060152197
        | 22> H -0.75520523910536
        0.00000000000000 -0.50967029975151
"""
orca_input_coordinate_in_output = r"(?i)\|\s+(\d+)>\s+(\w+)\s+([-+]?\d*\.\d+)\s+([-+]?\d*\.\d+)\s+([-+]?\d*\.\d+)"

"""Given input example:
        Mayer bond orders larger than 0.100000
        B( 25-C , 27-C ) : 1.4263 B( 25-C , 29-H
        ) : 1.0007 B( 27-C , 58-C ) : 1.0067
        B(  0-O ,  1-H ) :   0.9959 B(  0-O ,  2-H ) :   0.9959.
"""

orca_nproc_used_line_pattern = (
    r"Program running with (\d+) parallel MPI-processes"
)

mayer_bond_order_segment_pattern = (
    r"B\(\s*(\d+)-([A-Z])\s*,\s*(\d+)-([A-Z])\s*\)\s*:\s*(\d+\.\d+)"
)

sdf_pattern = (
    r"\s*([\d\.-]+)\s+([\d\.-]+)\s+([\d\.-]+)\s+(\w+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)"
    r"\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*"
)

# regex pattern for constrained coordinates in orca input
# Examples of ORCA constraints patterns:
# Constraining bond distances : { B N1 N2 value C }
# Constraining bond angles : { A N1 N2 N1 value C }
# Constraining dihedral angles : { D N1 N2 N3 N4 value C }
# Constraining cartesian coordinates : { C N1 C }
# where the value is optional, by default
# it is the present value in the structure
constrained_bond_length_pattern_in_input = (
    r"\|\s*(\d+)>.*\{\s*B\s+(\d+)\s+(\d+)(?:\s+([\d.]+))?\s+C\s*\}"
)

constrained_bond_angles_pattern_in_input = (
    r"\|\s*(\d+)>.*\{\s*A\s+(\d+)\s+(\d+)\s+(\d+)(?:\s+([\d.]+))?\s+C\s*\}"
)

constrained_dihedrals_pattern_in_input = r"\|\s*(\d+)>.*\{\s*D\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)(?:\s+([\d.]+))?\s+C\s*\}"

# in orca output:
# Will constrain atom 2 coordinate 1
# Will constrain atom 2 coordinate 2
# Will constrain atom 2 coordinate 3
# etc.
orca_frozen_atoms_output_pattern = r"Will constrain atom \d+ coordinate \d"

# e.g. "FINAL SINGLE POINT ENERGY      -76.377481488944" or, in multiscale
# runs, "FINAL SINGLE POINT ENERGY (QM/QM2)     -216.436379933903".
# Groups: optional "label" (e.g. L-QM2, S-QM2, QM/QM2) and "energy".
orca_final_single_point_energy_pattern = (
    r"FINAL SINGLE POINT ENERGY(?:\s*\((?P<label>[^)]+)\))?"
    r"\s+(?P<energy>-?\d+\.\d+)"
)

# regex pattern for constrained coordinates in orca
# \s+[BAD] : B, A, or D with whitespace.
# example lines for match:
# 10. B(H   9,H   8)                  2.4714         0.000431 C
# 30. A(C   1,C   5,H   8)           69.0631         0.105398 C
# 49. D(H   9,C   4,C   3,C   2)   -180.0000         0.024745 C
orca_constrained_coordinates_pattern = r"^\d+\.\s+[BAD]\([A-Z][a-z]?\s+\d+,[A-Z][a-z]?\s+\d+(?:,[A-Z][a-z]?\s+\d+)?(?:,[A-Z][a-z]?\s+\d+)?\)\s+-?\d+\.\d{4}\s+\d+\.\d{6}\s+C$"

# regex pattern for QMMM calculations in orca
orca_qm_h_bond_length_pattern = r"Dist_\w+_\w+\s+[\d.]+"

# filename pattern for orca output files

# filename matches with point pxx but not with fragment fx
orca_dias_filename_point_without_fragment = r".*_p(\d+)(?:_(?!f)(.+))?\.out"

# filename matches with point pxx and fragment f1
orca_dias_filename_point_with_fragment1 = r".*_p(\d+)_(f1)(?:_(.+)?)?\.out"

# filename matches with point pxx and fragment f2
orca_dias_filename_point_with_fragment2 = r".*_p(\d+)_(f2)(?:_(.+)?)?\.out"

# filename matches with reactant r1 or r2
orca_dias_filename_with_reactant = r".*_r([12])(?:_(.+)?)?\.out"

orca_date_pattern = (
    r"\* Starting time:\s+(\w{3} \w{3}\s+\d+ \d{2}:\d{2}:\d{2} \d{4})"
)

xtb_date_pattern = (
    r"\* finished run on (\d{4}/\d{2}/\d{2}) at (\d{2}:\d{2}:\d{2})"
)


# filename pattern for gaussian output files

# filename matches with point pxx but not with fragment fx or reactant rx
# matches from the word "dias" onwards
gaussian_dias_filename_point_without_fragment_without_reactant = r"(?:(?!.*_r[12](?:_|\.)).*dias_p(\d+)(?:_((?:(?!f\d).)+))?\.log)|(?:(?!.*_r[12](?:_|\.)).*_p(\d+)(?:_((?:(?!f\d).)+))?\.log)"

# filename matches with point pxx and fragment f1
gaussian_dias_filename_point_with_fragment1 = r".*_p(\d+)_(f1)(?:_(.+)?)?\.log"

# filename matches with point pxx and fragment f2
gaussian_dias_filename_point_with_fragment2 = r".*_p(\d+)_(f2)(?:_(.+)?)?\.log"

# filename matches with reactant r1 or r2
gaussian_dias_filename_with_reactant = r".*_r([12])(?:_(.+)?)?\.log"


# Route string cleaning patterns for Gaussian link job settings

# Pattern to find optimization keywords from route string
# Matches: "opt", "opt=word", "opt=(parameters)", "opt = word", etc.
gaussian_opt_keywords_pattern = r"\bopt\s*(=\s*(\([^)]*\)|\w+))?\s*"

# Pattern to find frequency calculation keywords from route string
# Matches: "freq", "freq=numer", "freq = analytical", etc.
# The \b ensures that "freq" is matched as a whole word
# and not part of another word like "frequency"
# Although note that "frequency" is a valid Gaussian keyword,
# we'd want to avoid erroneous partial matches, eg.,
# freqency (spelling error eg)
gaussian_freq_keywords_pattern = r"\bfreq\b\s*(=\s*\w+)?\s*"

gaussian_date_pattern = r"Normal termination of Gaussian.* at (.+)\."

# Gaussian ONIOM/MM atom labels: Element-Type-Charge (negative uses Type--0.65)
gaussian_mm_element_type_charge_neg_pattern = (
    r"^([A-Za-z][a-z]?)-(.+)--(\d+(?:\.\d+)?)$"
)
gaussian_mm_element_type_charge_pos_pattern = (
    r"^([A-Za-z][a-z]?)-(.+)-(\d+(?:\.\d+)?)$"
)

# Gaussian fragment-guess atom label, e.g. C(Fragment=1); match case-insensitively
gaussian_fragment_id_pattern = r"\bfragment\s*=\s*(\d+)"

# Pattern to find multiple consecutive spaces in strings
element_partition_split_pattern = r"[\s:_-]+"
element_non_alpha_pattern = r"[^A-Za-z]"
multiple_spaces_pattern = r"\s+"

# Gaussian TDDFT output
gaussian_tddft_transition_pattern = r"^\s*(\d+[AB]?)\s*(->|<-)\s*(\d+[AB]?)\s+([-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?)\s*$"


# PyMOL strings
pymol_isosurface_pattern = r"isosurface\s*=\s*[\d\.]+"
pymol_color_range_pattern = r"range\s*=\s*[\d\.]+"


# version release
version_pattern = r'(version\s*=\s*")[^"]+(")'
release_pattern = r'(release\s*=\s*")[^"]+(")'
safe_label_pattern = r"^[a-zA-Z0-9_\-\.]+$"


# Route string sub-token splitter: splits on whitespace, '/', '=', '(', ')', ','
route_split_pattern = r"[/=(),\s]+"

# Database query patterns
# Matches a single condition: field  operator  value
# value is either a quoted string ('…' or "…") or a bare numeric token.
query_condition_pattern = (
    r"(\w+)"  # field name
    r"\s*(==|<=|>=|!=|~|<|>|=)\s*"  # operator
    r"('(?:[^'\\]|\\.)*'"  # single-quoted string value
    r'|"(?:[^"\\]|\\.)*"'  # double-quoted string value
    r"|[\w.+\-]+)"  # bare numeric / identifier value
)

# Split on AND / OR while keeping the keyword
query_logic_split_pattern = r"\s+(AND|OR)\s+"


# Gaussian gen/genecp explicit basis patterns
# Matches a shell header line, e.g. "S 8 1.00", "P 4 1.00" or "SP 3 1.00"
# Group 1: angular-momentum label (SP/S/P/D/F/G/H/I)
basis_shell_header_pattern = r"^(SP|[SPDFGHI])\s+\d+\s+[\d.]+$"

# Matches an exponent/coefficient line printed by Gaussian in verbose mode
# e.g. "Exponent=  5.6507325256D+05 Coefficients=  2.3660314690D-04"
# or, for an SP shell, "Exponent=  ... Coefficients=  <S coef>  <P coef>"
# Group 1: exponent string (Fortran D-notation); Group 2: coefficient string;
# Group 3: P coefficient string of an SP shell (None otherwise)
basis_primitive_line_pattern = (
    r"Exponent=\s*(\S+)\s+Coefficients=\s*(\S+)(?:\s+(\S+))?"
)

# Gaussian Pseudopotential Parameters section (genecp)
# Matches a center-header line, e.g. "1   47   19" or "2   17"
# (2–3 pure integer tokens: center_num, atomic_num[, n_valence_electrons])
ecp_center_header_pattern = r"^\d+(?:\s+\d+){1,2}\s*$"

# Matches an ECP term line, e.g. "2   14.2200000  -33.68992012   0.00000000"
# (r_power  exponent  coefficient  so_coefficient, with floats in D-notation)
ecp_term_pattern = r"^\d+\s+\S+\s+\S+\s+\S+\s*$"

# Gaussian formatted checkpoint scalar and array headers.
gaussian_fchk_num_atoms_pattern = r"Number of atoms\s+I\s+(\d+)\s*"
gaussian_fchk_force_constants_pattern = (
    r"Cartesian Force Constants\s+R\s+N=\s*(\d+)\s*"
)

# CHEMSMART user settings (~/.chemsmart/usersettings.yaml), CCDC section.
# The patterns work on lines of YAML text, so `chemsmart config ccdc` can
# edit the file without rewriting it. Patterns with a "{key}" slot are
# templates: fill it with re.escape(name) via .format(key=...), e.g.
#   ccdc_live_key_line_pattern.format(key=re.escape("CSDHOME"))
#
# Top-level block-style CCDC header, optionally followed by a comment:
#   "CCDC:", "CCDC:  # note"; not "CCDC: {...}" or "  CCDC:".
ccdc_block_header_pattern = r"^CCDC:[ \t]*(#.*)?$"
# A key line, commented or not; group 1 is "#" or "", group 2 the key:
#   "  CSDHOME: /x", "#  GOLD_DIR: /y"; not "  - item" or "# a note".
ccdc_key_line_pattern = r"^(#?)[ \t]*([A-Za-z_][A-Za-z0-9_]*)[ \t]*:"
# A key line, commented or not, whose value is the CCDC installation folder
# placeholder (filled into "{placeholder}" with re.escape) or a path under
# it; captures "lead" (everything before the value), "key" and "rest":
#   "#  GOLD_DIR: /path/to/CCDC/ccdc-software/gold/GOLD"
#   -> key "GOLD_DIR", rest "/ccdc-software/gold/GOLD"
# not "  X: /path/to/CCDC-real" or a value with a trailing comment.
ccdc_placeholder_line_pattern = (
    r"^(?P<lead>#?[ \t]*(?P<key>[A-Za-z_][A-Za-z0-9_]*):[ \t]*)"
    r"{placeholder}(?P<rest>/[^\s#]*)?[ \t]*$"
)
# The live (indented, uncommented) line of {key}; captures its "indent":
#   "  CSDHOME: /x"; not "#  CSDHOME: /x" or "CSDHOME: /x".
ccdc_live_key_line_pattern = r"^(?P<indent>[ \t]+){key}[ \t]*:"
# A commented line of {key}: "#  CSDHOME: /x"; not "  CSDHOME: /x".
ccdc_commented_key_line_pattern = r"^#[ \t]*{key}[ \t]*:"
# Any line of {key}, commented or not.
ccdc_any_key_line_pattern = r"^#?[ \t]*{key}[ \t]*:"

# CHEMSMART server YAML: the line opening a program section, with the program
# name filled into "{}" (with re.escape), quoted or not: "GAUSSIAN:".
yaml_top_level_key_pattern = r"^[\"']?{}[\"']?[ \t]*:"
# A commented-out key; "key" is its name:
#   "    # ENVARS: |" or "#    ENVARS: |" -> "ENVARS"
yaml_commented_key_pattern = r"^[ \t]*#[# \t]*(?P<key>\w+)[ \t]*:(?:\s|$)"
# A commented-out top-level section; "key" is its name:
#   "#PYSCF:" or "# PYSCF:  # note" -> "PYSCF"; not "# ORCA: see the wiki".
yaml_commented_section_pattern = r"^#[# \t]*(?P<key>\w+)[ \t]*:[ \t]*(?:#.*)?$"

# An indented key opening a "|" block, with the key filled into "{}":
#   "    EXTRA_COMMANDS: |  # note" -> indent "    "
yaml_literal_block_key_pattern = (
    r"^(?P<indent>[ \t]+){}[ \t]*:[ \t]*\|[-+0-9]*[ \t]*(?:#.*)?$"
)

# CHEMSMART server YAML (~/.chemsmart/server/*.yaml), conda paths in the
# program CONDA_ENV blocks. Both capture "lead" (text kept as it is), "quote"
# (None if the path is not quoted; if it is, it may contain spaces) and "root"
# (the conda installation folder to be replaced):
#   "source ~/anaconda3/etc/profile.d/conda.sh" -> root "~/anaconda3"
#   "conda activate ~/miniconda3/envs/chemsmart" -> root "~/miniconda3",
#   tail "/envs/chemsmart"; not "conda activate chemsmart" (an env name).
conda_sh_source_pattern = (
    r"(?P<lead>\bsource[ \t]+)(?P<quote>[\"'])?"
    r"(?P<root>(?(quote)(?:(?!(?P=quote))[^\r\n])+?|[^\s'\"#]+?))"
    r"(?P<tail>[/\\]etc[/\\]profile\.d[/\\]conda\.sh)(?(quote)(?P=quote))"
)
conda_activate_env_path_pattern = (
    r"(?P<lead>\bconda[ \t]+activate[ \t]+)(?P<quote>[\"'])?"
    r"(?P<root>(?(quote)(?:(?!(?P=quote))[^\r\n])+?|[^\s'\"#]+?))"
    r"(?P<tail>[/\\]envs[/\\]"
    r"(?(quote)(?:(?!(?P=quote))[^\r\n])+|[^\s'\"#]+))(?(quote)(?P=quote))"
)
# A path that the shell reads as it is, without quotes: "~/miniconda3"; not
# "/opt/Conda Root" or "C:\Users\me".
shell_safe_path_pattern = r"[\w~/.,:@%+=-]+"

# A variable in shell text: "$HOME" or "${HOME}" -> name "HOME"
shell_variable_pattern = (
    r"\$(?:(?P<name>[A-Za-z_]\w*)|{(?P<braced>[A-Za-z_]\w*)})"
)
# A line that starts by setting a variable: "export A=1", "A=1"
shell_variable_line_pattern = r"\s*(?:export\s|[A-Za-z_]\w*=)"
# One assignment of such a line, without its quotes: "A=1", "PATH=/a b:$PATH"
shell_assignment_pattern = r"(?s:(?P<name>[A-Za-z_]\w*)=(?P<value>.*))"
# "~" for the home folder, in a value or in a list of folders:
#   "~/bin/g16", "/usr/bin:~/bin"; not "/data/run~1"
shell_home_pattern = r"(?:(?<=:)|^)~(?=/|:|$)"
# Shell text that only a shell can work out: "$(which orca)", "`pwd`" or
# "${HOME:-/tmp}"
shell_only_expansion_pattern = r"`|\$\(|\${(?![A-Za-z_]\w*})"

# CHEMSMART server YAML, SERVER.EXTRA_COMMANDS: the PATH export of
# chemsmart's cli/ or scripts/ folder, quoted or not; "root" is the
# chemsmart installation folder it was written for:
#   'export PATH="~/bin/chemsmart/chemsmart/cli:$PATH"' -> "~/bin/chemsmart"
#   "export PATH=$HOME/bin/chemsmart/chemsmart/scripts:$PATH"
#   -> "$HOME/bin/chemsmart"
# A quoted folder may contain spaces. One with ":" (other than a drive,
# "C:\\") is a list of folders, so the line is the user's own; no match:
#   "export PATH=/my/tool:/old/chemsmart/cli:$PATH"
chemsmart_tool_path_export_pattern = (
    r"^[ \t]*export[ \t]+PATH=(?P<quote>[\"'])?"
    r"(?P<root>(?:[A-Za-z]:(?=[/\\]))?"
    r"(?(quote)[^\r\n\"':]+?|[^\s\"':]+?))"
    r"[/\\]chemsmart[/\\](?:cli|scripts):\$PATH"
    r"(?(quote)(?P=quote))[ \t]*$"
)
# Any of the four chemsmart exports written for the installation folder
# {root} (filled in with re.escape): PATH to {root}, {root}/chemsmart/cli
# and {root}/chemsmart/scripts, and PYTHONPATH to {root}.
chemsmart_export_line_pattern = (
    r"^[ \t]*export[ \t]+(?:PATH|PYTHONPATH)=[\"']?{root}"
    r"(?:[/\\]chemsmart[/\\](?:cli|scripts))?:\$(?:PATH|PYTHONPATH)"
    r"[\"']?[ \t]*$"
)

# Route of a multilayer calculation: ONIOM in Gaussian; QM/MM, QM/XTB, QMMM and
# similar in ORCA
# e.g., "# opt freq oniom(b3lyp/6-31g(d):uff)", "! QM/MM Opt NumFreq B3LYP"
qmmm_route_pattern = r"(?i)\boniom\b|\bQM/|\bQMMM\b"
