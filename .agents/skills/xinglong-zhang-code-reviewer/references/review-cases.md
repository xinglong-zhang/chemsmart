# Review cases

Regression examples for the review rules in SKILL.md. Check the current code before applying a case; the symbols shown are illustrations, not a current API specification. [review-evidence.md](review-evidence.md) records the source of each case.

## Dynamic `getattr` lookup

Source: [User feedback: dynamic getattr lookups](review-evidence.md#user-feedback-dynamic-getattr-lookups).

### Situation

`Molecule.__init__` sets every dataset attribute, and a schema supplies the field names at runtime:

```python
for key, unit in schema.property_units.items():
    value = getattr(molecule, key)
    if value is None:
        continue
    properties[key] = {"value": value, "unit": unit}
```

### Expected behaviour

Do not report this `getattr` as a defect or an OOP violation. The attribute name is runtime data, the constructor defines the attribute, and a wrong key raises `AttributeError`. Do not suggest replacing it with a hand-written dictionary or per-dataset attribute access only to remove the call. In particular, do not suggest `molecule.dataset_values.get(key)`: a field missing from that dictionary would be skipped silently and never stored.

Separate design concerns may still be reported as an OOP/API recommendation. Here, that means asking whether the separate attributes belong on `Molecule`, since `molecule.homo` is eV for QM9 and Hartree for revQM9. Report that concern for its own reason, not because `getattr` appears.

### Counterexample: this should still be flagged

The name is fixed, and the default hides whether the attribute was ever created:

```python
scratch_dir = getattr(job, "scratch_parent_folder", None)
```

Ask for the attribute to be initialised in the constructor, as in PR #687, so its availability does not depend on which code path has run. The same concern applies to `getattr(molecule, key, None)` when the attribute should always exist.

## Real test data

Source: [User feedback: test data and test support layout](review-evidence.md#user-feedback-test-data-and-test-support-layout).

### Situation

A PR adds a reader for a program's results file, and a test builds a failed run by hand because no committed output covers one:

```python
write_results(path, status={"normal_termination": False}, results={})
assert Output(path).normal_termination is False
```

### Expected behaviour

Ask whether the failed run can come from the program itself: a real calculation stopped by its iteration limit, committed as a small fixture, or run in the test if it is fast. A hand-written file only shows that the reader agrees with what the test's author assumed the program writes. Keep this as a recommendation, and do not report it as a defect in the reader.

### Counterexample: this should not be flagged

Some inputs cannot be real or cannot run in the test environment, so synthetic data or a narrow patch is appropriate:

```python
(tmp_path / "corrupt.h5").write_bytes(b"not an hdf5 file")
assert Output(tmp_path / "corrupt.out").normal_termination is False

with patch.object(Molecule, "from_pubchem", return_value=molecule):
    job = Job.from_pubchem("962", settings=settings, label="fetched")
```

## Test support layout

Source: [User feedback: test data and test support layout](review-evidence.md#user-feedback-test-data-and-test-support-layout).

### Situation

A new test file defines its own fixture and assertion helper, even though only that file uses them so far:

```python
@pytest.fixture()
def runner_options(pbs_server):
    return {"server": pbs_server, "scratch": False, "fake": True}


def _assert_runner_was_configured(job, options):
    assert job.jobrunner.server is options["server"]
```

### Expected behaviour

Check `tests/conftest.py` for the current layout, then ask for the fixture to move to the matching `tests/fixtures/<area>.py` module and the helper to `tests/helpers.py`. Report this as a consistency finding, not a correctness defect.

### Counterexample: this should not be flagged

A class or function that only makes sense inside one test, because it captures that test's local state, can stay there:

```python
def test_rejects_arbitrary_pickle_globals(tmp_path):
    marker = tmp_path / "unpickled"

    class Payload:
        def __reduce__(self):
            return os.mkdir, (str(marker),)
```

Also do not ask for a mass migration of private helpers in test files the PR does not change.

## Program name spelling

Source: [User feedback: program name spelling](review-evidence.md#user-feedback-program-name-spelling).

### Situation

A documentation page uses the lowercase name, or another spelling, for the program:

```rst
Point chemsmart at the ``bin`` directory, because ChemSmart reads the results.
```

### Expected behaviour

Ask for `CHEMSMART` wherever the text means the program: "Point CHEMSMART at the ``bin`` directory, because CHEMSMART reads the results." Report this as a consistency finding, not a correctness defect, and list repeated uses together.

### Counterexample: this should not be flagged

These are the command, or names that must match the code or the system:

```rst
Run ``chemsmart sub pyscf -p test -f molecule.xyz sp``.

.. code:: bash

   conda activate chemsmart
   cd chemsmart

.. automodule:: chemsmart.cli.run

See https://chemsmart.readthedocs.io and ``~/.chemsmart/server/SLURM.yaml``.
```

## Cached values on mutable objects

Source: [User feedback: cached_property and property](review-evidence.md#user-feedback-cached_property-and-property).

### Situation

A property is cached on a class whose inputs can be reassigned, and a caller copies the object and then changes it:

```python
class Molecule:
    @cached_property
    def distance_matrix(self):
        return cdist(self.positions, self.positions)

    def displaced(self, new_positions):
        molecule = self.copy()
        molecule.positions = new_positions
        return molecule
```

### Expected behaviour

Report a correctness finding. If `distance_matrix` was read before `displaced()` is called, the new molecule returns the old distances, because the copy keeps the cached value. Ask for `@property`, a regression test that compares the displaced molecule with a freshly built one, and a check of callers:

```python
distances = self.distance_matrix  # compute once, not per atom pair
for i in range(n_atoms):
    for j in range(i + 1, n_atoms):
        bond_length = distances[i, j]
```

### Counterexample: this should not be flagged

The value comes from a file that the object parses and nothing reassigns its inputs, so caching avoids repeated parsing and cannot go stale in normal use:

```python
class OutputFile:
    @cached_property
    def contents(self):
        with open(self.filename) as f:
            return f.readlines()
```

Also do not report a stale-value bug when no code path changes the input after the value is read. Raise that as an OOP/API recommendation if the class permits such a change.

## Duplicating an existing method

Source: [User feedback: external level of theory, PR #732](review-evidence.md#user-feedback-external-level-of-theory-pr-732).

### Situation

A runner gains a helper to copy results back from scratch, including folders:

```python
class JobRunner:
    @staticmethod
    def _copy_to_job_folder(path, job):
        if os.path.isdir(path):
            shutil.copytree(path, os.path.join(job.folder, os.path.basename(path)), dirs_exist_ok=True)
        else:
            shutil.copy(path, job.folder)
```

### Expected behaviour

Report two OOP/API findings. Ownership: the helper only uses `job.folder`, so it belongs to the job, not the runner that calls it. Reuse: `Job.backup_file(path, folder=job.folder)` already copies files and folders, and its rename-aside behaviour for an existing folder keeps two runs apart, where `dirs_exist_ok=True` would merge them. Ask the runners to call `job.backup_file(...)` and not to add `Job.copy_to_job_folder()` or `Job.backup_folder()`. Read the existing method before judging it: it is public, and its semantics are the better fit.

### Counterexample: this should not be flagged

A new method whose behaviour differs from the existing one in a way callers need, with the difference stated:

```python
def backup_file(self, file, folder=None, remove=False): ...    # copies or moves one path
def backup(self, **kwargs): ...                                 # backs up this job's known outputs into bk.<timestamp>/
```

Different responsibilities, not duplicates. Here, extend `backup()`'s host implementations to include new outputs instead of adding another method.

## Nested subcommands of reused Click commands

Source: [User feedback: external level of theory, PR #732](review-evidence.md#user-feedback-external-level-of-theory-pr-732).

### Situation

A new group reuses existing commands to apply a new setting:

```python
@gaussian.group("external", cls=MyGroup)
def external(ctx, backend, ...):
    ctx.obj["job_settings"].external = spec

for command in (opt, ts, modred, scan, irc, sp):
    external.add_command(command)
```

`opt` and `ts` already have a `qmmm` subcommand, which builds fresh settings from a fixed list of inherited fields that omits `external`.

### Expected behaviour

Report a correctness finding: `external -b xtb opt qmmm ...` is listed by `--help`, exits 0, and runs ONIOM at the project's level of theory under the label `*_opt_xtb_qmmm`. Ask for the unsupported combination to raise `click.UsageError`, with a `WIP` note if support is planned, and a CLI test for each host program.

### Counterexample: this should not be flagged

The reused commands are leaf commands, or every nested subcommand inherits the new setting through the same merge path, verified by a test.

## Parser patterns from guessed output

Source: [User feedback: external level of theory, PR #732](review-evidence.md#user-feedback-external-level-of-theory-pr-732).

### Situation

A parser gains a pattern for a line no committed output contains, tested against a fixture made by rewriting another program's log:

```python
external_recovered_energy_pattern = r"Recovered energy=\s*([-+]?\d*\.\d+)"
```

### Expected behaviour

Ask for a real output (or a short real run) before merging the pattern, and check how many times the line appears per step. In this case the program prints two energy lines per evaluation, and matching both would double the energies and shift their pairing with structures without any error. Keep it as a recommendation unless a concrete mismatch is shown.

### Counterexample: this should not be flagged

The pattern is tested against a committed real output that contains the line, and the test asserts that energy i pairs with structure i.

## Program name in prose

Source: [User feedback: external level of theory, PR #732](review-evidence.md#user-feedback-external-level-of-theory-pr-732) and [PR #612](https://github.com/xinglong-zhang/chemsmart/pull/612#discussion_r3563653821).

### Situation

```python
"""Job runners set it to ``<label>_external.log``. Chemsmart's launcher ..."""
sys.stderr.write("chemsmart external calculation failed:\n")
f"# chemsmart external log: host {host}"
```

### Expected behaviour

Report a consistency finding listing every occurrence: use `CHEMSMART` in docstrings, comments, messages and file headers. Find them by searching the added lines, not by reading.

### Counterexample: this should not be flagged

Identifiers stay lowercase:

```python
from chemsmart.io.external import build_engine
EXTERNAL_LOG_ENV = "CHEMSMART_EXTERNAL_LOG"
script = "chemsmart_external_xtb_1a2b3c4d.py"   # chemsmart run gaussian ... external ...
```

## Constants and regex defined locally

Source: [User feedback: external level of theory, PR #732](review-evidence.md#user-feedback-external-level-of-theory-pr-732) and [PR #310](https://github.com/xinglong-zhang/chemsmart/pull/310).

### Situation

```python
# chemsmart/io/external.py
BOHR_TO_ANG = 0.529177210903   # CODATA 2018
EV_PER_HA = 27.211386245988

# chemsmart/jobs/orca/settings.py
tokens = re.findall(r"[^\s!]+", route_string)
```

### Expected behaviour

Ask for the conversion factors to move to `chemsmart/utils/constants.py`, derived from `ase.units` like the rest of the repository, so values agree across modules, and for the pattern to move to `chemsmart/utils/repattern.py` with a descriptive name and comment.

### Counterexample: this should not be flagged

Feature configuration is not a physical constant and can stay with its feature:

```python
HESSIAN_MODES = ("auto", "analytic", "fd")
DEFAULT_FD_STEP = 0.005  # Angstrom
```

## Removing a correct test to pass new code

Source: [Extended historical sample](review-evidence.md#extended-historical-sample).

### Situation

A refactor of output parsing changes an existing expected value and deletes a test data file:

```diff
-    assert len(g16_output.all_structures) == 6
+    assert len(g16_output.all_structures) == 5
-tests/data/GaussianTests/outputs/CH3CH3.log
```

### Expected behaviour

Ask why each expected value changed and why the file was removed, and check the original value against the output file. If the original was correct, report a correctness finding: the change hides a regression.

### Counterexample: this should not be flagged

The PR shows the old expected value was wrong, with evidence from the file or independent software, and updates the assertion with that explanation.

## Keyword catch-alls

Source: [Technical review of the guidance](review-evidence.md#technical-review-of-the-guidance).

### Situation

A new runner option is added through a catch-all, and a command reuses a decorator whose options it ignores:

```python
class NewJobRunner(JobRunner):
    def __init__(self, server, scratch=None, **kwargs):
        super().__init__(server, scratch=scratch, **kwargs)
        self.keep_files = kwargs.get("keep_files", False)

@click_jobrunner_options        # adds --num-cores, --mem-gb, ...
@click.command()
def summary(**kwargs): ...      # never uses them
```

### Expected behaviour

Report an OOP/API finding: `NewJobRunner(server, keep_file=True)` runs with `keep_files=False` and no error, and `summary --num-cores 8` silently does nothing. Ask for `keep_files` to be an explicit parameter and for `summary` to use only the option groups it needs. Do not ask to remove existing catch-alls in `Job` or `JobRunner` in the same PR.

### Counterexample: this should not be flagged

`**kwargs` forwarded unchanged to a callee whose signature validates them:

```python
def create(cls, molecule, **kwargs):
    return cls(molecule=molecule, **kwargs)   # cls.__init__ rejects unknown keys
```

## Net spin versus radical character

Source: [Technical review of the guidance](review-evidence.md#technical-review-of-the-guidance).

### Situation

A PR adds a property for radical analysis on top of the existing definition:

```python
@property
def is_radical(self):
    return self.num_unpaired_electrons > 0   # num_unpaired_electrons = multiplicity - 1
```

### Expected behaviour

Report a correctness finding: a broken-symmetry open-shell singlet (multiplicity 1, `<S**2>` near 1, e.g. after `stable=opt`) is a diradical, but `is_radical` returns `False`; `tests/data/GaussianTests/outputs/link/oxygen_openshell_singlet_sp_link.log` (`<S**2>` = 1.005) is a real test case. Ask for the property to use the spin-density or orbital information it needs, or to be named and documented as a net-spin check, with an open-shell singlet test using a real output.

### Counterexample: this should not be flagged

A property documented as the net spin, used only for high-spin bookkeeping such as xTB's `--uhf`:

```python
def uhf(self):
    """xTB --uhf: N_alpha - N_beta = multiplicity - 1."""
    return self.multiplicity - 1
```

## Duplicates under different names

Source: [User feedback: duplicate and redefinition checks](review-evidence.md#user-feedback-duplicate-and-redefinition-checks).

### Situation

A PR adds a torsion function to a new module; `Molecule` already computes dihedrals:

```python
def compute_torsion(a, b, c, d):
    first = np.asarray(a) - np.asarray(b)
    axis = np.asarray(c) - np.asarray(b)
    ...
    return np.degrees(np.arctan2(sin_part, cos_part))
```

### Expected behaviour

Run `scripts/find_duplicates.py --base main`. It reports `same-body` against the existing dihedral routine even though the function, parameter and variable names all differ. Read both, then report an OOP/API finding asking the PR to call the existing method, `molecule.get_dihedral_from_positions(...)` (or `molecule.get_dihedral(i, j, k, l)` with 1-based atom indices), not to keep a second implementation. A `similar-body` hit for a variant that returns radians suggests one function with a `degrees` argument.

### Counterexample: this should not be flagged

Same-looking code that is a deliberate per-subclass hook, or shape-alike boilerplate with different meaning:

```python
class GaussianJobRunner(JobRunner):
    def _get_command(self, job):
        return f"{self._get_executable()} {self.job_inputfile}"

class ORCAJobRunner(JobRunner):
    def _get_command(self, job):
        return f"{self._get_executable()} {self.job_inputfile}"
```

Each overrides the abstract hook; ask for a parent default only if more runners repeat it, and keep it out of an unrelated PR.


## A command with its own label and index handling

Source: [User feedback: shared framework across programs](review-evidence.md#user-feedback-shared-framework-across-programs).

### Situation

A PR adds a command that declares its own `-i` and `-l` and assembles its label by hand:

```python
@click.option("-i", "--index", type=str, default="-1")
@click.option("-l", "--label", type=str, default=None)
def sterimol(filename, axis, ..., index, label, output):
    ...
    stem = os.path.splitext(os.path.basename(filename))[0]
    label = label or clean_label(f"{stem}_{atom1}_{atom2}_i{index}")
```

### Expected behaviour

Report a consistency finding. The command offers no `-a`, `-i` accepts only one structure, and its labels end in `_i3` where every other program writes `_idx3` after the name. Ask for the shared pieces:

```python
@click_file_label_and_index_options          # -l, -a, -i
...
job_label = JobLabel.from_cli(
    label=label,
    append_label=append_label,
    source=JobLabel.source_name(filename),
    index=JobLabel.selected_index(indices),
).qualified(f"{atom1}_{atom2}")              # chain_idx3_2_4
```

and, for several `-i` structures, one job each grouped by `prepare_batch_jobs` and a `BatchJob` subclass, so `chemsmart sub` submits one array. Name the other programs that already do this.

### Counterexample: this should not be flagged

A program that cannot honour a shared option and says so, or that builds jobs itself because each structure needs different arguments, while reusing the shared pieces that fit:

```python
if filenames[0].endswith((".wfn", ".wfx")):
    raise click.UsageError(
        "-i/--index cannot select from a .wfn/.wfx wavefunction file, "
        "which holds one structure."
    )
```

```python
jobs = [SterimolJob(molecule=m, substituent_atoms=atoms_for(m), ...) for m in molecules]
rewrite_cli = prepare_batch_jobs(jobs, indices, job_token=ctx.info_name, options_follow_token=True)
```

Sterimol's atom selection depends on each structure, so `build_jobs` (one set of arguments for all jobs) does not fit; reusing `prepare_batch_jobs` and the label builder is enough.

## A parallel mechanism beside the framework

Source: [User feedback: shared framework across programs](review-evidence.md#user-feedback-shared-framework-across-programs).

### Situation

To replay each array task's label, a PR adds a hidden option that bypasses the label builder:

```python
@click.option("--exact-label", hidden=True, default=None)
...
if exact_label is not None:
    return cls(base=exact_label)        # inside JobLabel.from_cli
```

and the array rewriter drops the user's `-l`/`-a` and writes `--exact-label <finished label>` into every task. PR #711 did the same with `--batch-label`.

### Expected behaviour

Ask whether the existing options can reproduce the value: "can we just use `job.label` / the user's `-l` and `-a`?" Here they can. A task keeps the user's `-l`/`-a` and selects `-i <N>`, and `JobLabel.from_cli` gives `<name>_idx<N>_...` exactly as the parent did. Recommend deleting the hidden option and the label rewriting; every program then gets correct task labels from one builder, and a new label option needs no replay rule.

### Counterexample: this should not be flagged

A value that the command-line options cannot reproduce, carried explicitly:

```python
# pKa batch from a table: each row's label comes from the table, not from -l/-a.
entry = {"molecule_index": 2, "label": "acid2"}
```

Replaying `--label acid2` for such entries is the existing, documented path; ask only that it not be applied to labels the builder can derive.

## A helper kept in the module that first needed it

Source: [User feedback: reusable helpers and hard-coded values](review-evidence.md#user-feedback-reusable-helpers-and-hard-coded-values).

### Situation

A PR adds a text helper to a CLI module because `chemsmart update server` is its first caller:

```python
# chemsmart/cli/update.py
def add_extra_commands(text, commands):
    """Write commands once after the marker, removing stale CHEMSMART exports."""
```

Meanwhile `chemsmart/utils/io.py:update_shell_config` writes the same export lines into `~/.bashrc` with its own logic, and `cli/update.py` imports `Config` inside functions to read the conda folder and export lines while `cli/config.py` imports `cli/update.py` the same way.

### Expected behaviour

Name the other files expected to need the helper (the shell rc and PowerShell profile writers) and recommend a small module under `chemsmart/utils/` that both import; keep in `cli/update.py` only the call. Point out the two-way function-level imports and propose moving the environment detection they reach for (package path, conda folder, export lines) to a neutral module, with `Config` keeping thin properties. Check whether the other copy carries a bug the new helper fixed: here the shell rc file kept exports for an old checkout because it only checked for its marker.

### Counterexample: this should not be flagged

A function that only formats one command's output for the terminal:

```python
def run_server_update(updater, command):
    reports = updater.update()
    for report in reports:
        click.echo(f"{report.path.name} (template {report.template}.yaml):")
```

No other layer needs to print these lines; keeping it beside its command is right. (Whether the report should format itself is a separate, minor OOP question.)

## Hard-coded paths in code and tests

Source: [User feedback: reusable helpers and hard-coded values](review-evidence.md#user-feedback-reusable-helpers-and-hard-coded-values).

### Situation

```python
# chemsmart/cli/config.py
@property
def chemsmart_dest(self):
    return Path.home() / ".chemsmart"          # ignores CHEMSMART_CONFIG_DIR

# chemsmart/cli/update.py, chemsmart/cli/config.py, chemsmart/settings/settings.py
resources.files("chemsmart.settings") / "templates" / ".chemsmart"   # three more copies
```

and a test whose server file was replaced:

```python
assert "conda activate ~/anaconda3/envs/chemsmart" in submit_script.read_text()
```

### Expected behaviour

Report `chemsmart_dest` as correctness: with `CHEMSMART_CONFIG_DIR` set, `chemsmart config` writes to `~/.chemsmart` while `chemsmart update` reads the variable's folder. Propose `CHEMSMARTUserSettings.resolve_config_dir()`, and check the tests' isolation before the change: tests that patch `Path.home` still reach the real home through `os.path.expanduser`. Recommend one definition of the packaged template folder that the other modules import. Ask the test to read the expected line from the server YAML it used, so it checks that the file's `CONDA_ENV` reaches the script rather than one machine's path.

### Counterexample: this should not be flagged

A placeholder that code replaces and a test verifies:

```yaml
# chemsmart/settings/templates/.chemsmart/server/SLURM.yaml
CONDA_ENV: |
    source ~/miniconda3/etc/profile.d/conda.sh
```

```python
assert "~/miniconda3" not in configured_text
assert "/home/user/miniconda3/etc/profile.d/conda.sh" in configured_text
```

Nor paths built on `tmp_path` in tests, which are the isolation the rule asks for.

## A convention sweep reaching generated history

Source: [User feedback: generated files and history records](review-evidence.md#user-feedback-generated-files-and-history-records).

### Situation

A request to replace `Chemsmart` with `CHEMSMART` across the repository, and this search result:

```text
tests/test_structures.py:5767:class TestReadChemsmartDbfileDispatch:
CHANGELOG.md:93:- Chemsmart config. [Xinglong Zhang]
.agents/skills/xinglong-zhang-code-reviewer/references/review-evidence.md:65:... "Please do not use `ChemSmart`, use `CHEMSMART` instead!".
```

### Expected behaviour

Rename the test class to `TestReadCHEMSMARTDbfileDispatch`. Leave `CHANGELOG.md` alone: gitchangelog generated it from commit messages, so it records what the commits said. Leave the quoted feedback alone too, since it is evidence. Report both as left unchanged, with the reason.

### Counterexample: this should still be flagged

The same spelling in hand-written text that a PR adds:

```rst
Run Chemsmart with the ``-p`` option to select a project.
```

This is documentation, not a generated file or a record, so the spelling rule applies: "Run CHEMSMART with ...".

## A generic private helper used outside its module

Source: [User feedback: public helpers, shared mixins and naming](review-evidence.md#user-feedback-public-helpers-shared-mixins-and-naming).

### Situation

```python
# chemsmart/jobs/runner.py
def _positive_int_or_none(value): ...

# chemsmart/jobs/orca/runner.py
from chemsmart.jobs.runner import JobRunner, _positive_int_or_none

# chemsmart/jobs/pyscf/settings.py, used only in this file
def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)
```

### Expected behaviour

Recommend making both public in `chemsmart/utils/utils.py`: the first is already shared, and the second is generic, so one caller is no reason to keep it private. First check for an existing equivalent and say what was found: `is_float` parses strings, so it does not replace `is_int`. Point out inline copies of the same check. Report this as an OOP/API recommendation, not a defect.

### Counterexample: this should not be flagged

```python
# chemsmart/utils/io.py, used only by reposition_rings_and_metal
def _rotation_matrix_between_vectors(...): ...

# chemsmart/analysis/soap.py accepts NumPy integers on purpose
if isinstance(raw, bool) or not isinstance(raw, (int, np.integer)):
```

The first is an internal step of one public function. The second accepts more than `is_int`, so replacing it would reject valid NumPy indices.

## The same conversion in several output parsers

Source: [User feedback: public helpers, shared mixins and naming](review-evidence.md#user-feedback-public-helpers-shared-mixins-and-naming).

### Situation

`Gaussian16Output` and `ORCAOutput` each define this property, and `XTBMainOut` has it without the intermediate variable:

```python
@cached_property
def electronic_entropy(self):
    if self.electronic_entropy_no_temperature_in_SI is not None:
        electronic_entropy_hartree = (
            self.electronic_entropy_no_temperature_in_SI * joule_per_mol_to_hartree
        )
        return electronic_entropy_hartree
    return None
```

### Expected behaviour

Ask for one `ThermochemistryMixin` that converts the values, with each parser supplying `electronic_entropy_in_si_units` and its siblings from its own format. List every program on the step (Gaussian, ORCA, xTB, PySCF), not only the two whose code is identical. Ask for the required properties to be listed in the mixin's docstring, and for values on committed outputs to be compared before and after.

### Counterexample: this should not be flagged

ORCA reads `entropy_times_temperature` from its output and so overrides the mixin's product; that is a deliberate difference. CREST's `entropy_ensemble` is a conformational entropy of an ensemble, not the entropy of one structure, so it does not belong in the mixin.

## Acronyms and unit symbols in names

Source: [User feedback: public helpers, shared mixins and naming](review-evidence.md#user-feedback-public-helpers-shared-mixins-and-naming).

### Situation

A PR adds a method and a local variable:

```python
def _thermo_in_SI_units(self, attribute): ...

moi_in_SI_units = [...]
```

### Expected behaviour

As a style preference, suggest `_thermo_in_si_units` and `moi_in_si_units`, with "SI units" kept in the docstring and the exact unit stated where it matters (J/mol/K). If a public name is renamed, check callers, tests, docstrings and Read the Docs for the old one.

### Counterexample: this should not be flagged

```python
class GaussianIRCJob(GaussianJob): ...

def temperature_in_K(self): ...
def rotational_constants_in_MHz(self): ...
```

Class names keep uppercase acronyms, and the case of a unit symbol carries meaning (`mHz` is not `MHz`). Do not ask an unrelated PR to rename existing public properties.

## A test fake that does not follow the real contract

Source: [User feedback: public helpers, shared mixins and naming](review-evidence.md#user-feedback-public-helpers-shared-mixins-and-naming).

### Situation

The code quotes arguments only for launchers in `SHELL_LAUNCHERS`, but the fake `subprocess.run` unquotes them always:

```python
output = shlex.split(raw_output)[0]     # C:\Users\x\task1 -> C:Usersxtask1
```

### Expected behaviour

Report it as a correctness finding in the test support: on Windows the fake writes to the wrong path and every task appears to fail, and on any platform it would hide code that quoted for `srun` by mistake. Ask for the fake to unquote under the same condition as the code, importing the same constant.

### Counterexample: this should not be flagged

```python
if os.path.basename(prefix[0]) in SHELL_LAUNCHERS:
    output = shlex.split(output)[0]
```

The fake undoes exactly what the code did for a remote shell.

## Functions that share hidden state

Source: [User feedback: encapsulation, output checks and error messages](review-evidence.md#user-feedback-encapsulation-output-checks-and-error-messages).

### Situation

```python
def _read_windows_env_parts(winreg_mod, key, name): ...
def _find_stale_windows_entries(...): ...

def update_windows_env(...):
    with winreg.OpenKey(...) as key:
        path_parts = _read_windows_env_parts(winreg, key, "PATH")
        pypath_parts = _read_windows_env_parts(winreg, key, "PYTHONPATH")
```

### Expected behaviour

Recommend a class that holds the open key (`WindowsEnv`), name the shared state as the reason, and place it in the module that already covers the subject (`utils/environment.py`) rather than a new file.

### Counterexample: this should not be flagged

`update_powershell_profiles(profiles, env_vars)` loops once over text files and has no helpers that pass state around. A class would only store the two arguments. Say that it is fine as it is.

## A parser that joins repeated sections

Source: [User feedback: encapsulation, output checks and error messages](review-evidence.md#user-feedback-encapsulation-output-checks-and-error-messages).

### Situation

```python
for line in self.contents:
    if line.startswith("Frequencies --"):
        frequencies.extend(map(float, line.split()[2:]))
```

An `opt=(ts,calcall) freq` output prints the analysis twice, so 42 atoms give 240 frequencies instead of 120.

### Expected behaviour

Report a correctness finding with the consequence: a valid transition state is rejected for two imaginary frequencies, and a minimum gets twice its zero-point energy without an error. Ask for the last section to be used for everything read from it, the same check in the other parsers, and a test on a real output with two sections.

### Counterexample: this should not be flagged

Energies or structures collected from every step of an optimization are meant to be a list, and xTB and PySCF keep one analysis per calculation.

## Accepting a wrong number of frequencies

Source: [User feedback: encapsulation, output checks and error messages](review-evidence.md#user-feedback-encapsulation-output-checks-and-error-messages).

### Situation

```python
if self.molecule.is_linear or self.molecule.is_quasi_linear:
    numbers = {3 * num_atoms - 6, 3 * num_atoms - 5}
```

### Expected behaviour

Report it: a linear molecule with one frequency missing passes. Linear molecules need exactly 3N-5. Only quasi-linear ones may have either number, and a slightly bent structure counts as quasi-linear, not linear.

### Counterexample: this should not be flagged

```python
if self.molecule.is_linear:
    numbers = {3 * num_atoms - 5}
elif self.molecule.is_quasi_linear:
    numbers = {3 * num_atoms - 6, 3 * num_atoms - 5}
```

`KOH_linear_off_axis.out` is bent very slightly, so its 3N-6 frequencies are correct.

## A traceback for a bad input file

Source: [User feedback: encapsulation, output checks and error messages](review-evidence.md#user-feedback-encapsulation-output-checks-and-error-messages).

### Situation

```python
try:
    thermochemistry = BoltzmannAverageThermochemistry(files=self.files, ...)
except Exception as e:
    logger.error(f"Error processing {self.filename}: {e}")   # always the first file
    raise
```

Averaging 20 conformers stops at the first bad one with a long traceback, and the log names a good file.

### Expected behaviour

Ask for every file to be checked first and one error that lists each unusable file with its reason, shown by the CLI as `click.ClickException`. Do not propose averaging the remaining files: that changes every weight.

### Counterexample: this should not be flagged

`thermochemistry` on several files logs an error for a bad file and continues, because each result stands alone. An unexpected exception should keep its traceback.

## Results written only to the log

Source: [User feedback: encapsulation, output checks and error messages](review-evidence.md#user-feedback-encapsulation-output-checks-and-error-messages).

### Situation

```python
logger.info(f"Exported to {os.path.basename(output)}.")
```

This line is the command's only confirmation.

### Expected behaviour

Report that `chemsmart --no-verbose` hides it, and ask for `click.echo`.

### Counterexample: this should not be flagged

`logger.info("Created thermochemistry job for file: ...")` describes progress and may be hidden.

## Tested but unused code

Source: [User feedback: encapsulation, output checks and error messages](review-evidence.md#user-feedback-encapsulation-output-checks-and-error-messages).

### Situation

A public mixin method has nine passing tests and full coverage. No command, parser, document or other branch calls it, and newer code answers the same question with a different threshold.

### Expected behaviour

Recommend removing the method and its tests, state where you searched, check that the replacement's tests cover the same cases, and mention any difference in behaviour and that outside scripts may call it.

### Counterexample: this should not be flagged

A documented Python-API feature that commands do not use, such as the `rotational_mode` argument of `Thermochemistry`, or an attribute looked up by name at run time.
