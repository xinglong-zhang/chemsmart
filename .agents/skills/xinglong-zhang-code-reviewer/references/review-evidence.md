# Review evidence

Sample retrieved on 16 October 2026 from 12 CHEMSMART PR discussions: #391, #475, #524, #563, #677, #679, #681, #687, #697, #699, #700, and #703. This is a selected historical sample, not an exhaustive analysis of all reviews. The excerpts below are authored by `xinglong-zhang`; bot reports and contributor replies are not evidence of his preferences. PR #700 contained approval but no substantive standards; #679 also requested ignoring editor-local configuration. Read the current thread and code before applying an example literally. The [extended historical sample](#extended-historical-sample) widens this to all 116 PRs with inline review comments by `xinglong-zhang` as of 7 November 2026.

## Contents

- [Interpretation safeguards](#interpretation-safeguards)
- [User clarification: class layout](#user-clarification-class-layout)
- [User feedback: dynamic getattr lookups](#user-feedback-dynamic-getattr-lookups)
- [User feedback: test data and test support layout](#user-feedback-test-data-and-test-support-layout)
- [User feedback: program name spelling](#user-feedback-program-name-spelling)
- [User feedback: cached_property and property](#user-feedback-cached_property-and-property)
- [User feedback: external level of theory, PR #732](#user-feedback-external-level-of-theory-pr-732)
- [Extended historical sample](#extended-historical-sample)
- [Technical review of the guidance](#technical-review-of-the-guidance)
- [User feedback: duplicate and redefinition checks](#user-feedback-duplicate-and-redefinition-checks)
- [User feedback: shared framework across programs](#user-feedback-shared-framework-across-programs)
- [User feedback: reusable helpers and hard-coded values](#user-feedback-reusable-helpers-and-hard-coded-values)
- [User feedback: generated files and history records](#user-feedback-generated-files-and-history-records)
- [User feedback: public helpers, shared mixins and naming](#user-feedback-public-helpers-shared-mixins-and-naming)
- [User feedback: encapsulation, output checks and error messages](#user-feedback-encapsulation-output-checks-and-error-messages)
- [PR #391](#pr-391)
- [PR #475](#pr-475)
- [PR #524](#pr-524)
- [PR #563](#pr-563)
- [PR #677](#pr-677)
- [PR #681](#pr-681)
- [PR #687](#pr-687)
- [PR #697](#pr-697)
- [PR #699](#pr-699)
- [PR #703](#pr-703)

## Interpretation safeguards

- Give later corrections precedence. In #563, Xinglong withdrew a proposal to move CDXML object operations to utilities after recognising their use of `self` (r3529267520).
- In the same PR he explicitly corrected an earlier objection to class methods returning multiple objects (r3536478367). Python does not constrain classmethod return types. Preserve the valid concern about incomplete output objects constructed from settings, not the withdrawn blanket return-type restriction.
- Public APIs are a recurring preference, not a requirement to expose every internal hook. Inspect callers and the supported interface.
- "Class method" in review comments often means "a method of this class", not `@classmethod`; see [Technical review of the guidance](#technical-review-of-the-guidance).
- General safety checks, prioritisation, and output format in SKILL.md are operational synthesis. They are not verbatim user rules. Historical names/defaults require current verification.

## User clarification: class layout

In the conversation on 17 October 2026 (Asia/Singapore), the user asked whether the private static helpers preceding `GaussianMECPJob.__init__` should be moved below it. Apply constructor-first ordering as the requested readability preference. The suggested broader ordering of factories, properties, public operations, and private helpers is review guidance, not a Python language rule. Keep legitimate static methods; do not infer that object-oriented design requires instance methods for every pure calculation.

## User feedback: dynamic getattr lookups

- **Date and source:** conversation on 2 November 2026 during the review of the `npz` branch (head `5bf40ee7`), about `NPZAssembler` in `chemsmart/database/assemble.py`.
- **Classification:** context-dependent exception to the `getattr` rule. It does not withdraw the PR #687 preference for constructor-created attributes.
- **User statements:** the user asked "can the getattr() method in assemble.py be replaced?", "how good is option 2?", and "is it better to keep getattr() in this case?". After the assistant answered that it should be kept while `Molecule` retains individual attributes, the user said "learn this".
- **Inferred principle:** the wording of the rule is the assistant's synthesis, authorised for incorporation by "learn this"; the user did not state it. A defaultless `getattr` with a runtime field name does not hide a missing invariant, because the attribute is constructor-defined and a missing one still raises.
- **Rationale:** the alternatives were a hand-written `Molecule.dataset_values` dictionary, which adds another field list and risks silent omission through `.get`, or per-dataset attribute access, which restores the branching the schema removed.
- **Scope:** this does not settle whether dataset values should remain separate `Molecule` attributes. That API question stayed open.

## User feedback: test data and test support layout

- **Date and source:** conversation on 3 November 2026, while improving test coverage for PR #722 and fixing job factories in PR #723.
- **Classification:** a general review principle for test data, and a repository-specific convention for test layout. The layout rule replaces the location in the PR #475 comment "pytest fixtures should be in conftest.py", because `tests/conftest.py` now registers fixtures defined in `tests/fixtures/`; the point of that comment, keeping fixtures out of test files, stands.
- **User statements:**
  - On PySCF coverage: "please use real pyscf inputs and outputs for testing where appropriate".
  - On `tests/test_job_factories.py`: "fix test_job_factories.py by moving fixtures to where they belong, and not in the test file itself".
  - On a helper used by that one file: "_assert_runner_was_configured() should be moved to helpers.py as well?". The assistant answered yes and moved it, and the user then said "learn this (how to write good tests) and update skills".
- **Inferred principle:** the wording of the rules is the assistant's synthesis, authorised for incorporation by "learn this". The user did not list which data cannot be real; the corrupt-file, network and hardware examples come from what the assistant kept synthetic in that work. Applying the helper rule only to new or changed tests is also the assistant's limit, since 9 test files on `main` keep private helpers.
- **Rationale:** real PySCF runs and outputs test what the code actually consumes, and small calculations ran in about a second in total. `tests/conftest.py` and `tests/helpers.py` already state the layout.
- **Scope:** "where appropriate" is part of the user's statement, so this is a preference with judgement, not a ban on synthetic data.

## User feedback: program name spelling

- **Date and source:** conversation on 3 November 2026, after PySCF documentation for PR #722 used bare `chemsmart` as the program name in prose.
- **Classification:** repository-specific convention. It tightens the earlier rule and the PR #677 comment "Please do not use `ChemSmart`, use `CHEMSMART` instead!".
- **User statement:** "use "CHEMSMART" for program name and "chemsmart" for command call and nothing else. Update the docs and add this to reviewer skill".
- **Inferred principle:** keeping exact spelling for imports, file paths, URLs, and the conda environment is the assistant's reading, because renaming them would break them. The user did not list these. Reporting this as a consistency finding follows the existing separation of style from correctness.
- **Scope:** prose in docs, docstrings, comments, and messages. Auto-generated API pages keep module names as they are.

## User feedback: cached_property and property

- **Date and source:** conversation on 5 November 2026 while working on the `sterimol` branch for PR #729 (head `dff1d18be` plus uncommitted edits).
- **Classification:** a general review principle, refining the earlier instruction to consider cost and invalidation. The test-support addition is a repository-specific convention that extends the entry above.
- **User statements:**
  - In commit `dff1d18be`, "use property instead of cached_property", the user changed `twod_descriptors` and `threed_descriptors` to `@property`.
  - "check that all @cached_property is correct, where the property will not change and update to @property decorator where more appropriate".
  - "Please move _rdkit_embed_and_optimize to tests/helpers.py and import it here", and that `signed_volume` should move "to shared support or inline its determinant expressions".
  - The user asked for this skill to learn from "the guide for using @cache_property vs @property" in a ChatGPT conversation, "and your understand/your review and edits in this task".
- **Source limitation:** the ChatGPT link returned only a login page, so the guide was not read and nothing here comes from it. Compare this entry with the guide if its text becomes available.
- **Inferred principle:** the rule's wording, the tracing checklist, the separation of correctness findings from recommendations, and the advice on cost and invalidation are the assistant's synthesis from this work. The user supplied the criterion that a cached value must not change.
- **Findings behind the rule:**
  - All 16 `@cached_property` members of `Molecule` read `positions`, `symbols`, or `charge`, which can change after construction. Ten of them were tested and returned stale values after `mol.positions` was assigned, and `structure_id` was stale after `mol.charge` was assigned.
  - `Molecule.vibrationally_displaced` copies the molecule and assigns new positions, so frames could inherit the source geometry's cached values.
  - Uncached calls measured about 2 ms or less on a 33-atom molecule, but `distance_matrix` was read inside two pairwise loops, so it had to be computed once before each loop.
  - A static scan of other `chemsmart` classes found no cached property reading an attribute its own class reassigns after `__init__`. The scan does not detect assignments made by outside callers.
- **Scope:** this does not ban `@cached_property`. The conversion was applied to `Molecule` only, and parser and settings classes were left unchanged.

## User feedback: external level of theory, PR #732

- **Date and source:** conversation on 6–7 November 2026 while building and reviewing PR #732 (Gaussian and ORCA jobs on an external level of theory: ML potentials, xTB, ASE calculators), branch `external`, reviewed at head `725ba87ec`.
- **Classification:** mostly repository-specific conventions plus general principles; the naming item corrects how consistently the existing rule was applied, not the rule itself.
- **User statements:**
  - After the assistant's code used "Chemsmart's" and lowercase "chemsmart" in prose: "I notice that you have also used Chemsmart or ChemSmart which should not be used - only CHEMSMART should be used for program name and chemsmart for command calls".
  - "there are constants of conversions, these should be placed in appropriate places such as utils.constants.py, also those regex patterns should be in utils.repatterns.py, if anything is reusable, they should be reused and not defined one more time".
  - On extensibility: "are the design of codes plug-and-play and that can be easily extended in future to incorporate other software?" The user then asked for the backend registry and host protocol base the assistant proposed.
  - On package layout: "will it be useful to place external.py as inside external/external.py ... so that the external is considered the same level of gaussian/orca/xtb". This was left as a question, not a decision.
  - On a parser for External energies written from a guessed format: "let's undo the reading of external energy for now, while i prepare the real Gaussian .log ... and an ORCA .out".
  - On putting backend output into the per-job log: "the external output files and their contents should not be added to the CHEMSMART log file, perhaps these can be included in timestamped folders, each containing the outputs of the external calculation steps".
  - On a runner static method `_copy_to_job_folder(path, job)`: "should this ... be public? Since i imagine this will be useful for an instantiated object job.copy_to_job_folder()", then "is it the same: job.copy_to_job_folder() and job.backup_file()? If so then job.copy_to_job_folder() should not be introduced isn't it? Why did you implemented it as jobrunner._copy_to_job_folder() previously?", then "There is also Job.backup() ... can this be used ...? if not, what about creating the Job.backup_folder() method?" The assistant answered that `backup_file` already handles folders, so no new method was added, and the user approved extending `backup()` to the new outputs.
  - On a review finding that `external ... opt qmmm` dropped the backend: "is this ... possible?", then "implement option 1 but also include a comment for WIP to support option 3 later" (reject now, support QM/MM with an external layer later).
  - On reruns appending to an old log: "start each run's log fresh by setting the old one aside".
  - "add these code designs and reviews into xinglong-zhang-code-reviewer SKILL.md ... learn the skills in this session too".
- **Inferred principles:** the rule wording is the assistant's synthesis, authorised by the request above. In particular: search by behaviour and compare semantics before adding methods; place a method on the data owner, not the caller; one extension point and source of truth for growing features; check the whole subtree of reused Click commands; parser patterns only from real output; separate concise logs from bulky outputs; keep reruns separate via `bk.<timestamp>/`; and `isinstance` rather than truthiness at generic boundaries (found when test mocks made `getattr(..., "external", None)` truthy).
- **Assistant errors behind these rules:** it dismissed `Job.backup_file` as "private" without reading it, placed the copy helper on the runner because the runner called it, and its first review noted the CHEMSMART rule only after the user did.
- **Scope:** package layout (`external/` as a peer of `gaussian/`) stays an open preference. The registry and protocol design is accepted for PR #732, not a mandate to add registries to small fixed sets.

## Extended historical sample

Retrieved on 7 November 2026: all 943 inline review comments by `xinglong-zhang` across 116 PRs (#152 to #733). The 559 substantive comments outside the original 12-PR sample were read; selected themes and representative sources follow. Many other comments ask Copilot to apply a suggestion and carry no standard.

- **Keep correct existing tests and data.** "these tests are already correct, do not remove them" ([#153](https://github.com/xinglong-zhang/chemsmart/pull/153#discussion_r2009785241)); "Why is this QMMM output file removed? We should keep these for testing purposes." ([#153](https://github.com/xinglong-zhang/chemsmart/pull/153#discussion_r2010338095)); "why is this removed? we can keep to show that our method for calculation is consistent with ase" ([#156](https://github.com/xinglong-zhang/chemsmart/pull/156#discussion_r2043468742)); "the original tests were right. Please fix accordingly." ([#598](https://github.com/xinglong-zhang/chemsmart/pull/598#discussion_r3528158407)).
- **Preserve existing workflows.** "as before, do not destroyed original function" ([#390](https://github.com/xinglong-zhang/chemsmart/pull/390#discussion_r2739816436)); "please test `chemsmart sub gaussian crest` functionalities thoroughly" ([#390](https://github.com/xinglong-zhang/chemsmart/pull/390#discussion_r2739812588)); "does this refactor still allow running in serial" ([#644](https://github.com/xinglong-zhang/chemsmart/pull/644#discussion_r3680693300)).
- **Check against independent software.** "A test on real molecule shows that the dihedral is not right" and "use gview to visualise and test accordingly" ([#674](https://github.com/xinglong-zhang/chemsmart/pull/674#discussion_r3920785264), [#674](https://github.com/xinglong-zhang/chemsmart/pull/674#discussion_r3920818046)); "Did you check if this is the same value as that in pymol align?" ([#229](https://github.com/xinglong-zhang/chemsmart/pull/229#discussion_r2276900534)); GoodVibes comparison ([#214](https://github.com/xinglong-zhang/chemsmart/pull/214#discussion_r2209172874)).
- **Detect programs from content.** "'SCF Done:' is too generic ... we want to check for the name of the programme" ([#326](https://github.com/xinglong-zhang/chemsmart/pull/326#discussion_r2464676938)); replace extension checks ([#326](https://github.com/xinglong-zhang/chemsmart/pull/326#discussion_r2464680164)).
- **Naming.** "For properties, use nouns instead of get_etc methods" ([#165](https://github.com/xinglong-zhang/chemsmart/pull/165#discussion_r2038727422)); verbs for methods ([#326](https://github.com/xinglong-zhang/chemsmart/pull/326#discussion_r2521181298)); `constrained_coordinates` ([#332](https://github.com/xinglong-zhang/chemsmart/pull/332#discussion_r2542463310)); `jobtype` not `job_type` ([#454](https://github.com/xinglong-zhang/chemsmart/pull/454#discussion_r2727671642)); `ALL_CAPS` class constants ([#454](https://github.com/xinglong-zhang/chemsmart/pull/454#discussion_r2727709251)); PascalCase ([#684](https://github.com/xinglong-zhang/chemsmart/pull/684#discussion_r3923434976)); `energy_in_eV` ([#380](https://github.com/xinglong-zhang/chemsmart/pull/380#discussion_r2576964614)); units as comments ([#544](https://github.com/xinglong-zhang/chemsmart/pull/544#discussion_r3165842935)).
- **CLI conventions.** Single-letter flags ([#310](https://github.com/xinglong-zhang/chemsmart/pull/310#discussion_r2357257618)); `click.Choice` ([#203](https://github.com/xinglong-zhang/chemsmart/pull/203#discussion_r2214852352)); defaults in help ([#580](https://github.com/xinglong-zhang/chemsmart/pull/580#discussion_r3369423328)); unset options fall back to the program default ([#646](https://github.com/xinglong-zhang/chemsmart/pull/646#discussion_r3739730822)); "Why ignore unknown options?" ([#321](https://github.com/xinglong-zhang/chemsmart/pull/321#discussion_r2454236313)); consistent list formats ([#667](https://github.com/xinglong-zhang/chemsmart/pull/667#discussion_r3782265248)); CLI options modifying project settings ([#453](https://github.com/xinglong-zhang/chemsmart/pull/453#discussion_r2744838274)).
- **User data and results.** "we should not delete user input .xyz" ([#228](https://github.com/xinglong-zhang/chemsmart/pull/228#discussion_r2258732001)); "should not default to overwrite" ([#390](https://github.com/xinglong-zhang/chemsmart/pull/390#discussion_r2739998844)); an unfinished optimisation's last structure "may remain unoptimised" ([#588](https://github.com/xinglong-zhang/chemsmart/pull/588#discussion_r3621922579)); no setting energies on output objects ([#226](https://github.com/xinglong-zhang/chemsmart/pull/226#discussion_r2278063541)).
- **Logging.** `print()` to `logger.debug()` ([#203](https://github.com/xinglong-zhang/chemsmart/pull/203#discussion_r2214856608)); warn when a file is not overwritten ([#411](https://github.com/xinglong-zhang/chemsmart/pull/411#discussion_r2799078923)).
- **AI-generated content.** "AI-written ones can be very prone to errors" ([#644](https://github.com/xinglong-zhang/chemsmart/pull/644#discussion_r3680785751)); "a second, different interpretation that the AI has come up with" ([#306](https://github.com/xinglong-zhang/chemsmart/pull/306#discussion_r2347401871)); "original comment is better" ([#306](https://github.com/xinglong-zhang/chemsmart/pull/306#discussion_r2347396706)); Copilot "can make mistake" ([#326](https://github.com/xinglong-zhang/chemsmart/pull/326#discussion_r2514388167)).
- **Factories and parents.** `BatchJob.from_jobs` ([#644](https://github.com/xinglong-zhang/chemsmart/pull/644#discussion_r3680532093)); `from_filepath`/`from_folder` class methods ([#588](https://github.com/xinglong-zhang/chemsmart/pull/588#discussion_r3608306132)); do not modify the base runner for one subclass ([#236](https://github.com/xinglong-zhang/chemsmart/pull/236#discussion_r2276878811)); repeated runner code into `JobRunner` ([#309](https://github.com/xinglong-zhang/chemsmart/pull/309#discussion_r2363335831)).
- **Dependencies.** "Can it be imported instead of copied over here?" ([#156](https://github.com/xinglong-zhang/chemsmart/pull/156#discussion_r2043462149)).
- **Scientific conversions and edge cases.** Multiplicity versus `--uhf` ([#646](https://github.com/xinglong-zhang/chemsmart/pull/646#discussion_r3749658381)); monoatomic species ([#214](https://github.com/xinglong-zhang/chemsmart/pull/214#discussion_r2209149324)).
- **Attributes from the constructor.** "instead of using getattr(), we can add an attribute scratch_parent_folder to base class Job" ([#702](https://github.com/xinglong-zhang/chemsmart/pull/702#discussion_r4296425125)); "i do not personally like this setattr() method" ([#454](https://github.com/xinglong-zhang/chemsmart/pull/454#discussion_r2727770801)).
- **CHEMSMART naming, repeated.** "Please use CHEMSMART throughout and not ChemSmart!" ([#612](https://github.com/xinglong-zhang/chemsmart/pull/612#discussion_r3563653821)); "Use `CHEMSMART` for program name and `chemsmart` for command call, only." ([#733](https://github.com/xinglong-zhang/chemsmart/pull/733#discussion_r4493088570)).
- **Documentation.** Check documented commands were run ([#476](https://github.com/xinglong-zhang/chemsmart/pull/476#discussion_r2903024744)).

## Technical review of the guidance

- **Date and source:** conversation on 7 November 2026. The user asked: "now, improve code skills by correcting any mistakes that i might have - adopt software engineering principles and check for technical correctedness in my reviewer skills".
- **Classification:** corrections and refinements of earlier guidance, authorised by that request. Each was checked against current code before the skill changed. Repeated explicit preferences that are design choices rather than errors (regex in `repattern.py`, test layout, single-letter flags) were kept.
- **Corrections:**
  - **`**kwargs` catch-alls.** Earlier advice to let unused options or arguments be "captured as **kwargs and ignored silently" ([#411](https://github.com/xinglong-zhang/chemsmart/pull/411#discussion_r2799007929)) or "captured by **kwargs automatically" ([#309](https://github.com/xinglong-zhang/chemsmart/pull/309#discussion_r2361766799)) conflicts with the later, correct concern "Why ignore unknown options? Would be dangerous ..." ([#321](https://github.com/xinglong-zhang/chemsmart/pull/321#discussion_r2454236313)). Verified: `GaussianJobRunner(server=Server.from_yaml("tests/data/YAMLTests/server.yaml"), scratch=False, fake=True, delte_scratch=True)` runs without error and leaves `delete_scratch=False`. The skill now flags new catch-alls without demanding migration of existing ones.
  - **Net spin versus unpaired electrons.** "should be defined as `self.multiplicity - 1` ... this also applies regardless of spin multiplicity" ([#380](https://github.com/xinglong-zhang/chemsmart/pull/380#discussion_r2576972388)) holds for high-spin states. `multiplicity - 1` is 2S = N_alpha - N_beta; a broken-symmetry open-shell singlet, which CHEMSMART produces with `stable=opt` link jobs ([#248](https://github.com/xinglong-zhang/chemsmart/pull/248#discussion_r2312297847)), has multiplicity 1 and two radical electrons. Verified on `tests/data/GaussianTests/outputs/link/oxygen_openshell_singlet_sp_link.log` (singlet O2 after `stable=opt`): the final `<S**2>` is 1.005, yet `num_unpaired_electrons` (`chemsmart/utils/mixins.py`) returns 0 and `somo_energies` returns `None`. The parsed occupied alpha and beta eigenvalues are identical there, so `<S**2>`, not orbital differences, is the indicator to check. This is a naming and documentation issue in existing code, not a demonstrated bug in a specific result; the skill asks reviewers to make the quantity explicit.
  - **"Class method" wording.** "this can be a class method of Gaussian16Output object ... using self.natoms" ([#702](https://github.com/xinglong-zhang/chemsmart/pull/702#discussion_r4296363066)) and "can be a class method for molecule object, where the molecule argument here will just be self" ([#488](https://github.com/xinglong-zhang/chemsmart/pull/488#discussion_r2903101386)) describe instance methods. Taken literally, they would produce `@classmethod`s that cannot read `self`.
  - **Mutually exclusive options.** "separte `--forward` and `--reverse` as two click options ... `--forward/--no-forward` and ... `--reverse/--no-reverse`" ([#310](https://github.com/xinglong-zhang/chemsmart/pull/310#discussion_r2366226984)) allows contradictory combinations. The code settled on one `--direction` choice (`chemsmart/cli/gaussian/gaussian.py`, `chemsmart/cli/orca/irc.py`), which the skill now recommends.
  - **Structure identity.** The suggestion to "hash something that uniquely defines the molecule (e.g., energy + forces (if any) + 3D coordinates)" ([#454](https://github.com/xinglong-zhang/chemsmart/pull/454#discussion_r2727736692)) would make identity depend on the method and on exact floats. The implemented `Molecule.structure_id` hashes canonical geometry, charge and multiplicity, which is better; its docstring notes that canonicalisation is not strictly guaranteed.
  - **Attribute checks at generic boundaries.** The assistant's rule from PR #732 to use `isinstance` at boundaries is now secondary to declaring the attribute (default `None`) on a common base class, which removes the introspection; the review evidence from [#702](https://github.com/xinglong-zhang/chemsmart/pull/702#discussion_r4296425125) prefers that approach.
- **Refinements:** tolerances when comparing unit-converted values from different CODATA sources; reading files lazily for program detection ([#326](https://github.com/xinglong-zhang/chemsmart/pull/326#discussion_r2514384453)); tests for new regex patterns, including lines that must not match ([#310](https://github.com/xinglong-zhang/chemsmart/pull/310)).

## User feedback: duplicate and redefinition checks

- **Date and source:** conversation on 7 November 2026.
- **User statements:** "improve the skills so that it also checks for duplicate or re-definition of variables (e.g., constants, regex patterns) and class methods and functions", then, while the check was being built: "the duplicate function, is generally defined, even if it may be named differently by different contributors".
- **Classification:** a general review principle with a repository-specific tool. The second statement sets the criterion: duplicates are judged by behaviour, not by name.
- **Implementation:** `scripts/find_duplicates.py` (standard library only). It normalises functions by dropping docstrings and renaming parameters and local variables before hashing, and scores near-copies by the Jaccard similarity of 3-token windows in which every local name is one token. An extra local variable therefore does not shift every later placeholder; numbering placeholders made a near-copy score 0.59 instead of 0.79 during development. Numeric constants are also compared with `ase.units` values when `ase` is installed.
- **Validation:**
  - A fixture repository with one positive and at least one negative per finding kind (property setters, `@overload`, local variables, `try`/`except` and `if`/`else` alternatives, small numbers, and a different routine of similar size scoring 0.10). All behaved as expected.
  - PR #732 at commit `d0a88b539` reports `BOHR_TO_ANG` and `EV_PER_HA` as near-copies of `ase.units.Bohr` and `ase.units.Ha`, the duplication the user had corrected; at head `541ca4283` it reports nothing.
  - On the whole codebase (about 4 s) it finds real duplicates, e.g. identical `*_process_pipeline` callbacks in the `crest`, `gaussian`, `mol` and `xtb` CLIs, `pka` in the Gaussian and ORCA CLIs, `sum_time_hours` in the CREST and xTB parsers, and the `_get_all_files_*` family in `chemsmart/analysis/dias.py`.
- **Limits:** the script reports candidates, not defects. The 0.75 default was chosen by reading sampled hits at 0.70 to 0.90 on this repository; it is a judgement, adjustable with `--similarity`. `--head` reads code at the reviewed revision, so line numbers match the diff even when another branch is checked out.

## User feedback: shared framework across programs

- **Date and source:** conversation from 19 to 21 December 2026 (Asia/Singapore), while reviewing and reworking PR #711 (NPZ input, author TIntt0) and preparing PR #766 (merged as `415acf098`).
- **Classification:** a general review principle (reuse the framework rather than add parallel mechanisms) with repository-specific conventions (the shared label, index, batch and option pieces). It extends the PR #687 decorator comment and the earlier sibling-path rule from Gaussian and ORCA to every program.
- **User statements, in order:**
  - On the PR #711 `--batch-label` option and prepared structure files: "why is there a need for --batch-label, can we just use job.label instead? Also the existing prepare_batch_jobs already carries filepath, can this new mechanism for reading structures from .npz file be written in the existing framework?", then "introduce CRESTBatchJob and simplify this PR, so that NPZ and XYZ uses existing prepare_batch_jobs framework".
  - On settings for unrecognised files: "in Gaussian, all files not recoginised will use default Gaussian settings while in ORCA, only recognised files have settings but others are raised with errors, is it better to make ORCA consistent with Gaussian?", then "make ORCA fall back to default settings for unrecognised geometry files".
  - On a hidden `--exact-label` option the assistant had added to replay array labels: "label building should be done in JobLabel.from_cli() so that all and any program will be able to use the label correctly and consistently. NCIPLOT label can also come from input file name with value supplied by -a appending word. In this case, it is probably not necessary to include --exact-label option, as the original --label and --append-label options can be used."
  - On NCIPLOT, after the assistant had removed `-a` from its `--help` because it was unused: "-i should work consistently for choosing molecules by index for any job, inlcuding nciplot job for selecting molecule or molecules from a supplied file containing multiple geometries/structures".
  - On the option decorators the assistant had split into one per option: "-l and -a should be wrapped as one click_label_option as both are related to label and can be used together whenever label options are needed".
  - On Sterimol, which built its own label: "yes do consistently for sterimol too", then "“-i 3 --axis 2 4” should give chain_idx3_2_4, so the convention is {filename}_{append_label}_{index} which is built from JobLabel.from_cli(), then the additional suffixes are added e.g., “--axis 2 4” adds _2_4", and "JobLabel.from_cli() if index is None, which is the default in click_options, then idxN will not be added in the final label".
  - Request to record it: "learn the skills, esp, the designs on reusing existing functions + ensuring consistency across programs so that new ones added will follow easily from existing framework".
- **Corrections of the assistant:** three. Adding `--exact-label` instead of reusing `-l`/`-a`; removing NCIPLOT's `-a` instead of supporting it; splitting `-l` and `-a` into separate decorators. Each was a local fix that left one program different from the rest.
- **Inferred principle:** the wording of the SKILL.md section is the assistant's synthesis, authorised by "learn the skills". The user stated the label convention, the single builder (`JobLabel.from_cli`), consistent `-i`, the `-l`/`-a` grouping, and reuse of `prepare_batch_jobs`. The table of shared pieces, the rule on rebuilding rather than copying finished values, and the allowed exceptions (NCIPLOT rejecting `-i` for `.wfn`, Sterimol building per-structure jobs while reusing `prepare_batch_jobs`) are the assistant's generalisation from the resulting code.
- **Rationale:** each parallel mechanism had to be kept in step with the shared one. The hidden replay option needed special cases for `-l`, `-a` and qualifiers; Sterimol's own label used `_i<N>` where every other program used `_idx<N>`; and the duplicate-check guessed `GaussianBatchJob` for xTB and CREST. Routing them through the shared pieces removed the special cases and the label rewriting in array tasks.
- **Scope:** the table names the pieces as of PR #766; verify them before citing. The principle does not require forcing a program into a helper whose contract it cannot meet.

## User feedback: reusable helpers and hard-coded values

- **Date and source:** conversation on 22 December 2026 (Asia/Singapore), while building PR #771 (`chemsmart config server`, `chemsmart update server`, packaged project templates) on the `config` branch.
- **Classification:** two general review principles: place a helper where its expected users can reach it, and derive or centralise values instead of writing them in. Repository-specific parts: the neutral `chemsmart/utils/` modules, `CHEMSMARTUserSettings.resolve_config_dir()` and `CHEMSMART_CONFIG_DIR`, and the packaged templates under `chemsmart/settings/templates/.chemsmart/`.
- **User statements, in order:**
  - On the server templates: "in the template, it uses ~/miniconda3, but the user may be using ~/anaconda3 or other conda path, this should be figured out by the code automatically", then, after adding `export PATH="~/bin/chemsmart:$PATH"` lines to the templates, "also the paths to chemsmart should be figured out automatically by code and updated".
  - On test data: "for pytest fixtures, use the yaml files in chemsmart/settings/.chemsmart/<program>/*yaml consistently", and later, on two files left in `tests/data/`, choosing to point the server fixture at the packaged `PBS.yaml` and delete the copy, which carried a PBS project number and personal program paths.
  - On a repeated path: "the packaged_projects_directory can be used consistently across settings.gaussian.py, settings.orca.py and settings.pyscf.py, should we introduce a ProjectSettings class ... where ... future programs commonly inherit from?"
  - Requesting the review: "apply reviewer skills to review the code changes, especially regarding design of where functions can be util functions that are reuseable, if it is anticipated to not only be used in a file but future usage in other files, also OOP design".
  - After the review: "let's fix C1 to C4 first", accepting its four correctness findings (below), then "checkout a skills branch and learn this, especially need to also review codes for any hard-coded paths or anything hard-coded in codes/tests".
- **Findings the review produced** (assistant's, at `config` head `2ea8dd88b`):
  - Placement: shell-text helpers (`add_extra_commands`, `update_conda_paths`) in `chemsmart/cli/update.py` although the shell rc writer in `utils/io.py` needed them; environment detection (package path, conda folder, export lines) on the CLI `Config` class, reached from `cli/update.py` through function-level imports while `cli/config.py` imported `cli/update.py` the same way; the same `ServerUpdater` wiring in two places; four template copiers with different safety.
  - Hard-coding: `Config.chemsmart_dest = Path.home() / ".chemsmart"` ignoring `CHEMSMART_CONFIG_DIR`, which the updaters honour; the packaged template folder joined from `"templates"` and `".chemsmart"` in four modules; an error message still printing `chemsmart/settings/templates` after its server templates moved; a test asserting the literal `"conda activate ~/anaconda3/envs/chemsmart"` copied from a test data file; tests isolated by patching `Path.home` while the configuration folder is resolved through `os.path.expanduser`.
  - Correctness findings the user chose to fix (C1 to C4): the shell rc file keeps exports for an old checkout; the stale template path in the server error message; a "defaults file does not exist" warning that no longer means anything; `chemsmart config` ignoring `CHEMSMART_CONFIG_DIR`.
- **Inferred principle:** the wording of the SKILL.md rules is the assistant's synthesis, authorised by "learn this". The user stated the criterion for placement (expected use in other files) and asked for hard-coded paths and values to be reviewed in code and tests. The search command, the `Path.home` isolation pitfall, and the rule on test assertions derived from fixtures come from what this PR exposed. The duplicate finder reported nothing on this PR; the duplicated copiers and paths were found by searching for purpose and literals.
- **Rationale:** each case had a concrete cost here. Machine values written into templates had to be replaced by code anyway; a helper kept in the CLI could not be reused by the shell rc writer, which therefore kept a stale-export bug the server path had fixed; repeated template paths left one error message pointing at an empty folder.
- **Scope:** placeholders in templates are acceptable when code replaces them and tests show it. The placement rule concerns expected reuse that can be named; it is not a request to move every private helper into `utils`.

## User feedback: generated files and history records

- **Date and source:** conversation on 23 December 2026 (Asia/Singapore), on the `config` branch for PR #771.
- **Classification:** a general review principle, limiting where convention checks apply. It narrows the [program name spelling](#user-feedback-program-name-spelling) rule.
- **Context:** asked to convert `Chemsmart` to `CHEMSMART` "elsewhere where Chemsmart should be converted", the assistant also edited three `CHANGELOG.md` entries generated by gitchangelog from commit messages, while leaving the quoted feedback in this skill unchanged.
- **User statement:** "CHANGELOG.md and other files that are generated automatically and history records should be kept unchanged". The `CHANGELOG.md` edits were reverted.
- **Inferred principle:** the list of examples (files a tool regenerates, quoted feedback and deliberately wrong examples in the references) and the instruction to report such matches as left unchanged are the assistant's reading. The user named `CHANGELOG.md` and stated the two categories.
- **Scope:** files whose text is produced by a tool or records past wording. Hand-written documentation and code remain subject to the spelling rule.

## User feedback: public helpers, shared mixins and naming

- **Date and source:** conversation on 23 December 2026 (Asia/Singapore), on the `nodes` branch (PR #768; commits `9a83609f2`, `55b5749f2`, `2744ac6c9`, `8c771c1b4`) and the `entropy-mixin` branch (commit `2cc2374dd`), closed with "learn this and update reviwer skill".
- **Classification:** general review principles (public helpers, checking for an existing one, one mixin per shared calculation, following a rename through) and repository-specific conventions (`utils/utils.py`, `chemsmart/jobs/__init__.py`, lowercase acronyms). It refines [reusable helpers and hard-coded values](#user-feedback-reusable-helpers-and-hard-coded-values), which steered every helper away from `utils/utils.py`.
- **User statements, in order:**
  - On `_positive_int_or_none` in `jobs/runner.py`: "why is this function here, should it be a general public utility function in either utils.io.py or utils.utils.py?", then "check for other such occurances".
  - On a stale reference to `_adjust_metal_above_rings`: "fix Outdated docstring".
  - On `_is_int` and `_is_number`, which the assistant had proposed leaving until a second module needed them: "should be moved in anticipation for future use". This corrected the assistant.
  - Then: "are there util functions already existing for functions similar to is_int / is_number, if so is_int / is_number should not be redefined and existing one should be used". None was equivalent, so both stayed.
  - On the entropy properties repeated in the parsers: "do the same for xTB, will it also be useful for PySCF too, and anywhere else that this may be used, to make it consistent, so that new software can be incorporated easily to use the same Mixin, btw, is it better to use ThermochemistryMixin instead of EntropyMixin?"
  - On naming, the user pasted guidance on PEP 8 that prefers `_thermo_in_si_units` to `_thermo_in_SI_units`, with uppercase acronyms kept in class names and in docstrings, and then asked to "change electronic_entropy_no_temperature_in_SI to electronic_entropy_in_si_units" and `moi_in_SI_units` to `moi_in_si_units`.
  - After the renames: "Check any scripts in chemsmart package that may need to be updated to new name to be consistent" and "Check to see that docstrings and RTDs are also updated accordingly, if needed".
  - On `_SHELL_LAUNCHERS` in `jobs/batch.py`: "can the _SHELL_LAUNCHERS in chemsmart.jobs.batch be moved to chemsmart.jobs.__init__.py and imported from there? seems it will be cleaner".
- **Inferred principle:** the wording of the rules is the assistant's. The user did not decide on unit symbols: names such as `temperature_in_K` and `entropy_in_J_per_mol_per_K` were left as they were, so the skill allows them. Treating the naming rule as a style preference, and not asking for old public names to change in unrelated PRs, is also the assistant's reading.
- **Assistant finding, not a user preference:** the rule on fakes comes from six failures of `tests/test_node_batch.py` in the `tests_win` job. `make_fake_node_batch_launch` applied `shlex.split` to unquoted Windows paths. The clock tie was a risk seen in the same helper, not an observed failure.
- **Rationale:** three copies of `normalize_header` could have drifted apart, and an identical-body scan missed xTB's entropy conversions because they were worded differently. One interface tells the author of the next parser what to define.
- **Scope:** helpers that depend on nothing in their module, constants used by several modules, and calculations repeated across parsers. It is not a request to publish every private helper or to rename existing public names in bulk.

## User feedback: encapsulation, output checks and error messages

- **Date and source:** conversation from 23 December 2026 to 1 January 2027 (Asia/Singapore), during PRs #768, #771, #778, #781, #783, #785, #787, #793 and #794 and the `fix-boltzmann-errors` branch. It closed with "learn these code design skills and bug discovery and preferences and update the code reviewer skill in a separate PR".
- **Classification:** general review principles (when a class helps, one implementation per concept, unused code, error messages), corrections of the assistant (frequencies of linear molecules, placement of new code), and repository-specific conventions (`--no-verbose`, documentation examples, test lookup).
- **User statements on design:**
  - "is it better to introduce a NodeBatch class to encapsulate the functions such as node_batch_tasks_per_node, node_batch_step_command, ..." (#768).
  - "it seems like update_windows_env() depends on a lot of private methods, can this be encapsulated into WindowsEnv object?", then "instead of creating a new file called windows_env.py, this can be added in the existing utils/environment.py", which corrected the assistant (#785).
  - "now check if powershell configs can be encapsulated as a PowerShellConfigs object, and if that is better? If not better, leave as is" (#785). It was left as it is.
  - "actually CCDCSection is a child class/subclass of YAMLSection" (#783).
  - "can this _normalize_site_compare_path use existing utility functions instead? can it be useable by other classes? can it be encapsulated in existing class?" (#785).
  - On `stream_default`: whether it should be public, a click option or a utility, then "do the move of stream_default to chemsmart/cli/logger.py" (#781).
  - "the method def _check_number_of_frequencies(self), should simply be a propery of FrequencyCheck.number_of_frequencies, isn't it? there can also be FrequencyCheck.number_of_imaginary_frequencies" (#794).
  - "for validate_frequencies() in utils/mixins.py, is it used at all? if not, it may be removed" (#794).
  - "is_linear vs is_collinear are different? should be the same, even for 2-atom and 3-atom molecules", then "check that Molecule.is_linear also works for triatomic, 4-atom molecules and hypothetically n-atom molecules, add tests for these too" (#794).
  - "should the file be refactored into individual program for test: tests/test_repeated_frequencies.py?", then "do so" (#794).
- **User statements on the command line and docs:**
  - "is -j and -ts doing the same thing? if so perhaps keep one and maybe refactor as -m/--mode", then "check if -j and -ts have been used by scripts in chemsmart, if so update accordingly" (#778).
  - "this bash code will not run: ... as it requires charge and multipliciy, via -c and -m", "add quotes in bash code examples and note this requirement in RTD" and "use double quotes consistently if they work well too" (#778).
  - "remove -N flag and keep only --no-checks-on-frequencies with default set as --checks-on-frequencies" (#793).
  - "check that in some jobs such as thermochemistry, the results are printed via logger.info? in that case --no-verbose would supress them, right?", then "Send warnings to stderr whenever log messages are hidden" and "Print the final "Exported to ..." and "Assembled ... record(s)" lines directly" (#781).
  - On Boltzmann averaging: "The message is right but hard to spot", followed by choosing one message that lists every unusable file with its reason.
- **User statements on scientific checks:**
  - "if an input file supplied is a geometry optimisation, it should have zero imaginary frequency, and if it is a transition state, it should have one", with the same check asked for in `link`, `fragment`, `traj`, `td`, `resp` and `irc` (#793).
  - "in all program parsers, implement the check on total number of frequencies obtained to make sure that they are correct, for the total number of atoms in the structure" and "please check all others, including xtb and pyscf" (#794).
  - "for linear molecule, it should accept only 3N-5 but not 3N-6, fix this". This corrected the assistant, which had accepted both. Earlier: "for clearly non-linear/bent, 3N-6 allowed and for linear or quasi-linear ... both".
  - "chemsmart should follow and not round up the bent degrees, so even very small bents should be considered quasi-linear and not linear" (#794).
  - "yes, keep structures without forces, esp where calculations terminate normally, as in ORCA" (#794).
- **User statement on tests:** "the exact fixtures in tests/data/<program>/*yaml should be used and it should not be looked up in ~/.chemsmart" (#771).
- **Assistant findings, not user preferences:** repeated sections read as one (#794); `ENVARS` passed to programs without expansion (#787), where the user confirmed that passing them on is right; the stop-then-run form of tests for switches; comparing all parsed values before and after; the advice against a broad `except`. Each came from a bug or a gap found in these PRs.
- **Inferred principle:** the three signs that a class helps are the assistant's reading of which proposals the user accepted (`NodeBatch`, `WindowsEnv`, `ServerFile`) and which was left (`PowerShellConfigs`).
- **Rationale:** the serious bugs here were silent: a doubled zero-point energy, `mpirun` not found because of a literal `$PATH`, and a log line that blamed the wrong file. Checks against what must be true catch these, while a reader of the diff may not.
- **Scope:** new or changed code. It is not a request to turn every group of functions into a class, to add checks without a scientific basis, or to remove public functions without a search. `ThermochemistryError` was not on `main` when this was written.

## PR #391

[Source](https://github.com/xinglong-zhang/chemsmart/pull/391#discussion_r2797193286) — `chemsmart/jobs/orca/runner.py`

> why is this copied as part of the _write_input() private method? if orca jobs other than NEB reference specific .xyz file, this would fail? The original logic of copying outside should be better.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/391#discussion_r2797196687) — `chemsmart/jobs/orca/settings.py`

> should be method of ORCAInputWriter class?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/391#discussion_r2797205423) — `chemsmart/jobs/settings.py`

> these pertain to QMMM settings, you removed these so they are handled correctly?

## PR #475

[Source](https://github.com/xinglong-zhang/chemsmart/pull/475#discussion_r2797277368) — `chemsmart/jobs/grouper/connectivity.py`

> here and in other places, this writing appear multiple times, possible to have this as a separate ResultsRecoder class or a class method for Grouper.record_results(output_format='.xlsx') for example? will reduce code redundancy

[Source](https://github.com/xinglong-zhang/chemsmart/pull/475#discussion_r2798152825) — `tests/test_groupers.py`

> pytest fixtures should be in conftest.py

[Source](https://github.com/xinglong-zhang/chemsmart/pull/475#discussion_r2808397616) — `chemsmart/cli/grouper/grouper.py`

> should be obtainable from Folder object and use general output_files so that Gaussian and ORCA can be equally used.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/475#discussion_r3090307083) — `chemsmart/io/gaussian/output.py`

> are there tests added for these two new properties? can add the tests directly to the existing ones that are already testing the Gaussian log files.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/475#discussion_r3090367090) — `chemsmart/jobs/grouper/energy.py`

> is it possible to exclude the molecules without energy instead of raising an error, since in a list of output files, maybe some did not complete properly but we still want to proceed with grouping for those that completed normally

[Source](https://github.com/xinglong-zhang/chemsmart/pull/475#discussion_r3090405130) — `chemsmart/jobs/grouper/isomorphism.py`

> this is what i mean - each grouper has a grouper.record() method that calls the recorder to record the results, each grouper can have a private method for different recording if needed.

## PR #524

[Source](https://github.com/xinglong-zhang/chemsmart/pull/524#discussion_r3006065481) — `chemsmart/cli/config.py`

> @copilot , could this `_update_shell_config` be moved to utils.io.py simiarly for `windows_update_env`?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/524#pullrequestreview-4026680615)

> @copilot, please check if option `--conda-path` is still used? Seems that this has already been removed in the codes but not updated in RTD

[Source](https://github.com/xinglong-zhang/chemsmart/pull/524#issuecomment-4153134315)

> @ZihanL1 and @Lewen-WangCC, this branch now works well for installation on gitbash and conda powershell, please check and once okay, i will merge into main. I have tested this on Windows virtual machine on Mac and it works well.

## PR #563

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3259537157) — `chemsmart/cli/pka.py`

> If every time this (and other related functions are called, it requires a pKa output table as an argument, then perhaps it's best to construct as a class?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3259707859) — `chemsmart/jobs/gaussian/pka.py`

> seems to have too many things you are dealing with, the project_settings and job_settings are only merged in CLI. the Job class only requires the molecule and settings.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3259756651) — `chemsmart/jobs/gaussian/pka.py`

> instead of having this here, perhaps we can have a out.validate_imaginary_frequencies() method, as this may be used elsewhere too.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3259790095) — `chemsmart/jobs/gaussian/settings.py`

> this value is in water and will it be used wrongly if value is needed in other solvents?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3440489346) — `chemsmart/cli/orca/pka.py`

> can be a @classmethod of ORCApKaJobSettings class since ORCApKaJobSettings is returned.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3529191654) — `chemsmart/cli/pka.py`

> use filepath consistently instead of file_path. check everywhere!

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3529235191) — `chemsmart/io/orca/output.py`

> as previously. I assume that when you address Gaussian codes, you will address ORCA codes too, so i am less meticulous when checking ORCA codes

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3529267520) — `chemsmart/io/file.py`

> never mind the first comment - the more i read the methods, the more i realise they belong to operations on the object self, which is a CDXML file.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3535253580) — `chemsmart/io/gaussian/output.py`

> IN this case, it should not be a @classmethod, since this will return the Gaussian16pKaOutput object, if i then want to access the normal attributes in this object, it cannot be found, if it is built from settings instead of from the log file.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/563#discussion_r3536478367) — `chemsmart/io/gaussian/output.py`

> According to GPT, this is okay and I misunderstood:
>
> > it is okay for a @classmethod to create and return multiple class objects instead of a single object. Python does not require a classmethod to return cls(...); it can return any useful object: one instance, a list, a dict, a tuple, etc.
> >
> > In your case, for_pka_species is reasonable because it uses cls(...), so subclasses of ORCApKaOutput would also work correctly.

## PR #677

[Source](https://github.com/xinglong-zhang/chemsmart/pull/677#discussion_r3901452730) — `chemsmart/jobs/grouper/base.py`

> I would imagine this to be useful as a public method? if you pass this grouper object to something else, wouldn't this be useful:
>
> > class SomeObject:
> >     def self.__init__(grouper)
> >         self.grouper = grouper
> >
> >     def some_method():
> >         groups = self.grouper.group_by_threshod()

[Source](https://github.com/xinglong-zhang/chemsmart/pull/677#discussion_r3901463877) — `chemsmart/jobs/grouper/connectivity.py`

> This looks like it should be a Molecule class function/method, so that you will have:
>
> `graph = Molecule.to_rdkit_connectivity_graph()`
>
> or a Molecule property so that:
>
> `graph = Molecule.rdkit_connectivity_graph`

[Source](https://github.com/xinglong-zhang/chemsmart/pull/677#discussion_r3901472147) — `chemsmart/jobs/grouper/formula.py`

> This is a private method being called outside the class, consider converting it into public method.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/677#discussion_r3901475068) — `chemsmart/jobs/grouper/isomorphism.py`

> Can't we use Molecule.to_rdkit() that already exists? or modify that one?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/677#discussion_r3912474184) — `chemsmart/jobs/grouper/isomorphism.py`

> Please do not use `ChemSmart`, use `CHEMSMART` instead! I have emphasized this close to 10 times already.

## PR #681

[Source](https://github.com/xinglong-zhang/chemsmart/pull/681#discussion_r3920539477) — `docs/source/pymol-electronic-structure.rst`

> Use Gaussian default of 0 corresponding to 80x80x80.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/681#discussion_r3920740159) — `chemsmart/cli/mol/mol.py`

> This help messages still says -2?

## PR #687

[Source](https://github.com/xinglong-zhang/chemsmart/pull/687#discussion_r3986832526) — `chemsmart/cli/gaussian/link.py`

> Seems that these click options can be wrapped as a decorator that can be reused.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/687#discussion_r3986852014) — `chemsmart/io/gaussian/output.py`

> regex pattern may be placed in utils.repatterns.py

[Source](https://github.com/xinglong-zhang/chemsmart/pull/687#discussion_r3986939087) — `chemsmart/jobs/gaussian/runner.py`

> scratch_parent_folder attribute is not created for the job? I prefer that usable attributes be created in the class, rather than at runtime (due to the fact that if the latter, one may not be able to access that attribute as you don't know if the function creating the attribute is run or not), thus I will usually avoid using getattr() but instead have the attribute set up in the class constructor.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/687#discussion_r3986942425) — `chemsmart/jobs/gaussian/runner.py`

> If self.scratch_dir is None, wouldn't this cause error?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/687#discussion_r4013492682) — `chemsmart/cli/chemsmart`

> Is this file permission changed?

## PR #697

[Source](https://github.com/xinglong-zhang/chemsmart/pull/697#pullrequestreview-5260968266)

> I think in general this is not quite right, each Molecule object should have the distances, angles and dihedrals matrix. The IRC trajectory/output file can already extract the Molecules object, so it is needed that each Molecule object have these matrices. As discussed, there should be Molecule.distances_matrix, Molecule.angles_matrix and Molecule.dihedrals_matrix properties. @laurag172213-bit

## PR #699

[Source](https://github.com/xinglong-zhang/chemsmart/pull/699#discussion_r4092120232) — `chemsmart/analysis/thermochemistry.py`

> This looks like it can subclass the OutputFile, so that the self.contents becomes/are already available from parent class.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/699#discussion_r4092134783) — `chemsmart/analysis/thermochemistry.py`

> seems like these can be refactored as class properties, instead of simple variables from __init__.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/699#discussion_r4092139718) — `chemsmart/analysis/thermochemistry.py`

> Should this self.normal_termination always be set to True? Shouldn't this be determined from the content of the file?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/699#discussion_r4092169303) — `chemsmart/analysis/thermochemistry.py`

> Why does _load_molecule() in parent class use  Molecule.from_filepath(filename) but here it uses self.file_object.molecule? If self.file_object.molecule works in the parent class, then this need function needs not be re-written again, since the parent one will be used.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/699#discussion_r4092257375) — `chemsmart/jobs/gaussian/mecp.py`

> It looks like this can be written as a more general reusable utility function, e.g., `strip_parenthesized_read(match, word)` so that word can be set as any word that we want to strip/remove.

[Source](https://github.com/xinglong-zhang/chemsmart/pull/699#discussion_r4092267377) — `chemsmart/jobs/gaussian/mecp.py`

> will this match `nosymm` or `nosymmetry` as well?

## PR #703

[Source](https://github.com/xinglong-zhang/chemsmart/pull/703#discussion_r4290310573) — `tests/test_GaussianIO.py`

> why is `stable=opt` not in `output.route_string`? It should also be captured in the output route_string isn't it?

[Source](https://github.com/xinglong-zhang/chemsmart/pull/703#discussion_r4290338471) — `chemsmart/io/gaussian/output.py`

> why "stable=opt" in route, then the `route_string` is not returned?
