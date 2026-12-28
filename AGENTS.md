# CHEMSMART agent instructions

## Code reviews

For code reviews, read and apply:
`.agents/skills/xinglong-zhang-code-reviewer/SKILL.md`

Separate correctness defects, OOP/API recommendations, and style preferences.
Support findings with inspected code and concrete consequences.

If the skill files are unavailable, report that limitation rather than
claiming to have applied them.

## Verifying changes

Before committing or opening a PR for a change to what CHEMSMART does, read
and follow:
`.agents/skills/verify/SKILL.md`

Do this after the tests pass and any code-review findings are fixed, so that
the final code is what gets checked. If verifying leads to another fix, rerun
the affected tests and commands.

Not needed for changes to docs or tests alone, or when only asked to review.
A reviewer may still run single commands from it to confirm a finding.

## Improving the code-review skill

After Xinglong corrects a review, propose the corresponding skill improvement.

When Xinglong explicitly says “learn this”:
- Read the current skill before editing.
- Update the relevant rule in SKILL.md.
- Record the feedback and its source in references/review-evidence.md.
- Add a regression example in references/review-cases.md, creating it
  if necessary.
- Validate the change and prepare a PR explaining the improvement.

Give explicit corrections precedence over older guidance.
Do not modify the skill merely because a PR author disagrees with a finding.
