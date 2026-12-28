---
name: verify
description: "Check a change to CHEMSMART by running the real chemsmart command with fake jobs and trying to break it. Use before shipping any change to what the commands, input files, submission scripts or parsed results do, but not for docs or tests alone."
user-invocable: true
---

Never run a real calculation, submit a job or touch the user's own `~/.chemsmart` or shell files. Always use `--fake` with `run` and `--test` with `sub`, and work in a temporary folder.

1. Set up, from the repository root with the `chemsmart` conda environment active:

   ```bash
   REPO=$PWD
   WORK=$(mktemp -d)
   export HOME=$WORK CHEMSMART_CONFIG_DIR=$WORK/.chemsmart PYTHONPATH=$REPO
   cp -R "$REPO/chemsmart/settings/templates/.chemsmart" "$CHEMSMART_CONFIG_DIR"
   cp "$REPO/tests/data/StructuresTests/xyz/1-mer.xyz" "$WORK/mol.xyz"
   cd "$WORK"
   python -c "import chemsmart; print(chemsmart.__file__)"  # must be in $REPO
   ```

   Exports may not last between tool calls: run the setup and the checks in one call, and keep `HOME` changed only there.

2. Run the command you changed, and read the files it writes, not only its exit code:

   ```bash
   chemsmart run --fake --no-scratch gaussian -p test -f mol.xyz -c 0 -m 1 opt
   cat mol_opt_fake.com
   chemsmart sub -s SLURM --test gaussian -p test -f mol.xyz -c 0 -m 1 opt
   cat chemsmart_sub_gaussian_mol_opt.sh chemsmart_run_gaussian_mol_opt.py
   ```

   Check the science too: charge, multiplicity, atoms, route or keywords, units and energies. For parsers, use real outputs from `tests/data` and compare with the numbers in the file.

3. Try to break it. Pick the cases that fit the change:
   - the same command twice, and with the new option left out
   - `run` and `sub`: the job script must pass the same options on
   - missing or wrong charge, multiplicity, project, server or file
   - one atom, a large molecule, several structures (`-i :`), a folder or file name with spaces
   - the other programs that share the code (Gaussian, ORCA, xTB, CREST, PySCF)
   - `chemsmart --no-verbose`, where results, warnings and errors must still show
   - `config` and `update`: an existing, an edited and a missing file; a second run must change nothing

   For anything surprising, run the same command on `main` to see whether the change caused it.

4. Say what you ran and what it showed, including what you could not check. If it failed, give the command and the error. Add a test for each bug you find.
