# REVIEW.md

Criteria a sceptical reviewer grades a change to this repository against. Each is a
yes or no. A change that fails any of 1 to 7 should not merge.

1. **The check passes.** `python scripts/check.py` exits 0 (about 3 to 6 minutes on
   2 CPUs; see CLAUDE.md for inputs). Paste its final summary line in the change
   description. A change that edits the check must say what it now covers that it did not.

2. **Frozen files are untouched.** Nothing under `phantom/prereg/` changes, and
   STAGE1.md is never edited. A new decision is a new dated file, such as
   `AMENDMENT2.md`, committed before the runs it governs and stating what it replaces.
   `wiring_choices.json` stays byte-identical to what `wiring_choices.py` produces.

3. **The runner still matches the authors spike for spike.** Any change to
   `phantom/runner.py` or `phantom/state.py` leaves `check_runner.py` at "ALL IDENTICAL"
   against Shiu et al. commit 91bdd1e. Check the seed 102 run in `scripts/check.py`, and
   run the full `check_runner.py` (all seeds, and `--bias`) for anything touching
   dynamics.

4. **Exploratory work is labelled and kept apart.** Exploratory scripts live in
   `phantom/exploratory/` or say EXPLORATORY in their docstring and output note, and are
   described as exploratory in any write-up. They never use confirmatory seeds
   (Phantom 100,001+, Tentacular 200,001+, robustness 300,001+). Calibration and
   gate seeds stay below 100,000.

5. **Results are never overwritten.** Existing files in `results/` and
   `phantom/results/` are not edited or replaced. New runs write new files (new name
   or new folder). Each result file records its settings and the Brian2 version.

6. **Seeds are logged and reproducible.** Every simulated trial records its seed, and
   rerunning a seed gives identical spikes. Unseeded runs, as in the v630 and v783
   batches, are said to be unseeded.

7. **Every number is traceable.** Each figure in README.md, an OUTCOME file or a
   write-up can be found in a committed results file, and the text names the file. A
   result that failed or was null is reported with the same prominence as one that
   passed; a failed gate stays failed.

8. **Commits are authored as Doug**, with a `Co-Authored-By:` line naming any model
   that helped. Nothing is committed under an AI author name.

9. **Plain ASCII, no clutter.** Text files contain only ASCII characters. No caches,
   `__pycache__`, large data, keys or tokens committed. The authors' model code and
   data are fetched at the pinned commit, never copied in.

10. **The claim matches the evidence.** Wording says what was tested (for example "no
    primary call changed on one 30-trial batch per release"), not more. Limits that
    the change introduces are added to the Limitations section.
