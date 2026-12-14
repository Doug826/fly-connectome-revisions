# CLAUDE.md

Check before you finish any change: `python scripts/check.py`

It takes about 3-4 minutes on 2 CPUs with a warm cache (measured about 3.2 minutes;
the first run also clones the inputs), costs nothing and needs no API keys. It
covers: frozen files unchanged (sha256 of `phantom/prereg/*` and the `phantom/results/*`
files against `scripts/check_manifest.sha256`; new results files are reported, not
failed); `wiring_choices.py` reproducing `phantom/prereg/wiring_choices.json` byte for
byte; `check_state.py` (7 substantive checks, including 44,066 biased neurons in 8,645
groups and seeded state replaying identically; its `sanity_run` and `wall_time` always
pass and are informational); the "amended set" step, which imports
`phantom/exploratory/calib_nolatch.py` (38,804 in 8,615); and `runner.py` against the authors'
`run_trial` spike for spike (seed 102, five comparisons including a 210,054-spike trial).
Exit code 0 means pass, 1 a failed step, 2 inputs missing or not verified. It writes
no tracked file: clones are cached in `.cache/` and Python writes `__pycache__`, both
git-ignored.

To add a new results file to the frozen manifest on purpose, run
`python scripts/check.py --add-to-manifest phantom/results/NEW_FILE` and commit
`scripts/check_manifest.sha256`. Changing an existing manifest entry needs an
amendment or a clear stated reason.

The authors' code and data (Shiu et al., commit 91bdd1e) and the FlyWire annotations
(a83b277) are not in this repo. The check clones them from GitHub into `.cache/fly-check`
(git-ignored) on first use, or set `FLY_AUTHORS_REPO` and `FLY_ANNOT_FILE` to existing
copies. Either way the repo must be at the pinned commit and clean, and the input
files must match the sha256 recorded in `scripts/check.py`. Needs Python with numpy, pandas, pyarrow, brian2==2.11.0 and cython.

Grading criteria for any change are in REVIEW.md. Do not edit `phantom/prereg/` or
existing results files. Commits are authored as Doug. Plain ASCII.
