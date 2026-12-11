# CLAUDE.md

Check before you finish any change: `python scripts/check.py`

It takes about 3 to 6 minutes on 2 CPUs, costs nothing and needs no API keys. It
covers: `wiring_choices.py` reproducing `phantom/prereg/wiring_choices.json` byte for
byte; `check_state.py` (44,066 biased neurons in 8,645 groups, seeded state replays
identically); the amended set (38,804 in 8,615); and `runner.py` against the authors'
`run_trial` spike for spike (seed 102, five comparisons including a 210,054-spike trial).
Exit code 0 means pass. It writes nothing into the repo.

The authors' code and data (Shiu et al., commit 91bdd1e) and the FlyWire annotations
(a83b277) are not in this repo. The check clones them from GitHub into `.cache/fly-check`
(git-ignored) on first use, or set `FLY_AUTHORS_REPO` and `FLY_ANNOT_FILE` to existing
copies. Needs Python with numpy, pandas, pyarrow, brian2==2.11.0 and cython.

Grading criteria for any change are in REVIEW.md. Do not edit `phantom/prereg/` or
existing results files. Commits are authored as Doug. Plain ASCII.
