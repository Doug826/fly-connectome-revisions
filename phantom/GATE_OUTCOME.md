# Phantom study: gate outcome after amendment 1

Written 11 December 2026.

Plan: `phantom/prereg/STAGE1.md` (DOI
[10.5281/zenodo.24973937](https://doi.org/10.5281/zenodo.24973937)).
Stage 1 outcome: `phantom/STAGE1_OUTCOME.md` (DOI
[10.5281/zenodo.25092009](https://doi.org/10.5281/zenodo.25092009)).
Amendment: `phantom/prereg/AMENDMENT1.md` (DOI
[10.5281/zenodo.25093506](https://doi.org/10.5281/zenodo.25093506)).

## Short answer

The amended 2 Hz resting state failed the gate, on two of its five checks. As
amendment 1 says, the study stops here. Phantom, the controls and Tentacular were
not tested, and no other state will be tried within this study.

The check that matters most is check 5. Switching Scapula off completely raised
MN9 by only 0.7 spikes per trial on average, and the increase was not clearly
different from zero. Phantom can only partly quieten Scapula, so in this state it
could not produce even the smallest effect the study cared about (1 spike) through
this route.

## How the gate was run

- State: exactly as fixed in amendment 1. The bias file's sha256 and the neuron
  and group counts (38,804 biased neurons in 8,615 groups) were checked before any
  trial ran.
- Seeds 9001-9100, never used before. Each seed was run once with no stimulus and
  once with both Scapula neurons silenced (all their output synapses set to zero),
  so the two are paired.
- Run once, with no reruns. The script (`phantom/gate.py`) was committed before any
  trial ran (commit 2c594a9). A first launch stopped at the start-up check because
  the script compared the wrong count (the 87 listed latch neurons instead of the
  85 removed from the biased set). That check was corrected (commit 2e56516) before
  any trial ran.
- Results: `phantom/results/gate.json` and every trial in
  `phantom/results/gate_trials.jsonl` (commit e52be05).

## Results

| Check | Result | Threshold | Pass |
|---|---|---|---|
| 1. Stable | 6 of 100 no-stimulus trials ran away (above 6 Hz) | at most 5 | no |
| 2. Scapula fires | 1.06 and 1.71 Hz | at least 1 Hz each | yes |
| 3. Premotor neurons excitable | Roundup 1.94 and 2.01, CB0493 2.09 and 2.04, DNge080 2.06 and 1.69 Hz | at least 1 Hz each (or within 5 mV of threshold) | yes |
| 4. MN9 has room to rise | mean 9.15 summed spikes per trial, highest 22, none above 50 | mean at most 20, at most 5 trials above 50 | yes |
| 5. Silencing Scapula raises MN9 | +0.70 spikes (9.15 to 9.85), 95% interval -0.37 to +1.77, one-sided p = 0.106 | p below 0.05 and at least +1 spike | no |

Details:

- Check 1: the runaway seeds were 9042, 9050, 9055, 9064, 9082 and 9090, with the
  highest at 10.2 Hz. The mean rate over all 100 was 2.10 Hz. This missed by one
  trial.
- Check 3: all six neurons passed on rate. Their average voltages were 10 to
  15.5 mV below threshold.
- Check 5: MN9 went up in 51 pairs, down in 35 and was unchanged in 14. The p
  value is a sign-flip test with 10,000 flips, as STAGE1 section 7 says. The
  random seed for the flips (numpy default_rng(0)) was not specified in the plan
  and was chosen when the script was written. The interval is a BCa bootstrap with
  10,000 resamples.

## What this means

- In this model, even in a calm resting state where Scapula and the premotor
  neurons all idle at about 1-2 Hz, removing Scapula's brake hardly changes MN9.
  So the route Phantom -| Scapula -| premotor -> MN9 is too weak a lever on MN9
  for Phantom to raise feeding output through it.
- Check 1 shows that the state, though much steadier than anything before it, is
  still not quite steady enough by the plan's own standard (6 runaways in 100
  against 5 allowed). Earlier exploratory runs saw 1 in 66.
- This is a result about the model, not about real flies. In real flies,
  activating Phantom does make them extend the proboscis. Whatever does that is
  not captured by this model's version of the Scapula route, at least not with a
  constant push and weak noise as the resting activity.
- The runner itself is not the cause. It matches the authors' code spike for
  spike.

## Where the study ends

1. Stage 1 on its frozen settings: no state passed calibration.
2. Amendment 1 fixed an exploratory state and a revised MN9 check before the gate.
3. The gate failed on stability and on the Scapula silencing check.

Phantom was never run in a confirmatory trial, and the confirmatory seeds
(100,001 upward) remain unused. Any further work on this question would be a new,
separate study with its own plan.
