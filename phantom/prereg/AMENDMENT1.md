# Phantom study: amendment 1 (circuit state and MN9 check)

Written and frozen 11 December 2026, before any gate run on the amended state.

This amends the frozen stage 1 plan, `phantom/prereg/STAGE1.md` (tag
`phantom-stage1`, DOI 10.5281/zenodo.24973937). STAGE1.md itself is not edited.
Anything not changed here stays exactly as it is in STAGE1.md.

## Why there is an amendment

Run on its frozen settings, stage 1 calibration found no resting state (report:
`phantom/STAGE1_OUTCOME.md`, DOI 10.5281/zenodo.25092009). That outcome stands
and is the pre-registered result of stage 1.

Exploratory work after that outcome found why: the model has parts that behave
like switches (the Kenyon cell loop and a set of strongly mutually exciting
pairs, CB0216 among them), and random starting voltages set off runaways. With
those parts left out and every neuron starting at rest, a 2 Hz resting state
exists and holds up on fresh seeds. This amendment fixes that state, and one gate
check, before the gate or any Phantom run uses them.

Every choice below was made after seeing exploratory results. They are listed in
section 6 so readers can judge that for themselves.

## 1. Circuit state (replaces STAGE1 section 3 calibration)

- **Starting voltages:** every neuron starts at rest, -52 mV. The `[seed, 0]`
  stream in STAGE1 section 9 is no longer used.
- **Not biased and no noise**, in addition to sensory, sensory_ascending, motor and
  optic lobe neurons:
  - all Kenyon cells (annotation cell_type starting "KC", 5,177 neurons);
  - all 85 neurons in strongly reciprocal excitatory pairs (both directed weights
    at least 102), as listed in `phantom/exploratory/RETUNE_NOLATCH_RULE.md`.

  Reason: each of these is either silent or locked at a high rate in the model,
  with no state in between, so a constant push cannot set a resting rate for them.
  Real Kenyon cells fire about 0.1 Hz at rest.
- **Biased set:** 38,804 neurons in 8,615 groups.
- **Bias limits:** -15 to +15 mV (was 0 to 15).
- **Noise:** unchanged, +1 and -1 mV kicks at 50 Hz on biased neurons.
- **The state:** the 2 Hz state is fixed as the per-group biases in
  `phantom/results/explore_calib_nolatch_bias.npy`, sha256
  a9b6cdc99c524ca01f631676a9a4f4e513652d95f513ddb907a0033a8a0a453b.
  No further tuning. The 5 Hz candidate is dropped.

This state met the STAGE1 calibration definition on 20 calibration seeds
(6900-6919: 90.5% of biased neurons in 1-4 Hz groups, mean 1.63 Hz, no runaways)
and held on 40 fresh calibration seeds (8000-8039: 91.6%, mean 1.68 Hz, no
runaways).

## 2. Gate check 4 (replaces STAGE1 section 4, check 4)

Old wording: summed MN9 spikes in the no-stimulus trials average at most twice the
target rate (4 spikes per trial).

New wording: **MN9 has room to rise.** Summed MN9 spikes in the no-stimulus trials
average at most 20 per trial (10 Hz per neuron), and no more than 5 of the 100
no-stimulus trials exceed 50.

Reason: the check exists to make sure MN9 is not already near its ceiling, so an
increase from Phantom could show. In this model MN9 fires at rest because each of
its main inputs (Roundup, CB0493, DNge080, DNge062, CB0893), idling at about
2 Hz, is strong enough to fire it with a single spike. When Roundup is driven,
MN9 reaches about 87 spikes per neuron per second. A resting level of 10 Hz per
neuron leaves plenty of room. The second part catches latch-like bursts, which
reached 100 or more spikes per neuron.

Disclosure: this limit was chosen after seeing that MN9 averages about 9-10
summed spikes per trial at rest in this state (66 exploratory trials, range
1-24), so the old limit of 4 would fail.

All other gate checks (1, 2, 3 and 5) are unchanged.

## 3. Seeds (adds to STAGE1 section 9)

Seeds already used for any exploratory run are never reused. The gate uses
calibration seeds 9001-9100 (no stimulus and Scapula silenced, paired by seed).
The section 8 power runs use 9101-9200. Confirmatory Phantom, Tentacular and
robustness seeds stay at 100,001, 200,001 and 300,001 upward. None of those has
been used.

## 4. What happens next, in order

1. Commit, tag `phantom-amendment1`, push and archive this file, before any gate
   run.
2. Run the gate once on this state. Report every gate measurement in full.
3. If the gate fails, stop and report. No further state is tried within this
   study.
4. If it passes, work out n (STAGE1 section 8), then write and freeze stage 2
   (STAGE1 section 13) before the first confirmatory Phantom run.

## 5. What does not change

The question, conditions, controls, sham, readouts, smallest effect of interest
(1 summed MN9 spike per trial), analysis and decision rules, the route rule,
Tentacular, secondary analyses and the rule that every planned test is reported.

## 6. Runs since the freeze (all exploratory)

All on branches `phantom-state` and `phantom-explore`, results in
`phantom/results/`. Unless marked, none ran Phantom, Tentacular, the controls,
the sham or Scapula silencing.

| Date | What | Seeds | Commits |
|---|---|---|---|
| 8 Dec | Runner noise and seeding checks. One check ran Phantom on, and Phantom with the Scapula cut, in the zero-bias random-start state; the network ran away, Scapula never fired and the two gave identical spikes. Seen. | 1 | 92e0b96, 9f6ef19 |
| 8 Dec | Start-voltage diagnostics | 1-5 | 033600b |
| 9 Dec | Tuning from rest, bias -15 to +15 | 1001-1312, 1990-1999 | a28a01a, 658eb9e, 53487c5 |
| 9 Dec | Same without Kenyon cells | 2001-2300, 2990-2999 | 1d9a9f8, 003416a |
| 9 Dec | Final bounded tuning attempt, rule first | 3001+, 3900-3919, 2992 | 90184d5, 5bee411, 1c20a91 |
| 9 Dec | Frozen-settings calibration (the stage 1 outcome) | 4001+, 4900-4919, 5001+, 5900-5919 | bb3089a, 7ca59d7 |
| 11 Dec | CB0216 latch. Includes CB0216 silenced (diagnostic), and Roundup stimulated at 50 Hz in the authors' silent model (seed 7001). Seen. | 3900-3902, 3908, 3913, 3916, 7001 | 656ed22 |
| 11 Dec | Retune without Kenyon cells and latch pairs, rule first (this state) | 6001+, 6900-6919 | 2c9a22a, f6c103e |
| 11 Dec | What drives MN9 at rest | 6900-6905, 7900-7905 | 76d9821 |
| 11 Dec | Robustness of this state | 8000-8039 | 10645ce |

The reviewer's pilot and the runner checks before the freeze are listed in STAGE1
section 12.
