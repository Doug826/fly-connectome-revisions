# Phantom study: stage 1 pre-registration

**Status: FROZEN on 8 December 2026 (git tag phantom-stage1). Values confirmed by Doug on
30 November 2026. Any later change is a dated amendment in a separate file.**

This file fixes every rule that has to be set before calibration starts. It becomes
binding when it is committed, tagged `phantom-stage1`, pushed and archived with a
Zenodo DOI. Stage 2 is registered after calibration and before the first
confirmatory Phantom run, and adds only the items listed in section 13.

The values below were first suggested on 25 November 2026 and confirmed, with the
changes noted, on 30 November 2026.

## Key decisions

| Decision | Value | Why |
| --- | --- | --- |
| Smallest effect of interest (SESOI) | 1 extra MN9 spike per trial, left and right summed, in the 1 s window | Matches v1.0's stricter "over 1 Hz" call. Smaller values need many more trials to rule effects out |
| Circuit states, in order | Per-type bias at a 2 Hz target, then at 5 Hz | A low, generic resting rate; 5 Hz gives more tonic inhibition to release if 2 Hz fails |
| Neurons with no bias | Sensory, sensory_ascending, motor and optic (94,573 of 138,639) | Keeps inputs quiet and lets MN9 be driven only by the network. Optic lobe neurons are left out because many of them signal with graded potentials and do not spike (added 30 November 2026) |
| Weak background noise | +1 mV and -1 mV kicks, each at 50 Hz, on every biased neuron | Mean zero, about 1 mV of voltage noise. Without it a constant bias cannot hold a neuron at a low rate |
| Bias limits | 0 to 15 mV | Rest is 7 mV below threshold; 15 mV allows for heavy tonic inhibition |
| Gate thresholds | See section 4 | Each check has a number. One gate only; every gate measurement is reported in full |
| Trial-count rule | Smallest n from 100 to 400, in steps of 50, with at least 80% power for the full decision path | Uses the spread measured in Phantom-free runs |
| Effect size | Only the SESOI above; no second, larger "feeding-like" cut-off | Every effect is reported with its estimate and 95% interval, so readers can judge its size (decided 30 November 2026) |
| Seed ranges | Calibration and power 1 to 99,999; Phantom 100,001 to 100,400; Tentacular 200,001 to 200,400; robustness variant 300,001 to 300,400 | Confirmatory seeds are never used before stage 2 |

## 1. The question

When the circuit is in a state where silencing Scapula raises MN9, does switching
Phantom on raise MN9 above both no stimulus and a sham, through Scapula, while
lab-negative inhibitory cell types leave MN9 unchanged?

The route under test (Shiu et al. 2024; Shiu et al. 2022, eLife author response):
Phantom inhibits Scapula, which releases Roundup and the other excitatory premotor
neurons, which drive MN9.

## 2. Model, data and code

- The authors' model, Drosophila_brain_model at commit 91bdd1e, with its v783 files:
  `Completeness_783.csv` (sha256
  bbb847a4cc2caaa7a16349722d220c087317b946d148d4d592d94d250617a311) and
  `Connectivity_783.parquet` (sha256
  efeb23fb99098e9c390f6869969b2a121a2ee92c833cfc45ecb2c1d8e1af0347). Brian2 2.11.0.
- Cell types and classes from flyconnectome/flywire_annotations at commit a83b277.
- The runner in `phantom/runner.py` (commit efe18c6). It passed the runner check:
  identical to the authors' `run_trial()`, spike for spike, in all 15 comparisons
  (`phantom/results/runner_check.json`).
- Every neuron keeps the authors' 2.2 ms refractory period in every condition. The
  authors' stimulation helper sets stimulated neurons to 0 ms; that is used only in
  the runner check.
- Wiring-based choices (control panel, routes, sham, bias groups) come from
  `phantom/prereg/wiring_choices.py`, output in `phantom/prereg/wiring_choices.json`.
  That script runs no simulation.

## 3. The circuit state

**Bias.** Every neuron except sensory, sensory_ascending, motor and optic neurons (by
FlyWire super_class) gets a constant bias term added to its voltage equation. Neurons
are grouped by FlyWire cell type (hemibrain type if there is none, and the neuron on
its own if it has neither): 44,066 biased neurons in 8,645 groups. Optic lobe
neurons (77,530) are left at rest because many of them do not spike;
visual_projection and visual_centrifugal neurons are biased. All neurons in a
group share one bias.

**Background noise.** Every biased neuron also receives two independent Poisson
streams of kicks to its voltage, +1 mV and -1 mV, each at 50 Hz. Neurons without
bias get no noise.

**Calibration.** Biases are adjusted using no-stimulus trials on calibration seeds
until the state meets its definition:

- At least 90% of biased neurons are in groups whose mean rate is within a factor of
  2 of the target (1 to 4 Hz for the 2 Hz state).
- The mean rate of all biased neurons is within 25% of the target.
- Every bias stays between 0 and 15 mV.

Rates are measured from 0.5 s to 1.5 s of 1.5 s trials. The numerical method
(starting values, step size, number of rounds) may be adjusted during calibration,
because it doesn't change what the state is. Every attempt is logged. The first bias
set that meets the definition is the state; the gate is run on it once.

**Candidates, in order:** the 2 Hz state, then the 5 Hz state. The first one that
passes the gate is the primary state. If neither can be calibrated or neither passes
the gate, the study stops and reports that none of the specified states passed.
Uniform background is not a candidate: the independent reviewer's pilot has already
run Phantom under it (section 12).

## 4. The gate

The gate uses 100 no-stimulus trials and 100 Scapula-silenced trials on calibration
seeds, run once on the calibrated state. All checks must pass:

1. **Stable.** No more than 5 of the 100 no-stimulus trials run away, a runaway being
   a trial in which the mean rate of biased neurons exceeds 3 times the target.
2. **Scapula fires.** Both Scapula neurons fire at least half the target rate on
   average.
3. **Premotor neurons are excitable.** Each of Roundup, CB0493 and DNge080, on both
   sides, fires at least half the target rate on average, or sits within 5 mV of
   threshold on average.
4. **MN9 isn't saturated.** Summed MN9 spikes in the no-stimulus trials average at
   most twice the target rate (4 spikes per trial for the 2 Hz state).
5. **Silencing Scapula raises MN9.** Silencing both Scapula neurons (all their
   output synapses set to zero) raises summed MN9 spikes compared with no stimulus,
   paired by seed. The one-sided sign-flip p must be below 0.05 and the mean increase
   at least the SESOI. Otherwise Phantom couldn't produce an effect of that size
   through Scapula.

The Scapula-silenced runs are used only for this pass or fail check.

These thresholds are the only gate. Every gate measurement (runaway count, Scapula
and premotor rates and voltages, MN9 rate, and the Scapula-silencing effect with
its 95% interval) is reported in full, with its margin from the threshold, whether
the state passes or fails.

## 5. Conditions

Each confirmatory trial is a seed, run once in every condition. Stimulated neurons
receive 50 Hz Poisson input for 1 s, starting after a 0.5 s warm-up. Each input
event adds 68.75 mV to the voltage, as in the authors' model.

| Condition | Stimulated | Connections removed |
| --- | --- | --- |
| No stimulus | none | none |
| No stimulus, cut | none | Phantom to Scapula |
| Phantom on | Phantom | none |
| Phantom on, cut | Phantom | Phantom to Scapula |
| Sham | 2 sham neurons | none |
| 8 control conditions | one lab-negative type each | none |
| Roundup on (positive control) | Roundup | none |
| Phantom on, only Scapula link kept (secondary) | Phantom | every Phantom output except to Scapula |
| No stimulus, only Scapula link kept (secondary) | none | as above |
| Phantom on, parallel cut (secondary) | Phantom | Phantom to CB0891, CB0620 and CB0250 |
| No stimulus, parallel cut (secondary) | none | as above |
| Peacock on (secondary) | Peacock | none |

**Neurons (v783 FlyWire IDs):**

- Phantom: 720575940637763135, 720575940616103218.
- Scapula (CB0219): 720575940626826288 (right), 720575940624600840 (left). The route
  rule in section 10 picks it as Phantom's main route, with 52% of the path weight.
- Parallel targets: CB0891 (720575940607162754, 720575940630691958, 20% of the path
  weight), CB0620 (720575940620982437, 720575940630991311, 16%) and CB0250
  (720575940614736290, 720575940619042427, 7%).
- Sham: 720575940628014488 (ER4d) and 720575940608207317 (FB2H_b). Rule: inhibitory
  central neurons outside the screen, with no path of 3 steps or fewer (counting
  edges of 5 or more synapses) to Scapula, Roundup, CB0493, DNge080 or MN9; the
  closest match to each Phantom neuron's output size (1,126 and 1,053 synapses).
- Control panel: the 8 highest-scoring lab-negative, all-inhibitory cell types in the
  106-type screen, skipping any type that shares neurons with a higher-ranked one
  (nori was skipped; its 3 neurons are part of oink). Score relative to Phantom's in
  brackets. Two outdated IDs were mapped to v783 on 30 November 2026 (section 14):
  - pleco (2.18): 720575940615583647, 720575940611502286
  - tundra (1.76): 720575940621573542, 720575940621538142
  - genie (1.74): 720575940626179614, 720575940636029807, 720575940615323298, 720575940627366675
  - handle (1.73): 720575940634726113, 720575940620879476, 720575940628306114, 720575940629592567
  - oink (1.68): 720575940633571020, 720575940633156799, 720575940616851030, 720575940635613358, 720575940630670454, 720575940626348106, 720575940630679801, 720575940613222195, 720575940626376600
  - cradle (1.28): 720575940620979638, 720575940625716357
  - buddy (0.95): 720575940626961241, 720575940618028125, 720575940647010356
  - moor (0.81): 720575940635574958, 720575940611849826
- Roundup: 720575940607272649, 720575940623211725. Peacock: 720575940612030899,
  720575940623687757, 720575940627081534, 720575940618563664.

The disinhibition score is syn(T to X) x syn(X to P) x syn(P to MN9, left and right),
summed over inhibitory X and excitatory premotor P. Seven lab-negative inhibitory
types score above Phantom.

## 6. Readouts

- **Primary:** summed left and right MN9 spikes (720575940660219265 and
  720575940618238523) from 0.5 s to 1.5 s.
- **Secondary:** left MN9 alone (for comparison with v1.0); the first 100 ms after
  onset; the any-spike call; rates and voltages of Scapula, Roundup, CB0493, DNge080,
  MN9 and Phantom; the stimulated neurons' achieved rates.

## 7. Analysis and decision rules

For conditions A and B, D(k) is A minus B in seed k on the primary readout. All
comparisons are paired by seed.

- **Shown above zero:** one-sided sign-flip permutation test of the mean of D,
  p below 0.05 (10,000 sign flips).
- **Shown below the SESOI:** the one-sided 95% upper bound for the mean of D (BCa
  bootstrap, 10,000 resamples) is below the SESOI.
- **Shown above the SESOI:** one-sided sign-flip test of D minus the SESOI, p below
  0.05.

Steps, in order, on the primary state:

1. **Gate** (section 4). Fail: "No state passed".
2. **Rescue.** Yes if Phantom minus no stimulus and Phantom minus sham are both shown
   above zero, and Phantom minus no stimulus averages at least the SESOI. No if
   either is shown below the SESOI: "No rescue". Otherwise "Inconclusive".
3. **Selectivity.** For each control type, the control minus no stimulus. Yes if all
   8 are shown below the SESOI. No if any is shown above the SESOI, Holm-corrected
   across the 8: "Non-selective". Otherwise "Inconclusive".
4. **Route.** R = (Phantom minus no stimulus) minus (Phantom on, cut, minus no
   stimulus, cut). Yes if R is shown above zero. No if R is shown below the SESOI:
   "Other routes". Otherwise "Inconclusive".
5. **Necessity.** If the remaining effect, Phantom on, cut, minus no stimulus, cut,
   is shown below the SESOI: "Route works via Scapula". Otherwise "Scapula
   contributes".

Holm correction applies only to the 8 control tests in step 3. Every other step
needs all its parts to pass, so no correction is needed. Every planned test is
reported with its estimate and 95% interval, whatever the verdict.

## 8. Number of trials

Before stage 2, estimate the standard deviation of paired differences from 100 sham
minus no-stimulus pairs on calibration seeds. Simulate the decision path with that
spread, assuming Phantom's true effect is twice the SESOI, the controls have none,
and the cut removes all of Phantom's effect. Lesion contrasts use twice the variance.
n is the smallest of 100, 150 and so on up to 400 that reaches "Route works via
Scapula" in at least 80% of 10,000 simulated studies. If 400 falls short, use 400 and
report the power reached.

## 9. Seeds and randomness

Each trial seed fixes everything random in that trial, through numpy's
default_rng with a separate stream for each use:

- `[seed, 0]`: starting voltages, uniform between -52 and -45 mV for every neuron.
- `[seed, 1]`: the background noise events.
- `[seed, 2, neuron ID mod 2^32]`: the 50 Hz input to that stimulated neuron.

So every condition of a trial sees the same starting voltages and background, and a
neuron stimulated in two conditions gets the same input train. Calibration, gate
and power runs use seeds 1 to 99,999. Confirmatory Phantom runs use 100,001 upward,
Tentacular 200,001 upward and the robustness variant 300,001 upward, in order,
up to n.

## 10. Route rule and Tentacular

A stimulated type's route is the cell type carrying the largest share of its
disinhibition score (section 5). Applied to Phantom, the rule picks Scapula (CB0219,
52%). Applied to Tentacular (720575940620673985, 720575940621399899), it picks CB0786
(720575940616038294, 720575940629564688, 58% of its score).

After the Phantom verdict, Tentacular runs in the same frozen state with the same
conditions, tests and n. Its lesion cuts Tentacular to CB0786. Its selectivity step
reuses the control panel results from the Phantom runs.

## 11. Secondary analyses

All reported, none used for the verdict: left MN9 alone; the first 100 ms; any-spike
calls; the sufficiency and parallel-cut conditions; Peacock; rates and voltages along
the route; and a robustness variant. The variant changes the reset to `v = v_rst` only,
so synaptic input isn't cleared at each spike. It keeps the same biases and reruns
steps 2 and 3 on seeds 300,001 upward.

## 12. Runs already done

- The independent reviewer's pilot on 25 November 2026 used uniform excitatory
  background at three levels. It ran single 1 s trials of no stimulus, Phantom on,
  a sham, Scapula silenced and Phantom on with the Scapula cut. Its results were
  seen. This is why uniform background is not a candidate state.
- The runner checks on 25 November 2026 ran Phantom, Roundup and Peacock in the
  silent model only, plus Phantom on in the silent model for the voltage test. No
  biased or noisy state has been run.

## 13. Stage 2 will add

Which state passed and its bias values (file and hash), the calibration log, the
gate results, n from section 8, and the analysis code, tested on synthetic data.
Stage 2 is committed, tagged `phantom-stage2`, pushed and archived before the first
confirmatory Phantom run.

## 14. Before freezing

- Done 30 November 2026: values confirmed (see Key decisions).
- Done 30 November 2026: the two outdated control IDs were mapped to v783 in Colab,
  with the same step v1.0 used. oink 720575940616172033 to 720575940633571020
  (overlap 0.953); handle 720575940620527830 to 720575940634726113 (overlap 0.964).
  Both are in the v783 model file and neither was already listed, so both are kept.
  `wiring_choices.py` applies the mapping.

```python
from google.colab import userdata
from fafbseg import flywire

flywire.set_default_dataset('public')
flywire.set_chunkedgraph_secret(userdata.get('FLYWIRE_TOKEN'), overwrite=True)
flywire.update_ids([720575940616172033, 720575940620527830], timestamp='mat_783')
```

  A mapped ID that is already in its type's list, or isn't in the v783 model file,
  is dropped and reported.
- Optional, not done before the freeze: ask someone who studies this circuit whether
  a 2 Hz resting rate is plausible.

The code that adds bias, noise and starting voltages to the runner is written after
this freeze. With all three switched off it must still pass the runner check.
