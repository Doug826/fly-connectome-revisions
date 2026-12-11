# Phantom study: stage 1 outcome

Written 9 December 2026, published 11 December 2026.

Plan: `phantom/prereg/STAGE1.md`, frozen on 8 December 2026 (tag `phantom-stage1`,
DOI [10.5281/zenodo.24973937](https://doi.org/10.5281/zenodo.24973937)).

## Short answer

The pre-registered outcome is that no specified state passed calibration.
Neither the 2 Hz nor the 5 Hz resting state could be reached with the frozen
settings, so, as the plan says, the gate was not run and Phantom was not tested.
This says nothing about Phantom in a real fly. It says that this model, as
specified, cannot hold the low, steady background activity that the Phantom
question needs.

The extra tests further down are exploratory. They were chosen after seeing
results and are reported to explain why calibration failed, not as tests of the
Phantom idea.

## What the plan asked for

Give every neuron except sensory, sensory_ascending, motor and optic lobe neurons
(44,066 neurons in 8,645 cell-type groups) a constant push and weak background
noise (+1 and -1 mV kicks, each at 50 Hz). Start each neuron at a random voltage
between rest (-52 mV) and threshold (-45 mV). Tune one push per group, between 0
and 15 mV, until:

- at least 90% of pushed neurons are in groups firing within a factor of 2 of the
  target,
- the average rate of the pushed neurons is within 25% of the target,
- every push is between 0 and 15 mV.

Try 2 Hz first, then 5 Hz. If neither can be calibrated, stop and report it.

## Official result: calibration on the frozen settings

Run on 9 December 2026. The run rule
(`phantom/exploratory/FROZEN_CALIBRATION_RULE.md`, commit bb3089a) was committed
before the first trial. Code and results: commit 7ca59d7,
`phantom/calib_frozen.py`, `phantom/results/calib_frozen.json`. Each state had a
45 minute compute budget and was then checked once on 20 fresh seeds.

| | 2 Hz state | 5 Hz state |
|---|---|---|
| Neurons in groups within a factor of 2 (need 90%) | 11.7% | 78.0% |
| Average rate of pushed neurons (target band) | 8.26 Hz (1.5-2.5) | 14.26 Hz (3.75-6.25) |
| Pushes within 0-15 mV | yes | yes |
| Runaway trials in validation (above 3x target) | 15 of 20 | 0 of 20 |
| Tuning trials that ran away | 150 of 192 | 0 of 192 |
| Passed | no | no |

Seeds: tuning 4001 upward and 5001 upward, validation 4900-4919 and 5900-5919, all
inside the calibration range. Neither state converged within its budget.

At 2 Hz every trial either stayed almost silent (about 0.35 Hz) or ran away to
about 10.6 Hz. Because the push can only go up, nothing could pull a runaway
trial back down. At 5 Hz every trial sat at about 14.3 Hz, just under the 15 Hz
runaway line, with Kenyon cells at about 34 Hz and MN9 averaging about 83 spikes
per trial (both neurons together), so the gate's MN9 check would have failed as
well.

## Why it failed (exploratory)

All of these runs used calibration seeds only. None ran Phantom, Tentacular, the
controls, the sham or Scapula silencing. Everything is on branch `phantom-state`.

1. **Random starting voltages set off a runaway.** With no push, noise on and the
   frozen starting voltages, 4 of 5 seeds ran away to about 10.6 Hz. It was the
   same group of about 9,900 neurons each time, mostly Kenyon cells (KCg-m, KCab)
   and antennal lobe local neurons. It needed both the noise and the full start
   range: with the noise off, or all neurons starting at rest, or a narrower range,
   nothing happened. Commit 033600b, `phantom/results/start_voltage_diagnostics.json`.

2. **The Kenyon cell loop is a switch.** Starting at rest and allowing a push from
   -15 to +15 mV, per-group tuning reached only 77% in band, with runaways. The
   two big Kenyon cell types were either almost silent or at about 50 Hz, with no
   state in between. Real Kenyon cells fire about 0.1 Hz at rest. Commits a28a01a,
   658eb9e, 53487c5, `phantom/results/calib_feasibility.json`.

3. **Taking the Kenyon cells out nearly worked.** With all 5,177 Kenyon cells left
   unpushed and noise-free, tuning reached 88.4% in band, but 3 of 10 check trials
   ran hot and pulled the Kenyon cells back into their high state. A final attempt,
   with its rule committed before it ran (`phantom/exploratory/FINAL_TUNING_RULE.md`,
   commit 90184d5), reached 89.3% in band with an average of 1.58 Hz and no
   runaways in 20 trials. That is just short of the 90% line, so by its own rule it
   did not pass. Commits 1d9a9f8, 003416a, 5bee411, 1c20a91.

4. **MN9 bursts on its own.** In otherwise calm trials MN9 sometimes fired about
   100 spikes a second (3 of 20 trials in the final attempt), which would fail gate
   check 4. In one burst looked at in detail, almost all of MN9's drive came from
   the CB0216 pair (720575940636552805 and 720575940633316307) firing at about
   160 Hz. Roundup contributed almost nothing.
   `phantom/results/mn9_burst_note.json`.

In short, under steady background input this model tends to snap between near
silence and runaway, with no stable low-rate state in between. It has no
adaptation and nothing that limits total activity, and strong excitatory loops
such as the Kenyon cells and CB0216 can lock on. When the network was calm,
Scapula did rest at about 1-2 Hz, which is the kind of state the Phantom route
needs, but the model would not hold it reliably.

## What this does and does not show

- It does not show that Phantom fails to act through Scapula. That question was
  never tested.
- It does show that the original model cannot be given the resting activity the
  Phantom idea depends on, at least not by a constant push and weak noise.
- The runner itself is not the cause. It still matches the authors' code spike for
  spike (15 of 15 comparisons, with and without the push term).

## What comes next (exploratory)

Further changes will be tried later and labelled as exploratory, starting with the
CB0216 loop onto MN9 and the remaining groups that fall silent. If a change ever
gives a stable resting state, it will be written up as a new dated amendment
before Phantom is tested, and Phantom will then be tested on fresh seeds.

## Notes

- v1.0 and the stage 1 plan were not changed.
- The noise generator draws its timing in blocks sized by the trial length, so the
  same seed gives different noise at 1.5 s and 3 s. All runs here used 1.5 s
  trials except one 3 s diagnostic.
- Tuning method details for each run (gain, back-off, rounds) are in the results
  files and rule files listed above.
