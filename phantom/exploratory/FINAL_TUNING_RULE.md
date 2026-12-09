# Final tuning rule (exploratory)

Date: 9 December 2026.

This is the LAST tuning attempt before the pre-registered stage 1 outcome is
reported. It is written down and committed before any simulation of this attempt
runs, and it is then followed exactly. Nothing below changes
phantom/prereg/ (frozen). The attempt is exploratory: it uses calibration seeds
only and tests whether a resting state can be calibrated at all under a proposed
amendment to STAGE1.md section 3 (rest start, Kenyon cells unbiased, biases
allowed down to -15 mV).

Script: phantom/calib_final.py. Outputs: phantom/results/calib_final.json,
phantom/results/calib_final_bias.npy, phantom/results/calib_final_progress.log
(saved after every round, so a restart resumes).

## 1. Conditions

- Every neuron starts at rest, -52 mV.
- Biased set: the biased neurons of state.biased_neurons (STAGE1 section 3)
  minus the Kenyon cells (annotation cell_type starting "KC", 5,177 neurons).
  This leaves 38,889 biased neurons in 8,634 groups. Kenyon cells get no bias
  and no noise.
- Noise: +1 mV and -1 mV kicks, each at 50 Hz (state.noise_events), on every
  biased neuron and on no other neuron.
- One bias per group, kept in [-15, 15] mV.
- No stimulus. No Phantom, Tentacular, control, sham or Scapula-silenced runs.
- Trials are 1.5 s; rates are measured from 0.5 s to 1.5 s.
- A trial runs away if the mean rate of the biased neurons in 0.5-1.5 s is
  above 6 Hz (3 x the 2 Hz target, as in the gate of STAGE1 section 4).

## 2. Method (calibration-method choices, allowed by STAGE1 section 3)

- Warm start: group biases from phantom/results/calib_feasibility_nokc_bias.npy
  (same group order: numpy.unique of the group labels of the biased set).
- 8 trials per round, each on a fresh tuning seed.
- Damped update toward 2 Hz. For each group, r = its mean rate over the
  non-runaway trials of the round; delta = gain * (ln 2 - ln(r + 0.25)) mV,
  clipped to +/- 0.75 mV. If fewer than 2 trials of the round are
  non-runaway, delta = 0 for every group this round.
- Gain: starts at 0.2. After a round with any runaway it is multiplied by 0.8
  (not below 0.1); after a round with none it is multiplied by 1.05 (not above
  0.3).
- Runaway back-off: for EACH runaway trial, every group whose mean rate in that
  trial exceeded 6 Hz (3 x target) AND that is mainly excitatory (at least half
  of its neurons have a summed outgoing weight, Excitatory x Connectivity, of
  zero or more) is lowered by a further 0.5 mV (added to delta). The groups
  lowered are recorded in the round log.
- After the update, biases are clipped to [-15, 15] mV.
- No other method change is allowed during the run. Settings are not changed
  on a restart.

## 3. Budget and when to validate

- At most 90 minutes of compute in total, tuning plus validation, measured as
  wall time of calib_final.py from its start (network build included), summed
  over restarts.
- Validation is run exactly once, on the bias set of a round, in one of two
  cases, whichever comes first:
  a. converged: a round's 8 trials together meet the success definition below
     with no runaway (group rates averaged over all 8 trials). The biases used
     in that round (before its update) are validated;
  b. budget: before a new round would start, the elapsed time is over 80
     minutes. The latest biases are validated.
- No tuning after the validation.

## 4. Seeds

- Tuning seeds: 3001 upward, 8 per round, in order.
- Validation seeds: 3900-3919 (20 trials), never used for tuning (tuning stops
  before seed 3900 is reached; at most about 45 rounds fit the budget).

## 5. Success

On the 20 validation trials (group rates averaged over all 20 trials), ALL of:

1. at least 90% of biased neurons are in groups whose mean rate is 1-4 Hz;
2. the mean rate of the biased neurons is 1.5-2.5 Hz;
3. every bias is within [-15, 15] mV;
4. at most 1 of the 20 trials runs away (matching the gate's 5 in 100).

If success: the result goes to Doug as the basis of an amendment (note that
negative biases would also need the amendment, since STAGE1 section 3 allows
0 to 15 mV). If not: stop. The main result is then that no state could be
calibrated, as pre-registered.

## 6. Reported for information only (not part of success)

Per validation trial: mean biased rate, runaway yes/no, Kenyon cell mean rate,
and spikes in 0.5-1.5 s of Scapula (720575940626826288, 720575940624600840),
Roundup (720575940607272649, 720575940623211725) and MN9 (720575940660219265,
720575940618238523). Separately, one extra trial (seed 2992 under
calib_feasibility_nokc_bias.npy, the same conditions) to list the presynaptic
neurons and cell types that drove the earlier MN9 burst, saved to
phantom/results/mn9_burst_note.json.
