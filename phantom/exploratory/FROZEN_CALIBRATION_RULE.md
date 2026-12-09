# Frozen calibration run rule

Date: 9 December 2026.

This run applies the frozen stage 1 calibration of phantom/prereg/STAGE1.md
(sections 3, 4 and 9) with the settings below and NO changes. It is written down
and committed before any simulation of this run. phantom/prereg/ is not edited.
Its purpose is to record the official stage 1 calibration outcome. It is not a
search for a state that passes.

Script: phantom/calib_frozen.py. Outputs: phantom/results/calib_frozen.json,
phantom/results/calib_frozen_2Hz_bias.npy, phantom/results/calib_frozen_5Hz_bias.npy
and phantom/results/calib_frozen_progress.log (saved after every round, so a
restart resumes; settings are not changed on a restart).

## 1. Frozen settings (from STAGE1.md, used exactly)

- Biased set: all neurons except super_class sensory, sensory_ascending, motor and
  optic: 44,066 neurons in 8,645 groups, Kenyon cells INCLUDED (state.biased_neurons).
- Starting voltage of every neuron: uniform -52 to -45 mV from default_rng([seed, 0])
  (state.starting_voltages).
- Noise: +1 mV and -1 mV kicks, each at 50 Hz, on every biased neuron, from
  default_rng([seed, 1]) (state.noise_events). No noise on other neurons.
- Bias: one per group, limits 0 to 15 mV (no negative values).
- No stimulus. No Phantom, Tentacular, control, sham or Scapula-silenced runs. The
  gate is NOT run.
- Trials are 1.5 s; rates are measured from 0.5 s to 1.5 s.
- Calibration definition, per state, ALL of: (1) at least 90% of biased neurons are
  in groups whose mean rate is within a factor of 2 of the target (1-4 Hz for 2 Hz;
  2.5-10 Hz for 5 Hz); (2) the mean rate of all biased neurons is within 25% of the
  target (1.5-2.5 Hz; 3.75-6.25 Hz); (3) every bias is in [0, 15] mV.
- Candidates in order: the 2 Hz state, then the 5 Hz state.
- Runaway line, for reporting only: mean biased rate in 0.5-1.5 s above 3 x target
  (6 Hz for 2 Hz; 15 Hz for 5 Hz). It is not part of the calibration definition.

## 2. Method choices (allowed by STAGE1 section 3)

- Starting biases: 0 mV for every group (for the 5 Hz state too).
- 8 trials per round, each on a fresh tuning seed, in order.
- Damped update: for each group, r = mean rate over the non-runaway trials of the
  round; delta = gain * (ln(target) - ln(r + eps)) mV, with eps = 0.125 x target
  (0.25 Hz for 2 Hz; 0.625 Hz for 5 Hz), clipped to +/- 1.0 mV. If fewer than 2
  trials of the round are non-runaway, delta = 0 for every group that round.
- Gain starts at 0.3; after a round with any runaway it is multiplied by 0.8 (not
  below 0.1); after a round with none by 1.05 (not above 0.5).
- Runaway back-off: for EACH runaway trial, every group whose mean rate in that
  trial exceeded 3 x target AND that is mainly excitatory (at least half of its
  neurons have a summed outgoing weight, Excitatory x Connectivity, of zero or more)
  is lowered by a further 0.5 mV (added to delta). Groups lowered are recorded.
- After the update, biases are clipped to [0, 15] mV.
- No other method change is allowed during the run.

## 3. Budget, seeds and validation

- 45 minutes of compute per target state (tuning plus validation, wall time of the
  state's rounds and validation, summed over restarts; the one-off network build is
  not counted and is logged). 2 Hz first, then 5 Hz.
- Tuning seeds: 4001 upward (2 Hz) and 5001 upward (5 Hz), 8 per round.
- Validation: ONE per state, on fresh seeds 4900-4919 (2 Hz) and 5900-5919 (5 Hz),
  never used for tuning. It is run on the bias set of a round, whichever comes first:
  a. a round of 8 trials meets the definition (group rates averaged over its 8
     trials) with no runaway trial: the biases used in that round (before its
     update) are validated;
  b. before a new round would start, about 40 minutes of that state's budget are
     used: the latest biases are validated.
  No tuning after the validation.
- A state PASSES only if its 20 validation trials meet the definition (group rates
  averaged over the 20 trials; all three numbers). The runaway count of the
  validation is reported, not used for pass or fail.
- If a state passes: STOP and report. Do not run the 5 Hz state after a 2 Hz pass,
  and do not run the gate (the gate is run later by the main session with the
  user's approval).
- If neither state passes, the pre-registered outcome is that no specified state
  passed (STAGE1 section 3).

## 4. Logged for every trial

Seed, mean biased rate in 0.5-1.5 s, runaway yes or no (all tuning and validation
trials). For each validation trial also: number of biased neurons spiking, Kenyon
cell mean rate, and spikes in 0.5-1.5 s of Scapula (720575940626826288,
720575940624600840), Roundup (720575940607272649, 720575940623211725) and MN9
(720575940660219265, 720575940618238523). Information only.
