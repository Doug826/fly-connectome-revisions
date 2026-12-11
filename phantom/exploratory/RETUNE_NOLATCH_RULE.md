# No-latch retune rule (exploratory)

Date: 11 December 2026.

This is EXPLORATORY extra work. The pre-registered stage 1 study has already
reported its outcome (phantom/STAGE1_OUTCOME.md: no resting state could be
calibrated on the frozen settings), and nothing here changes that outcome or
phantom/prereg/ (frozen). The question was chosen AFTER seeing earlier results
(calib_final.json and explore_cb0216.json): does a 2 Hz resting state become
reachable once the bistable parts of the network (Kenyon cells and strongly
reciprocal excitatory pairs, such as the CB0216 latch) are left out of bias and
noise? This file is written down and committed before any simulation of this
attempt runs, and it is then followed exactly.

Script: phantom/exploratory/calib_nolatch.py. Outputs:
phantom/results/explore_calib_nolatch.json, explore_calib_nolatch_bias.npy and
explore_calib_nolatch_progress.log (saved after every round, so a restart
resumes). The json "note" field marks the run as exploratory.

## 1. Conditions

- Every neuron starts at rest, -52 mV.
- Left out of bias and noise (like the optic lobe):
  a. all Kenyon cells (annotation cell_type starting "KC", 5,177 neurons);
  b. all neurons in strongly reciprocal excitatory pairs exactly as defined in
     phantom/exploratory/explore_cb0216.py (wiring stage): pairs of neurons
     whose summed directed weights (Excitatory x Connectivity) are both at
     least 102, in both directions. The list is the one saved in
     phantom/results/explore_cb0216.json (93 pairs, 87 distinct neurons). Two
     of the 87 (the MeMe_e12 pair, super_class optic) are already unbiased, so
     85 neurons leave the biased set. By group (cell type) they are:
     lLN1_bc 23; lLN2F_a 4; lLN2X03 4; lLN2X05 4; lLN2T_c 4; lLN2X04 4;
     lLN2T_e 3; CB0216 2; VL2a_adPN 2; PS061 2; MBON26 2; VP2_adPN 2;
     AVLP370a 2; AVLP370b 2; v2LN30 2; LT1a 2; LT1b 2; DP1m_adPN 2;
     DP1l_adPN 2; CB0910 2; CB0756 2; VA6_adPN 2; VA2_adPN 1; VL2p_adPN 1;
     LHPV6c1 1; lLN2T_b 1; CB4055 1; DC1_adPN 1; DNg16 1; LHAV3e3a 1;
     CB0202 1 (total 85).
- Biased set: the biased neurons of state.biased_neurons (STAGE1 section 3,
  44,066 neurons) minus a and b: 38,804 neurons in 8,615 groups. Nineteen
  groups vanish because all their biased neurons are removed: AVLP370a,
  AVLP370b, CB0216, CB0756, CB0910, DP1l_adPN, DP1m_adPN, LT1a, LT1b, MBON26,
  PS061, VA6_adPN, VL2a_adPN, VP2_adPN, lLN2F_a, lLN2T_c, lLN2X04, lLN2X05,
  v2LN30. Group order: numpy.unique of the group labels of this biased set.
- Noise: +1 mV and -1 mV kicks, each at 50 Hz (state.noise_events), on every
  biased neuron and on no other neuron.
- One bias per group, kept in [-15, 15] mV.
- No stimulus. Only no-stimulus trials: no Phantom, Tentacular, control, sham
  or Scapula-silenced runs.
- Trials are 1.5 s; rates are measured from 0.5 s to 1.5 s.
- A trial runs away if the mean rate of the biased neurons in 0.5-1.5 s is
  above 6 Hz.

## 2. Method (as phantom/exploratory/FINAL_TUNING_RULE.md section 2)

- Warm start: group biases from phantom/results/calib_final_bias.npy (its
  group order is numpy.unique of the group labels of the biased set without
  Kenyon cells, 8,634 groups). Each remaining group keeps its value; the 19
  groups that no longer exist are dropped.
- 8 trials per round, each on a fresh tuning seed.
- Damped update toward 2 Hz. For each group, r = its mean rate over the
  non-runaway trials of the round; delta = gain * (ln 2 - ln(r + 0.25)) mV,
  clipped to +/- 0.75 mV. If fewer than 2 trials of the round are
  non-runaway, delta = 0 for every group this round.
- Gain: starts at 0.2. After a round with any runaway it is multiplied by 0.8
  (not below 0.1); after a round with none it is multiplied by 1.05 (not above
  0.3).
- Runaway back-off: for EACH runaway trial, every group whose mean rate in that
  trial exceeded 6 Hz AND that is mainly excitatory (at least half of its
  neurons have a summed outgoing weight, Excitatory x Connectivity, of zero or
  more) is lowered by a further 0.5 mV (added to delta). The groups lowered
  are recorded in the round log.
- After the update, biases are clipped to [-15, 15] mV.
- No other method change is allowed during the run. Settings are not changed
  on a restart.
- The only additions to the calib_final machinery: the smaller biased and
  noise set above, and a voltage recording (StateMonitor, record only; it does
  not change the dynamics) of the Scapula, Roundup, CB0493 and DNge080
  neurons for the information in section 6. runner.py and state.py are not
  changed.

## 3. Budget and when to validate

- At most 90 minutes of compute in total, tuning plus validation, measured as
  wall time of calib_nolatch.py from its start (network build included),
  summed over restarts.
- Validation is run exactly once, on the bias set of a round, in one of two
  cases, whichever comes first:
  a. converged: a round's 8 trials together meet the pass definition below
     with no runaway (group rates averaged over all 8 trials). The biases used
     in that round (before its update) are validated;
  b. budget: before a new round would start, the elapsed time is over 80
     minutes. The latest biases are validated.
- No tuning after the validation.

## 4. Seeds

- Tuning seeds: 6001 upward, 8 per round, in order.
- Validation seeds: 6900-6919 (20 trials), never used for tuning.

## 5. Pass

On the 20 validation trials (group rates averaged over all 20 trials), ALL of:

1. at least 90% of biased neurons are in groups whose mean rate is 1-4 Hz;
2. the mean rate of the biased neurons is 1.5-2.5 Hz;
3. every bias is within [-15, 15] mV;
4. at most 1 of the 20 trials runs away (mean biased rate in 0.5-1.5 s above
   6 Hz).

If it passes, the result goes to Doug as the basis of a possible stage 2
amendment. If not, report how close it got. Either way it is exploratory and
is not the calibrated state of STAGE1.md.

## 6. Recorded for information only (NOT part of the pass mark)

These are information for a possible later amendment, not a gate. From the 20
validation trials (no-stimulus trials only):

- MN9 (720575940660219265, 720575940618238523): summed left plus right spikes
  per trial in 0.5-1.5 s, their mean, and how many trials exceed 4 (2 x the
  2 Hz target, as in gate check 4).
- Scapula (720575940626826288, 720575940624600840), Roundup
  (720575940607272649, 720575940623211725), CB0493 (720575940621261296,
  720575940632252743) and DNge080 (720575940609407939, 720575940627847752):
  mean rate (Hz, 0.5-1.5 s) of each neuron, and its mean membrane voltage in
  0.5-1.5 s relative to threshold (v - (-45 mV)).
- Per trial: mean biased rate, runaway yes/no, Kenyon cell mean rate, mean
  rate of the 85 removed latch neurons.
