# Phantom study: runner (phase 1)

The Stage 1 plan was pre-registered before calibration and confirmatory runs, with earlier pilot and runner checks disclosed in the plan. [Archived plan](https://doi.org/10.5281/zenodo.24973937)

Stage 1 outcome: no resting state could be calibrated, so Phantom was not tested. [Archived outcome](https://doi.org/10.5281/zenodo.25092009)

Amendment 1: openly listed changes to the resting state and one gate check, registered before the gate was run. [Archived amendment](https://doi.org/10.5281/zenodo.25093506)

Gate outcome: the amended resting state failed the pre-registered gate. 6 of 100 trials ran away, against a limit of 5, and silencing Scapula raised MN9 by only 0.7 spikes. The study stops here, and Phantom was not tested. [Archived gate outcome](https://doi.org/10.5281/zenodo.25189364)

I am testing whether Phantom raises MN9 activity through Scapula when the circuit is in a state where that route can work. This first phase adds a runner for the paired experiments and checks it against the authors' model.

## Runner and checks

`runner.py` builds the Shiu et al. (2024) model once, using the equations and parameters at commit 91bdd1e. Trials replay saved input events. The runner supports per-neuron refractory periods, silencing, selected connection cuts, voltage recording, starting voltages and a per-neuron bias.

`check_runner.py` compares every network spike with the authors' `run_trial()`, using the same seed and input events. `check_voltage.py` records Scapula's voltage with Phantom off and on in the silent model.

## Results so far (25 November 2026, Brian2 2.11.0, v783)

The runner check passed all 15 comparisons: Phantom, Roundup and Peacock at 50 Hz with seeds 101 to 103, plus Roundup with its 3 busiest downstream neurons silenced through both `silence_ids` and cuts to every outgoing pair. Every comparison matched spike for spike, including a Peacock trial with 210,054 spikes across 8,415 neurons. With the bias term present and set to zero, the runner also matched exactly at seed 102. The records are `results/runner_check.json` and `results/runner_check_bias.json`.

With Phantom on, 90 input events in 1 s lowered Scapula's mean voltage by 7.4 mV on the right and 3.8 mV on the left. Neither Scapula neuron spiked. Roundup was unchanged because a silent Scapula released nothing. This checks the voltage recording and the effect required by the model equations. The record is `results/voltage_check.json`.

After the initial build, a 1 s silent trial took about 5 s on a 2-CPU machine. The authors' code, which rebuilds the network for each trial, took 6 to 16 s.

In v1.0, 27 of 30 Peacock trials had 4,000 to 8,600 spikes; the other 3 reached 280,000 to 400,000. The earlier figure of about 8,700 active neurons per trial came from those three runaway trials. A typical trial involved a few hundred to about a thousand neurons.

## Run the checks

The checks require the authors' repository at commit 91bdd1e, including `model.py` and the v783 files:

    git clone https://github.com/philshiu/Drosophila_brain_model
    git -C Drosophila_brain_model checkout 91bdd1e
    pip install brian2==2.11.0 pandas pyarrow cython

    python phantom/check_runner.py --authors-repo Drosophila_brain_model \
        --comp Drosophila_brain_model/Completeness_783.csv \
        --con Drosophila_brain_model/Connectivity_783.parquet

    python phantom/check_voltage.py \
        --comp Drosophila_brain_model/Completeness_783.csv \
        --con Drosophila_brain_model/Connectivity_783.parquet

`check_runner.py` takes about 5 minutes for 3 seeds and prints `ALL IDENTICAL` when every comparison matches.

## Circuit state (bias, noise, starting voltages)

`state.py` implements STAGE1.md sections 3 and 9: the biased set and calibration groups (44,066 neurons in 8,645 groups; the 14 biased neurons missing from the annotations are kept as biased, each in its own group, as in `wiring_choices.py`), starting voltages from `default_rng([seed, 0])`, background noise events from `default_rng([seed, 1])` and 50 Hz input trains from `default_rng([seed, 2, ID mod 2^32])`. Poisson streams are made per 0.1 ms step with probability rate x dt, like Brian's `PoissonInput`; an event at step k lands at time k x dt. Input trains run from 0.5 s to 1.5 s (section 5). The runner takes the noise events through a second spike generator (`Runner(..., noise_ids=...)`, off by default) whose synapses add +1 mV or -1 mV to v.

With the state code added, `check_runner.py` still gives 15 of 15 identical, with and without the bias term (`results/runner_check_after_state.json`, `results/runner_check_bias_after_state.json`). `check_state.py` checks the helpers and the noise path (`results/state_check.json`):

    python phantom/check_state.py --comp Drosophila_brain_model/Completeness_783.csv \
        --con Drosophila_brain_model/Connectivity_783.parquet \
        --annot PATH/Supplemental_file1_neuron_annotations.tsv
