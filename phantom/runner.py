"""Runner for the Phantom experiment.

Builds the Shiu et al. (2024) whole-brain leaky integrate-and-fire model once,
with the same equations, parameters and integration method as the authors'
model.py at commit 91bdd1e, and adds what the Phantom study needs:

- input spikes given as saved event times, so every condition of a trial can
  replay exactly the same input;
- a refractory period set per neuron, kept identical within each paired
  comparison;
- removable connections (weights set to zero for chosen pre/post pairs, or
  for all outputs of a neuron, as the authors' silence() does);
- membrane voltage recording for chosen neurons;
- optional starting voltages and an optional constant bias per neuron (off by
  default; used later for the circuit state);
- optional background noise: +1 mV and -1 mV voltage kicks delivered from
  saved event lists (off by default; STAGE1.md section 3). The events are
  made in numpy by phantom/state.py, not by Brian's random number generator.

The network is built once and restored before every trial, which is much
faster than rebuilding it for each trial as the authors' run_exp does.
"""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from brian2 import (
    NeuronGroup, Synapses, SpikeGeneratorGroup, SpikeMonitor, StateMonitor,
    Network, defaultclock, mV, ms, second, volt,
)

# Same values as default_params in the authors' model.py (commit 91bdd1e).
PARAMS = {
    'v_0': -52 * mV,
    'v_rst': -52 * mV,
    'v_th': -45 * mV,
    't_mbr': 20 * ms,
    'tau': 5 * ms,
    't_rfc': 2.2 * ms,
    't_dly': 1.8 * ms,
    'w_syn': 0.275 * mV,
    'f_poi': 250,
}

# The authors' equations, unchanged.
EQS = '''
dv/dt = (v_0 - v + g) / t_mbr : volt (unless refractory)
dg/dt = -g / tau               : volt (unless refractory)
rfc                            : second
'''

# The same equations with a constant bias term, for the circuit-state work.
EQS_BIAS = '''
dv/dt = (v_0 - v + g + bias) / t_mbr : volt (unless refractory)
dg/dt = -g / tau                      : volt (unless refractory)
rfc                                   : second
bias                                  : volt
'''

EQ_TH = 'v > v_th'
EQ_RST = 'v = v_rst; w = 0; g = 0 * mV'  # copied from the authors' code


@dataclass
class Trial:
    """One trial: input events plus the settings that may differ by condition.

    input_ids / input_times: the FlyWire ID and time (s) of each input event.
        Each event adds w_syn * f_poi to v, like one event of the authors'
        PoissonInput. Every ID must be in the runner's input pool.
    zero_rfc_ids: neurons whose refractory period is 0 ms for this trial, as
        the authors' stimulation helper sets for its targets.
    cut_pairs: (pre, post) FlyWire ID pairs whose synapses are set to 0.
    silence_ids: neurons whose outgoing synapses are all set to 0.
    v_start: optional dict {FlyWire ID: starting voltage in volts}, or (added
        for the circuit state) a numpy array of starting voltages in volts for
        every neuron, in the order of the completeness file (Runner.ids).
    noise_channels / noise_steps: background noise events (added for the
        circuit state; only allowed when the runner was built with noise_ids).
        Channel c < n gives a +1 mV kick to noise_ids[c]; channel n + c gives a
        -1 mV kick to noise_ids[c] (n = len(noise_ids)). noise_steps are
        integer time steps; the kick lands at time step * dt.
    """
    input_ids: list = field(default_factory=list)
    input_times: list = field(default_factory=list)
    zero_rfc_ids: list = field(default_factory=list)
    cut_pairs: list = field(default_factory=list)
    silence_ids: list = field(default_factory=list)
    v_start: dict = field(default_factory=dict)
    noise_channels: list = field(default_factory=list)
    noise_steps: list = field(default_factory=list)


class Runner:
    """Build once, then run many trials with run(trial, duration)."""

    def __init__(self, path_comp, path_con, input_pool_ids, record_v_ids=(),
                 bias=False, dt=0.1 * ms, noise_ids=None):
        defaultclock.dt = dt
        self.dt = float(dt)

        df_comp = pd.read_csv(path_comp, index_col=0)
        df_con = pd.read_parquet(path_con)
        self.ids = np.asarray(df_comp.index, dtype=np.int64)
        self.idx = {int(f): i for i, f in enumerate(self.ids)}
        self.pre = df_con['Presynaptic_Index'].to_numpy()
        self.post = df_con['Postsynaptic_Index'].to_numpy()
        w_volts = df_con['Excitatory x Connectivity'].to_numpy() * float(PARAMS['w_syn'])

        # Neurons and recurrent synapses, as in the authors' create_model().
        self.neu = NeuronGroup(
            N=len(df_comp), model=EQS_BIAS if bias else EQS, method='linear',
            threshold=EQ_TH, reset=EQ_RST, refractory='rfc',
            name='neurons', namespace=PARAMS,
        )
        self.neu.v = PARAMS['v_0']
        self.neu.g = 0
        self.neu.rfc = PARAMS['t_rfc']
        self.syn = Synapses(self.neu, self.neu, 'w : volt', on_pre='g += w',
                            delay=PARAMS['t_dly'], name='synapses')
        self.syn.connect(i=self.pre, j=self.post)
        self.syn.w[:] = w_volts * volt
        # Synapse k must be row k of the connectivity table for cuts to be right.
        assert np.array_equal(np.asarray(self.syn.i[:]), self.pre)
        assert np.array_equal(np.asarray(self.syn.j[:]), self.post)

        # Inputs: one generator channel per neuron that may ever be stimulated.
        self.pool = [int(f) for f in input_pool_ids]
        self.channel = {f: k for k, f in enumerate(self.pool)}
        self.gen = SpikeGeneratorGroup(len(self.pool), np.array([], dtype=int),
                                       np.array([]) * second, name='input_events')
        self.inp = Synapses(self.gen, self.neu, 'w_in : volt', on_pre='v += w_in',
                            name='input_synapses')
        self.inp.connect(i=np.arange(len(self.pool)),
                         j=np.array([self.idx[f] for f in self.pool]))
        self.inp.w_in = PARAMS['w_syn'] * PARAMS['f_poi']

        self.spk = SpikeMonitor(self.neu, name='spikes')
        objs = [self.neu, self.syn, self.gen, self.inp, self.spk]

        # Background noise (circuit state, STAGE1.md section 3). Off unless
        # noise_ids is given; with it off nothing below is created, so the
        # network is exactly the one checked against the authors' code.
        # Two generator channels per noisy neuron (one per sign), so a +1 mV
        # and a -1 mV kick can land on the same neuron in the same step. A kick
        # adds directly to v, like the input path above.
        self.noise_ids = None
        if noise_ids is not None:
            self.noise_ids = np.asarray(noise_ids, dtype=np.int64)
            n = len(self.noise_ids)
            tgt = np.array([self.idx[int(f)] for f in self.noise_ids])
            self.noise_gen = SpikeGeneratorGroup(2 * n, np.array([], dtype=int),
                                                 np.array([]) * second,
                                                 name='noise_events')
            self.noise_syn = Synapses(self.noise_gen, self.neu, 'w_n : volt',
                                      on_pre='v += w_n', name='noise_synapses')
            self.noise_syn.connect(i=np.arange(2 * n), j=np.concatenate([tgt, tgt]))
            assert np.array_equal(np.asarray(self.noise_syn.i[:]), np.arange(2 * n))
            self.noise_syn.w_n = np.concatenate([np.full(n, 1e-3), np.full(n, -1e-3)]) * volt
            objs += [self.noise_gen, self.noise_syn]
        self.record_v_ids = [int(f) for f in record_v_ids]
        self.vmon = None
        if self.record_v_ids:
            self.vmon = StateMonitor(self.neu, 'v', name='voltages',
                                     record=[self.idx[f] for f in self.record_v_ids])
            objs.append(self.vmon)
        self.net = Network(*objs)
        self.net.store('built')

    def set_bias(self, bias_volts):
        """Set the per-neuron bias (array in volts) and make it part of the
        stored starting state, so every later trial starts from it."""
        self.net.restore('built')
        self.neu.bias = np.asarray(bias_volts) * volt
        self.net.store('built')

    def run(self, trial, duration):
        """Run one trial and return (spikes, voltages).

        spikes: DataFrame with columns flywire_id, step (integer time step) and t (s).
        voltages: DataFrame (time x recorded neuron) in volts, or None.
        """
        self.net.restore('built')

        for f in trial.zero_rfc_ids:
            self.neu.rfc[self.idx[int(f)]] = 0 * ms
        if isinstance(trial.v_start, np.ndarray):
            # Circuit state: one voltage per neuron, in Runner.ids order.
            assert trial.v_start.shape == self.ids.shape
            self.neu.v[:] = trial.v_start * volt
        else:
            for f, v in trial.v_start.items():
                self.neu.v[self.idx[int(f)]] = v * volt
        if trial.silence_ids:
            rows = np.isin(self.pre, [self.idx[int(f)] for f in trial.silence_ids])
            self.syn.w[np.flatnonzero(rows)] = 0 * volt
        for pre_id, post_id in trial.cut_pairs:
            rows = (self.pre == self.idx[int(pre_id)]) & (self.post == self.idx[int(post_id)])
            self.syn.w[np.flatnonzero(rows)] = 0 * volt

        if len(trial.input_ids):
            ch = np.array([self.channel[int(f)] for f in trial.input_ids])
            t = np.asarray(trial.input_times, dtype=float)
            order = np.lexsort((ch, t))
            self.gen.set_spikes(ch[order], t[order] * second)
        else:
            self.gen.set_spikes(np.array([], dtype=int), np.array([]) * second)

        # Background noise events (circuit state only).
        if self.noise_ids is not None:
            ch = np.asarray(trial.noise_channels, dtype=np.int64)
            st = np.asarray(trial.noise_steps, dtype=np.int64)
            order = np.lexsort((ch, st))
            self.noise_gen.set_spikes(ch[order], st[order] * self.dt * second)
        elif len(trial.noise_channels):
            raise ValueError('trial has noise events but the runner was built without noise_ids')

        self.net.run(duration)

        i = np.asarray(self.spk.i[:])
        t = np.asarray(self.spk.t[:] / second)
        spikes = pd.DataFrame({
            'flywire_id': self.ids[i],
            'step': np.rint(t / self.dt).astype(np.int64),
            't': t,
        })
        voltages = None
        if self.vmon is not None:
            voltages = pd.DataFrame(np.asarray(self.vmon.v[:] / volt).T,
                                    index=np.asarray(self.vmon.t[:] / second),
                                    columns=self.record_v_ids)
        return spikes, voltages
