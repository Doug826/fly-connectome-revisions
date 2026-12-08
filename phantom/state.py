"""Circuit-state helpers for the Phantom study (STAGE1.md sections 3, 5 and 9).

Everything random in a trial comes from numpy's default_rng, one stream per use,
so every condition of a trial sees the same starting voltages and background
noise, and a neuron stimulated in two conditions gets the same input train:

- [seed, 0]: starting voltages, uniform between -52 and -45 mV, every neuron,
  in the order of Completeness_783.csv (Runner.ids);
- [seed, 1]: background noise events, +1 mV and -1 mV kicks at 50 Hz each, on
  every biased neuron;
- [seed, 2, FlyWire ID mod 2**32]: the 50 Hz input train of a stimulated neuron.

Poisson streams are made the same way as Brian2's PoissonInput, which the
authors use for stimulation: at each time step of length dt an event happens
with probability rate * dt (0.005 for 50 Hz at 0.1 ms), independently. Events
are drawn as geometric gaps between event steps, which gives exactly that
Bernoulli process. An event at step k is delivered at time k * dt, the same
step in which a PoissonInput event would land (see check_runner.py: an event
at step k gives a spike of a 0 ms refractory neuron at step k + 1).

The biased set and calibration groups mirror section 6 of
phantom/prereg/wiring_choices.py (not imported, since that script runs as a
whole; the logic is copied line for line).
"""

import numpy as np
import pandas as pd

NO_BIAS = ['sensory', 'sensory_ascending', 'motor', 'optic']  # STAGE1.md section 3
V_START_LOW = -52e-3   # volts
V_START_HIGH = -45e-3  # volts
NOISE_RATE = 50.0      # Hz, for each sign
NOISE_KICK = 1e-3      # volts (the sign comes from the runner's channel)
STIM_RATE = 50.0       # Hz
STIM_START = 0.5       # s, after the warm-up (STAGE1.md section 5)
STIM_STOP = 1.5        # s, 1 s of input
DT = 1e-4              # s, the authors' 0.1 ms step


def neuron_order(path_comp):
    """FlyWire IDs in the order of the completeness file (= Runner.ids)."""
    return np.asarray(pd.read_csv(path_comp, index_col=0).index, dtype=np.int64)


def biased_neurons(path_comp, path_annot):
    """Biased neurons and their calibration groups.

    Returns a dict:
      ids: FlyWire IDs of biased neurons, in completeness-file order;
      groups: pandas Series (index = those IDs) of group labels: cell_type,
          else hemibrain_type, else 'untyped_<ID>' (the neuron alone);
      n_missing_annotation: biased neurons with no row in the annotations.
          Their super_class is unknown, so it is not one of the excluded
          classes and they are biased, each in its own group (this is what
          wiring_choices.py does);
      n_untyped: biased neurons that form their own group.
    """
    comp = pd.read_csv(path_comp, index_col=0)
    ann = pd.read_csv(path_annot, sep='\t', low_memory=False).set_index('root_id')
    ctype = ann['cell_type'].fillna(ann['hemibrain_type'])

    def type_of(f):
        t = ctype.get(f, np.nan)
        return str(t) if isinstance(t, str) else f'untyped_{f}'

    sc = ann['super_class'].reindex(comp.index)
    no_bias = sc.isin(NO_BIAS)
    ids = np.asarray(comp.index[~no_bias.values], dtype=np.int64)
    groups = pd.Series([type_of(int(f)) for f in ids], index=ids, name='group')
    missing = ~pd.Index(ids).isin(ann.index)
    return {
        'ids': ids,
        'groups': groups,
        'n_missing_annotation': int(missing.sum()),
        'n_untyped': int(groups.str.startswith('untyped_').sum()),
    }


def starting_voltages(seed, n_neurons):
    """Starting voltage (volts) of every neuron, in completeness-file order.

    Uniform between -52 and -45 mV from default_rng([seed, 0]). The array can
    be passed directly as Trial.v_start.
    """
    rng = np.random.default_rng([seed, 0])
    return rng.uniform(V_START_LOW, V_START_HIGH, size=n_neurons)


def as_v_start_dict(ids, v):
    """The same voltages as a {FlyWire ID: volts} dict (Trial.v_start form)."""
    return {int(f): float(x) for f, x in zip(ids, v)}


def poisson_steps(rng, n_channels, start_step, stop_step, rate, dt=DT):
    """Independent Bernoulli(rate * dt) event steps in [start_step, stop_step)
    for each of n_channels channels.

    Returns (channels, steps), both int64, sorted by channel then step. A
    channel never has two events in the same step, as with PoissonInput.
    """
    p = rate * dt
    n_steps = stop_step - start_step
    if n_channels == 0 or n_steps <= 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    mean = n_steps * p
    block = int(mean + 10 * np.sqrt(mean) + 50)
    pos = np.full((n_channels, 1), start_step - 1, dtype=np.int64)
    chunks = []
    # Draw blocks of gaps for all channels until every channel has passed the
    # end; normally a single block is enough. The draw order depends only on
    # the arguments, so the result is fixed by the generator's seed.
    while True:
        gaps = rng.geometric(p, size=(n_channels, block)).astype(np.int64)
        cum = pos + np.cumsum(gaps, axis=1)
        chunks.append(cum)
        pos = cum[:, -1:]
        if pos.min() >= stop_step:
            break
    allpos = np.concatenate(chunks, axis=1)
    keep = allpos < stop_step
    channels = np.broadcast_to(np.arange(n_channels, dtype=np.int64)[:, None],
                               allpos.shape)[keep]
    return channels, allpos[keep]


def noise_events(seed, n_biased, duration, dt=DT, rate=NOISE_RATE):
    """Background noise for one trial, from default_rng([seed, 1]).

    Covers the whole trial, steps 0 to duration / dt - 1. Channels follow the
    runner's convention: channel c < n_biased is a +1 mV kick to the c-th
    biased neuron (completeness-file order, as given to Runner(noise_ids=...)),
    channel n_biased + c a -1 mV kick to the same neuron.
    Returns (channels, steps) for Trial.noise_channels / Trial.noise_steps.
    """
    rng = np.random.default_rng([seed, 1])
    n_steps = int(round(duration / dt))
    return poisson_steps(rng, 2 * n_biased, 0, n_steps, rate, dt)


def stimulus_train(seed, flywire_id, start=STIM_START, stop=STIM_STOP, dt=DT,
                   rate=STIM_RATE):
    """Input event steps of one stimulated neuron, from
    default_rng([seed, 2, flywire_id % 2**32]), in [start, stop)."""
    rng = np.random.default_rng([seed, 2, int(flywire_id) % 2**32])
    _, steps = poisson_steps(rng, 1, int(round(start / dt)), int(round(stop / dt)),
                             rate, dt)
    return steps


def stimulus_inputs(seed, stim_ids, start=STIM_START, stop=STIM_STOP, dt=DT,
                    rate=STIM_RATE):
    """Input events of all stimulated neurons in Trial form.

    Returns (input_ids, input_times): the event at step k is given time k * dt,
    so it lands in step k, like a PoissonInput event in the authors' model.
    """
    ids, times = [], []
    for f in stim_ids:
        steps = stimulus_train(seed, f, start, stop, dt, rate)
        ids += [int(f)] * len(steps)
        times += list(steps * dt)
    return ids, times
