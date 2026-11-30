"""Voltage unit test (formerly Hypothesis 1).

In the silent model, switching Phantom on should lower Scapula's membrane
voltage without making it spike. This only checks that the voltage recording
works and that Phantom's input reaches Scapula; the equations fix the answer.

Scapula is cell type CB0219 in the FlyWire annotations:
right 720575940626826288, left 720575940624600840.

Usage:
    python phantom/check_voltage.py --comp PATH --con PATH
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from brian2 import ms

sys.path.insert(0, str(Path(__file__).resolve().parent))
from runner import Runner, Trial  # noqa: E402

PHANTOM = [720575940637763135, 720575940616103218]
SCAPULA = {'right': 720575940626826288, 'left': 720575940624600840}
ROUNDUP = {'drives right MN9': 720575940607272649, 'drives left MN9': 720575940623211725}


def poisson_events(ids, rate_hz, duration_s, dt, rng):
    """At most one event per time step per neuron, like PoissonInput with N=1."""
    n_steps = int(round(duration_s / dt))
    out_ids, out_t = [], []
    for f in ids:
        steps = np.flatnonzero(rng.random(n_steps) < rate_hz * dt)
        out_ids += [f] * len(steps)
        out_t += list(steps * dt)
    return out_ids, out_t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--out', default='phantom/results/voltage_check.json')
    args = ap.parse_args()

    rec = list(SCAPULA.values()) + list(ROUNDUP.values())
    runner = Runner(args.comp, args.con, input_pool_ids=PHANTOM, record_v_ids=rec)
    rng = np.random.default_rng(args.seed)
    ids, times = poisson_events(PHANTOM, 50, 1.0, runner.dt, rng)

    off, v_off = runner.run(Trial(zero_rfc_ids=PHANTOM), 1000 * ms)
    on, v_on = runner.run(Trial(input_ids=ids, input_times=times, zero_rfc_ids=PHANTOM), 1000 * ms)

    out = {'phantom_input_events': len(ids),
           'spikes_off': len(off), 'spikes_on': len(on),
           'neurons_spiking_on': sorted(int(f) for f in on.flywire_id.unique())}
    for name, f in {**SCAPULA, **ROUNDUP}.items():
        d = (v_on[f] - v_off[f]) * 1e3
        out[f'{name} ({f})'] = {
            'mean_change_mV': round(float(d.mean()), 2),
            'largest_drop_mV': round(float(d.min()), 2),
        }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
