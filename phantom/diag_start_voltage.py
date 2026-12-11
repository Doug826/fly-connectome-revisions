"""Exploratory diagnostic on calibration seeds (1-99): zero-bias runaway and starting voltages.

NOT part of the pre-registered analysis. Runs no-stimulus trials of the circuit-state
network at zero bias (and a few small uniform biases) to see whether the network is
already above the 2 Hz target before calibration, and what drives it. All runs are
exploratory. Results go to phantom/results/start_voltage_diagnostics.json after each
run; with the file present, finished runs are skipped.

Usage:
    python phantom/diag_start_voltage.py --comp C --con P --annot A [--out F]
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second

sys.path.insert(0, str(Path(__file__).resolve().parent))
import state  # noqa: E402
from runner import Runner, Trial  # noqa: E402

MN9 = [720575940660219265, 720575940618238523]
SCAPULA = [720575940626826288, 720575940624600840]
RUNAWAY_HZ = 6.0
V0 = -52e-3


def start_v(seed, n, hi_mv):
    """Uniform in [-52, hi_mv] mV from default_rng([seed, 0]); hi_mv == -45 is
    exactly state.starting_voltages. hi_mv == -52 gives all neurons -52 mV."""
    if hi_mv == -45.0:
        return state.starting_voltages(seed, n)
    rng = np.random.default_rng([seed, 0])
    u = rng.uniform(0.0, 1.0, size=n)
    return V0 + u * (hi_mv * 1e-3 - V0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--annot', required=True)
    ap.add_argument('--out', default='phantom/results/start_voltage_diagnostics.json')
    args = ap.parse_args()

    res = {'note': 'EXPLORATORY diagnostics on calibration seeds 1-99; not pre-registered analysis',
           'runs': {}}
    if Path(args.out).exists():
        res = json.loads(Path(args.out).read_text())
    runs = res['runs']

    def save():
        tmp = Path(args.out + '.tmp')
        tmp.write_text(json.dumps(res))
        tmp.replace(args.out)

    ids = state.neuron_order(args.comp)
    n = len(ids)
    b = state.biased_neurons(args.comp, args.annot)
    bids = b['ids']
    nb = len(bids)
    isb_all = np.isin(ids, bids)
    runner = Runner(args.comp, args.con, input_pool_ids=[int(ids[0])], bias=True, noise_ids=bids)

    cur_bias = [None]

    def ensure_bias(mv):
        if cur_bias[0] != mv:
            bias = np.zeros(n)
            bias[isb_all] = mv * 1e-3
            runner.set_bias(bias)
            cur_bias[0] = mv

    def do_run(key, seed, hi_mv, noise, duration, bias_mv=0.0, keep_spikers=False, bins=None):
        if key in runs:
            return
        ensure_bias(bias_mv)
        v = start_v(seed, n, hi_mv)
        if noise:
            nc, ns = state.noise_events(seed, nb, duration)
        else:
            nc, ns = [], []
        t = Trial(v_start=v, noise_channels=nc, noise_steps=ns)
        t0 = time.time()
        sp, _ = runner.run(t, duration * second)
        wall = time.time() - t0
        fid = sp.flywire_id.to_numpy()
        tt = sp.t.to_numpy()
        isb = np.isin(fid, bids)
        early = tt < 0.5
        late = tt >= 0.5
        r = {'seed': seed, 'v_start_hi_mV': hi_mv, 'noise': noise, 'duration_s': duration,
             'bias_mV': bias_mv,
             'rate_biased_Hz_0_0.5s': float((isb & early).sum() / (nb * 0.5)),
             'rate_biased_Hz_0.5_end': float((isb & late).sum() / (nb * (duration - 0.5))),
             'biased_neurons_spiking': int(len(np.unique(fid[isb]))),
             'nonbiased_neurons_spiking': int(len(np.unique(fid[~isb]))),
             'spikes_total': int(len(sp)), 'spikes_biased': int(isb.sum()),
             'mn9_spikes_0.5_end': int((np.isin(fid, MN9) & late).sum()),
             'scapula_spikes': int(np.isin(fid, SCAPULA).sum()),
             'wall_s': wall}
        r['runaway'] = bool(r['rate_biased_Hz_0.5_end'] > RUNAWAY_HZ)
        if bins:
            edges = np.arange(0, duration + 1e-9, bins)
            r['bin_edges_s'] = edges.tolist()
            r['biased_rate_Hz_per_bin'] = [
                float((isb & (tt >= a) & (tt < c)).sum() / (nb * (c - a)))
                for a, c in zip(edges[:-1], edges[1:])]
        if keep_spikers:
            u, c = np.unique(fid[late], return_counts=True)
            r['spikers_late_ids'] = u.tolist()
            r['spikers_late_counts'] = c.tolist()
        runs[key] = r
        save()
        print(key, {k: v for k, v in r.items() if not k.startswith('spikers')}, flush=True)

    # 1. Robustness, STAGE1 starting voltages.
    for noise in (True, False):
        for seed in range(1, 6):
            do_run(f'p1_seed{seed}_noise{int(noise)}', seed, -45.0, noise, 1.5,
                   keep_spikers=noise)
    # 2. Starting-voltage range.
    for hi in (-50.0, -48.0, -46.5, -52.0):
        for seed in (1, 2, 3):
            do_run(f'p2_seed{seed}_hi{hi}', seed, hi, True, 1.5)
    # 3. Duration.
    do_run('p3_seed1_3s', 1, -45.0, True, 3.0, bins=0.25)
    # 5. Small uniform bias from rest.
    for mv in (1.0, 2.0, 3.0, 4.0, 6.0):
        do_run(f'p5_seed1_bias{mv}', 1, -52.0, True, 1.5, bias_mv=mv)

    # 4. Who runs away (derived from saved spike counts of part 1, noise on).
    if 'part4' not in res:
        ann = pd.read_csv(args.annot, sep='\t', low_memory=False).drop_duplicates('root_id')
        ann = ann.set_index('root_id')
        ctype = ann['cell_type'].fillna(ann['hemibrain_type'])
        sup = ann['super_class']
        r1 = runs['p1_seed1_noise1']
        u = np.array(r1['spikers_late_ids'], dtype=np.int64)
        c = np.array(r1['spikers_late_counts'])
        df = pd.DataFrame({'id': u, 'n': c})
        df['type'] = ctype.reindex(df.id).fillna('unknown').astype(str).to_numpy()
        df['super_class'] = sup.reindex(df.id).fillna('unknown').astype(str).to_numpy()
        df['biased'] = np.isin(df.id, bids)
        sets = {s: set(runs[f'p1_seed{s}_noise1']['spikers_late_ids']) for s in range(1, 6)}
        jac = {f'{a}_{b2}': len(sets[a] & sets[b2]) / max(1, len(sets[a] | sets[b2]))
               for a in sets for b2 in sets if a < b2}
        res['part4'] = {
            'run': 'p1_seed1_noise1, spikes in 0.5-1.5 s',
            'neurons_spiking': int(len(df)),
            'neurons_spiking_biased': int(df.biased.sum()),
            'top20_cell_types_by_spikes': df.groupby('type').n.sum().sort_values(
                ascending=False).head(20).astype(int).to_dict(),
            'super_class_spikes': df.groupby('super_class').n.sum().sort_values(
                ascending=False).astype(int).to_dict(),
            'super_class_neurons_spiking': df.groupby('super_class').size().astype(int).to_dict(),
            'jaccard_spiking_sets_seed_pairs': jac,
            'jaccard_mean': float(np.mean(list(jac.values()))),
            'spiking_set_sizes': {str(s): len(v) for s, v in sets.items()},
            'in_all_5_seeds': int(len(set.intersection(*sets.values()))),
        }
        save()
        print(json.dumps(res['part4'], indent=1), flush=True)


if __name__ == '__main__':
    main()
