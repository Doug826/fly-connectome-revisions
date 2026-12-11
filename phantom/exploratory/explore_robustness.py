"""EXPLORATORY robustness check, run after the pre-registered stage 1 study reported its
outcome (phantom/STAGE1_OUTCOME.md) and after the no-latch retune. Not part of the
pre-registered analysis; phantom/prereg/ is frozen and untouched. No tuning, no changes.

Seeds: 8000-8039 (40 fresh no-stimulus trials, never used before).
State: exactly as validated in calib_nolatch.py (biases from
phantom/results/explore_calib_nolatch_bias.npy; Kenyon cells and the 85 latch neurons
unbiased and noise-free; every neuron starts at -52 mV; +/-1 mV noise at 50 Hz on the
biased neurons only; no stimulus). The validation code path of calib_nolatch.py is reused.

Measured per trial (0.5-1.5 s): mean biased rate; runaway (mean biased rate above 6 Hz);
number of biased neurons spiking; Kenyon cell mean rate; summed MN9 spikes; spikes of
Scapula, Roundup, CB0493 and DNge080 (both neurons each). For runaway trials: top 5 cell
types by spikes and the start time of the runaway (first 50 ms bin of the 1.5 s trial in
which the biased population rate exceeds 6 Hz). Summary over the 40, and pooled with the 20
validation trials (6900-6919) and the 6 trials 7900-7905. No pass/fail rule is applied.

Usage (repo root): python phantom/exploratory/explore_robustness.py
Writes phantom/results/explore_robustness.json after every trial; a restart resumes.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import state  # noqa: E402
import calib_feasibility_nokc as base  # noqa: E402
import calib_nolatch as cn  # noqa: E402
from runner import Runner, Trial  # noqa: E402

OUT = Path('phantom/results/explore_robustness.json')
SEEDS = list(range(8000, 8040))
BIN = 0.05
NOTE = ('EXPLORATORY robustness check, run after the stage 1 outcome and the no-latch retune; not part '
        'of the pre-registered analysis. State = explore_calib_nolatch_bias.npy, no tuning, no changes, '
        'no stimulus, no Phantom/Tentacular/control/sham/Scapula-silenced runs. Seeds 8000-8039. '
        'No pass/fail rule applied.')
ROUTE = {'Scapula': cn.VREC['Scapula'], 'Roundup': cn.VREC['Roundup'],
         'CB0493': cn.VREC['CB0493'], 'DNge080': cn.VREC['DNge080']}


def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else float(beta.ppf(a / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a / 2, k + 1, n - k))
    return [lo, hi]


def jaccard(sets):
    out = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            u = len(sets[i] | sets[j])
            out.append(len(sets[i] & sets[j]) / u if u else 0.0)
    return out


def summarise(res):
    tr = res['trials']
    n = len(tr)
    if n == 0:
        return {}
    mb = np.array([t['mean_biased_Hz'] for t in tr])
    run = np.array([t['runaway'] for t in tr])
    mn = np.array([t['MN9_summed_spikes'] for t in tr])
    nb = res['n_biased']
    s = {'n_trials': n, 'runaway_count': int(run.sum()), 'runaway_rate': float(run.mean()),
         'runaway_CI95_clopper_pearson': cp(int(run.sum()), n),
         'runaway_seeds': [t['seed'] for t in tr if t['runaway']],
         'mean_biased_Hz_all_trials': float(mb.mean()),
         'mean_biased_Hz_non_runaway': float(mb[~run].mean()) if (~run).any() else None,
         'MN9_mean': float(mn.mean()), 'MN9_median': float(np.median(mn)),
         'MN9_trials_above_4': int((mn > 4).sum()), 'MN9_min_max': [int(mn.min()), int(mn.max())],
         'kc_mean_Hz_mean': float(np.mean([t['kc_mean_Hz'] for t in tr])),
         'n_biased_spiking_mean': float(np.mean([t['n_biased_spiking'] for t in tr])),
         'route_mean_Hz_per_neuron': {k: [float(np.mean([t['route_spikes'][k][i] for t in tr]))
                                          for i in range(2)] for k in ROUTE}}
    if (~run).any():
        s['MN9_mean_non_runaway'] = float(mn[~run].mean())
        s['MN9_trials_above_4_non_runaway'] = int((mn[~run] > 4).sum())
        s['route_mean_Hz_per_neuron_non_runaway'] = {
            k: [float(np.mean([t['route_spikes'][k][i] for t in tr if not t['runaway']])) for i in range(2)]
            for k in ROUTE}
    # calibration-definition numbers (group rates averaged over all trials, as in the validation)
    gr = np.mean([np.array(t['rate_g']) for t in tr], axis=0)
    gsize = np.array(res['gsize'], dtype=float)
    st = base.group_stats(gr, gsize)
    s['definition_over_all_trials'] = {'frac_neurons_in_1_4Hz_groups': st['frac_neurons_in_band_groups'],
                                       'mean_rate_biased_Hz': st['mean_rate_biased_Hz'],
                                       'groups_low': st['groups_low'], 'groups_high': st['groups_high']}
    if (~run).any():
        gr2 = np.mean([np.array(t['rate_g']) for t in tr if not t['runaway']], axis=0)
        st2 = base.group_stats(gr2, gsize)
        s['definition_non_runaway_trials'] = {
            'frac_neurons_in_1_4Hz_groups': st2['frac_neurons_in_band_groups'],
            'mean_rate_biased_Hz': st2['mean_rate_biased_Hz']}
    return s


def main():
    ids = state.neuron_order(cn.COMP)
    b0 = base.biased_nokc(cn.COMP, cn.ANNOT)
    lat = cn.latch_ids()
    keep = ~np.isin(b0['ids'], lat)
    bids, bgroups = b0['ids'][keep], b0['groups'][keep]
    isb = np.isin(ids, bids)
    glabels, ginv = np.unique(bgroups.to_numpy().astype(str), return_inverse=True)
    G = len(glabels)
    gsize = np.bincount(ginv, minlength=G).astype(float)
    bias = np.load(cn.BIAS_PATH)
    assert len(bias) == G
    pos = pd.Index(ids)
    iskc = base.kc_mask(ids, cn.ANNOT)
    ann = pd.read_csv(cn.ANNOT, sep='\t', low_memory=False).set_index('root_id')
    ctype = ann['cell_type'].fillna(ann['hemibrain_type']).reindex(ids).fillna('NA').astype(str).to_numpy()
    for k, v in ROUTE.items():  # IDs of the four route types checked against the annotation
        if k in ('CB0493', 'DNge080'):
            assert set(ann.index[ann['cell_type'] == k]) == set(v), k
    route_pos = {k: [pos.get_loc(f) for f in v] for k, v in ROUTE.items()}
    mn9_pos = pos.get_indexer(cn.MN9)
    bpos = np.flatnonzero(isb)

    if OUT.exists():
        res = json.loads(OUT.read_text())
    else:
        res = {'note': NOTE, 'script': 'phantom/exploratory/explore_robustness.py', 'seeds': SEEDS,
               'state': 'phantom/results/explore_calib_nolatch_bias.npy', 'n_biased': int(len(bids)),
               'groups': int(G), 'gsize': gsize.astype(int).tolist(), 'trials': [], 'summary': {}}
    done = {t['seed'] for t in res['trials']}

    def save():
        res['summary_40'] = summarise(res)
        tmp = OUT.with_suffix('.tmp')
        tmp.write_text(json.dumps(res, indent=1))
        tmp.replace(OUT)

    full = np.zeros(len(ids))
    full[isb] = bias[ginv] * 1e-3
    runner = Runner(cn.COMP, cn.CON, input_pool_ids=[int(ids[0])], bias=True, noise_ids=bids)
    runner.set_bias(full)
    for s in SEEDS:
        if s in done:
            continue
        nc, ns = state.noise_events(s, len(bids), base.DURATION)
        t = Trial(v_start=np.full(len(ids), base.V_REST), noise_channels=nc, noise_steps=ns)
        t0 = time.time()
        sp, _ = runner.run(t, base.DURATION * second)
        p = pos.get_indexer(sp.flywire_id.to_numpy())
        tt = sp.t.to_numpy()
        w = (tt >= base.WIN[0]) & (tt < base.WIN[1])
        counts = np.bincount(p[w], minlength=len(ids)).astype(np.int32)
        cb = counts[isb].astype(float)
        mean_b = float(cb.mean())
        rec = {'seed': s, 'mean_biased_Hz': mean_b, 'runaway': bool(mean_b > cn.RUNAWAY_HZ),
               'n_biased_spiking': int((cb > 0).sum()), 'kc_mean_Hz': float(counts[iskc].mean()),
               'MN9_summed_spikes': int(counts[mn9_pos].sum()),
               'route_spikes': {k: [int(counts[i]) for i in v] for k, v in route_pos.items()},
               'rate_g': (np.bincount(ginv, weights=cb, minlength=G) / gsize).round(4).tolist(),
               'wall_s': round(time.time() - t0, 1)}
        if rec['runaway']:
            tc = pd.Series(counts, index=ctype).groupby(level=0).sum().sort_values(ascending=False)
            rec['top5_cell_types_by_spikes'] = {str(k): int(v) for k, v in tc.head(5).items()}
            isbp = np.isin(p, bpos)
            h = np.bincount(np.minimum((tt[isbp] / BIN).astype(int), int(base.DURATION / BIN) - 1),
                            minlength=int(round(base.DURATION / BIN)))
            hz = h / len(bids) / BIN
            over = np.flatnonzero(hz > cn.RUNAWAY_HZ)
            rec['runaway_start_s'] = float(over[0] * BIN) if len(over) else None
            rec['biased_rate_by_50ms_bin_Hz'] = hz.round(2).tolist()
            rec['spiking_ids'] = ids[isb][cb > 0].tolist()
            rec['hot_ids_ge6_spikes'] = ids[isb][cb >= 6].tolist()
        res['trials'].append(rec)
        save()
        print(time.strftime('%H:%M:%S'), s, round(mean_b, 3), rec['runaway'], rec['MN9_summed_spikes'],
              rec['wall_s'], flush=True)

    # pooled with earlier trials
    val = json.loads(Path('phantom/results/explore_calib_nolatch.json').read_text())['validation']
    mn = json.loads(Path('phantom/results/explore_mn9_rest.json').read_text())['test']['baseline']
    n_val_run = int(val['n_runaway'])
    n_old = mn['new_6']['n_trials']
    n_old_run = int(mn['new_6']['n_runaway'])
    mn9_prev = [t['MN9_summed_spikes'] for t in val['per_trial']] + mn['new_6']['MN9_per_trial']
    tr = res['trials']
    k40 = sum(t['runaway'] for t in tr)
    kp, npool = k40 + n_val_run + n_old_run, len(tr) + len(val['per_trial']) + n_old
    mn9_pool = np.array([t['MN9_summed_spikes'] for t in tr] + mn9_prev)
    res['pooled'] = {
        'composition': {'new_8000_8039': len(tr), 'validation_6900_6919': len(val['per_trial']),
                        'seeds_7900_7905': n_old},
        'runaway_count': kp, 'n_trials': npool, 'runaway_rate': kp / npool,
        'runaway_CI95_clopper_pearson': cp(kp, npool),
        'runaway_by_set': {'8000_8039': k40, '6900_6919': n_val_run, '7900_7905': n_old_run},
        'MN9_mean': float(mn9_pool.mean()), 'MN9_median': float(np.median(mn9_pool)),
        'MN9_trials_above_4': int((mn9_pool > 4).sum()),
        'note': 'pooled MN9 includes runaway trials; per-trial MN9 for earlier sets from the saved json'}
    # runaway population
    ra = [t for t in tr if t['runaway']]
    pop = {'n_runaway_new_40': len(ra), 'start_times_s': {t['seed']: t['runaway_start_s'] for t in ra},
           'top5_by_trial': {t['seed']: t['top5_cell_types_by_spikes'] for t in ra}}
    if len(ra) >= 2:
        for key, name in (('spiking_ids', 'any_spike'), ('hot_ids_ge6_spikes', 'ge6_spikes')):
            sets = [set(t[key]) for t in ra]
            j = jaccard(sets)
            pop[f'jaccard_{name}'] = {'mean': float(np.mean(j)), 'min': float(np.min(j)),
                                     'max': float(np.max(j)), 'set_sizes': [len(x) for x in sets],
                                     'intersection_size': len(set.intersection(*sets))}
        core = set.intersection(*[set(t['hot_ids_ge6_spikes']) for t in ra])
        cti = pd.Series(ctype[pos.get_indexer(sorted(core))]).value_counts().head(10)
        pop['core_ge6_in_all_runaways_top_cell_types'] = {str(k): int(v) for k, v in cti.items()}
        anyc = pd.Series(ctype[pos.get_indexer(sorted(set.union(*[set(t['hot_ids_ge6_spikes']) for t in ra])))]
                         ).value_counts().head(10)
        pop['union_ge6_top_cell_types'] = {str(k): int(v) for k, v in anyc.items()}
    res['runaway_population'] = pop
    save()
    print(json.dumps({k: res[k] for k in ('summary_40', 'pooled', 'runaway_population')}, indent=1)[:6000])


if __name__ == '__main__':
    main()
