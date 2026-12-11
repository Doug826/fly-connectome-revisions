"""EXPLORATORY no-latch retune, exactly as written in
phantom/exploratory/RETUNE_NOLATCH_RULE.md (committed before this script ran).

Chosen after seeing earlier results; NOT part of the pre-registered analysis.
Same machinery and method as phantom/calib_final.py, except that the Kenyon cells
AND the 85 biased neurons of the strongly reciprocal excitatory pairs of
explore_cb0216 (both weights >= 102) get no bias and no noise. Warm start from
calib_final_bias.npy; tuning seeds 6001 upward; one validation on seeds 6900-6919.
Budget 90 minutes including the network build. Saves after every round; a restart
resumes.

Usage (from the repo root):
    python phantom/exploratory/calib_nolatch.py
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second

T_START = time.time()
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import state  # noqa: E402
import calib_feasibility_nokc as base  # noqa: E402
from runner import Runner, Trial  # noqa: E402

COMP = '/home/claude/ext/shiu_wt/Completeness_783.csv'
CON = '/home/claude/ext/shiu_wt/Connectivity_783.parquet'
ANNOT = '/home/claude/ext/annot/supplemental_files/Supplemental_file1_neuron_annotations.tsv'

TARGET = 2.0
BAND = (1.0, 4.0)
MEAN_BAND = (1.5, 2.5)
BIAS_LIM = 15.0
RUNAWAY_HZ = 6.0
PER_ROUND = 8
GAIN0, GAIN_MIN, GAIN_MAX = 0.2, 0.1, 0.3
EPS = 0.25
MAX_STEP = 0.75
BACKOFF = 0.5
VALIDATE_AFTER_MIN = 80.0
BUDGET_MIN = 90.0
SEED_TUNE_FIRST = 6001
VAL_SEEDS = list(range(6900, 6920))
WARM = 'phantom/results/calib_final_bias.npy'
LATCH_SRC = 'phantom/results/explore_cb0216.json'
V_TH = -45e-3
MN9 = [720575940660219265, 720575940618238523]
VREC = {
    'Scapula': [720575940626826288, 720575940624600840],
    'Roundup': [720575940607272649, 720575940623211725],
    'CB0493': [720575940621261296, 720575940632252743],
    'DNge080': [720575940609407939, 720575940627847752],
}
OUT = Path('phantom/results/explore_calib_nolatch.json')
BIAS_PATH = Path('phantom/results/explore_calib_nolatch_bias.npy')
PROG = Path('phantom/results/explore_calib_nolatch_progress.log')
NOTE = ('EXPLORATORY: chosen after seeing earlier results; not part of the pre-registered analysis and '
        'not the calibrated state of STAGE1.md. Run exactly as phantom/exploratory/RETUNE_NOLATCH_RULE.md '
        '(committed before any run). Rest start, Kenyon cells and the 85 biased neurons of strongly '
        'reciprocal excitatory pairs (explore_cb0216, both weights >= 102) unbiased and noise-free, bias in '
        '[-15, 15] mV, no stimulus, seeds 6001+ (tuning) and 6900-6919 (validation).')


def latch_ids():
    d = json.loads(Path(LATCH_SRC).read_text())
    pairs = d['wiring']['reciprocal_pairs_both_weights_ge_threshold']
    assert d['wiring']['latch_threshold_w'] == 102
    return np.array(sorted({p['a'] for p in pairs} | {p['b'] for p in pairs}), dtype=np.int64)


def main():
    prog = open(PROG, 'a')

    def log(msg):
        line = f'{time.strftime("%H:%M:%S")} {msg}'
        print(line, flush=True)
        prog.write(line + '\n')
        prog.flush()

    ids = state.neuron_order(COMP)
    b0 = base.biased_nokc(COMP, ANNOT)  # calib_final biased set (warm-start group order)
    gl_old = np.unique(b0['groups'].to_numpy().astype(str))
    lat = latch_ids()
    keep = ~np.isin(b0['ids'], lat)
    bids = b0['ids'][keep]
    bgroups = b0['groups'][keep]
    isb = np.isin(ids, bids)
    islat = np.isin(ids, lat)
    glabels, ginv = np.unique(bgroups.to_numpy().astype(str), return_inverse=True)
    G = len(glabels)
    gsize = np.bincount(ginv, minlength=G).astype(float)
    log(f'latch neurons {len(lat)}, removed from biased set {int((~keep).sum())}; '
        f'biased {len(bids)} groups {G}')

    if OUT.exists() and BIAS_PATH.exists():
        res = json.loads(OUT.read_text())
        bias = np.load(BIAS_PATH)
        assert len(bias) == G
        res['restarts'] = res.get('restarts', 0) + 1
        log(f'resume at round {len(res["rounds"])}, elapsed {res["elapsed_s"]:.0f} s')
    else:
        res = {'note': NOTE, 'rule': 'phantom/exploratory/RETUNE_NOLATCH_RULE.md',
               'settings': {'per_round': PER_ROUND, 'gain_start': GAIN0, 'gain_min': GAIN_MIN,
                            'gain_max': GAIN_MAX, 'eps_Hz': EPS, 'max_step_mV': MAX_STEP,
                            'runaway_backoff_mV': BACKOFF, 'runaway_Hz': RUNAWAY_HZ,
                            'validate_after_min': VALIDATE_AFTER_MIN, 'budget_min': BUDGET_MIN,
                            'tune_seed_first': SEED_TUNE_FIRST, 'val_seeds': VAL_SEEDS, 'warm': WARM,
                            'latch_source': LATCH_SRC, 'comp': COMP, 'con': CON, 'annot': ANNOT},
               'biased_set': {'neurons': int(len(bids)), 'groups': int(G),
                              'latch_neurons_total': int(len(lat)),
                              'latch_neurons_removed_from_biased': int((~keep).sum()),
                              'groups_dropped': sorted(set(gl_old) - set(glabels))},
               'group_order': ('numpy.unique of group labels of the biased set without Kenyon cells '
                               'and without the latch neurons'),
               'rounds': [], 'validation': None, 'elapsed_s': 0.0,
               'next_tune_seed': SEED_TUNE_FIRST, 'gain': GAIN0, 'status': 'running'}
        old = np.load(WARM)
        assert len(old) == len(gl_old)
        m = dict(zip(gl_old, old))
        assert all(g in m for g in glabels)
        bias = np.array([m[g] for g in glabels])
        res['warm_start'] = {'file': WARM, 'groups_old': int(len(gl_old)), 'groups_kept': int(G)}
    gain = res['gain']
    base_elapsed = res['elapsed_s']

    def elapsed():
        return base_elapsed + (time.time() - T_START)

    con = pd.read_parquet(CON, columns=['Presynaptic_Index', 'Excitatory x Connectivity'])
    wsum = np.bincount(con['Presynaptic_Index'].to_numpy(),
                       weights=con['Excitatory x Connectivity'].to_numpy(), minlength=len(ids))
    del con
    exc_g = np.bincount(ginv, weights=(wsum[isb] >= 0).astype(float), minlength=G) / gsize >= 0.5
    log(f'excitatory groups {int(exc_g.sum())} of {G}')
    iskc = base.kc_mask(ids, ANNOT)
    pos = pd.Index(ids)
    vrec_ids = [f for v in VREC.values() for f in v]

    def save():
        np.save(BIAS_PATH, bias)
        tmp = OUT.with_suffix('.tmp')
        tmp.write_text(json.dumps(res, indent=1))
        tmp.replace(OUT)

    runner = Runner(COMP, CON, input_pool_ids=[int(ids[0])], bias=True, noise_ids=bids,
                    record_v_ids=vrec_ids)
    log(f'network built, elapsed {elapsed():.0f} s')

    def run_seeds(seeds):
        full = np.zeros(len(ids))
        full[isb] = bias[ginv] * 1e-3
        runner.set_bias(full)
        trials = []
        for s in seeds:
            nc, ns = state.noise_events(s, len(bids), base.DURATION)
            t = Trial(v_start=np.full(len(ids), base.V_REST), noise_channels=nc, noise_steps=ns)
            t0 = time.time()
            sp, vv = runner.run(t, base.DURATION * second)
            wall = time.time() - t0
            p = pos.get_indexer(sp.flywire_id.to_numpy())
            tt = sp.t.to_numpy()
            w = (tt >= base.WIN[0]) & (tt < base.WIN[1])
            counts = np.bincount(p[w], minlength=len(ids)).astype(np.int32)
            vw = vv[(vv.index >= base.WIN[0]) & (vv.index < base.WIN[1])]
            vmean = {int(f): float(vw[f].mean()) for f in vrec_ids}
            cb = counts[isb].astype(float)
            rate_g = np.bincount(ginv, weights=cb, minlength=G) / gsize
            mean_b = float(cb.mean())
            trials.append({'seed': int(s), 'rate_g': rate_g, 'mean_biased_Hz': mean_b,
                           'runaway': mean_b > RUNAWAY_HZ, 'counts_all': counts, 'vmean': vmean,
                           'wall_s': wall})
        return trials

    def meets(st, nrun):
        return (st['frac_neurons_in_band_groups'] >= 0.9
                and MEAN_BAND[0] <= st['mean_rate_biased_Hz'] <= MEAN_BAND[1]
                and bool(np.all(np.abs(bias) <= BIAS_LIM)) and nrun == 0)

    val_reason = None
    while res['status'] == 'running':
        if elapsed() > VALIDATE_AFTER_MIN * 60:
            val_reason = 'budget (80 min elapsed)'
            break
        seeds = list(range(res['next_tune_seed'], res['next_tune_seed'] + PER_ROUND))
        assert seeds[-1] < VAL_SEEDS[0]
        res['next_tune_seed'] += PER_ROUND
        tr = run_seeds(seeds)
        ok = [t for t in tr if not t['runaway']]
        bad = [t for t in tr if t['runaway']]
        rate_all = np.mean([t['rate_g'] for t in tr], axis=0)
        st_all = base.group_stats(rate_all, gsize)
        rnd = {'round': len(res['rounds']), 'seeds': seeds,
               'trial_mean_biased_Hz': [round(t['mean_biased_Hz'], 4) for t in tr],
               'runaway_seeds': [t['seed'] for t in bad], 'gain': gain,
               'all_trials': st_all,
               'mn9_summed_spikes': [int(t['counts_all'][pos.get_indexer(MN9)].sum()) for t in tr],
               'bias_before': {'mean': float(np.average(bias, weights=gsize)),
                               'min': float(bias.min()), 'max': float(bias.max())}}
        rnd['meets_on_round_avg'] = meets(st_all, len(bad))
        delta = np.zeros(G)
        if len(ok) >= 2:
            rate_ok = np.mean([t['rate_g'] for t in ok], axis=0)
            rnd['non_runaway'] = base.group_stats(rate_ok, gsize)
            delta = np.clip(gain * (np.log(TARGET) - np.log(rate_ok + EPS)), -MAX_STEP, MAX_STEP)
        backoff = []
        for t in bad:
            hot = (t['rate_g'] > RUNAWAY_HZ) & exc_g
            delta[hot] -= BACKOFF
            backoff.append({'seed': t['seed'], 'groups': int(hot.sum()),
                            'neurons': int(gsize[hot].sum()),
                            'group_labels': [str(g) for g in glabels[hot]]})
        rnd['runaway_backoff'] = backoff
        gain = max(GAIN_MIN, gain * 0.8) if bad else min(GAIN_MAX, gain * 1.05)
        bias_prev = bias.copy()
        bias = np.clip(bias + delta, -BIAS_LIM, BIAS_LIM)
        res['gain'] = gain
        res['elapsed_s'] = elapsed()
        rnd['elapsed_s'] = res['elapsed_s']
        res['rounds'].append(rnd)
        if rnd['meets_on_round_avg']:
            bias = bias_prev  # validate the set that met
            res['status'] = 'validating'
            val_reason = f'converged at round {rnd["round"]}'
            res['validation_reason'] = val_reason
        save()
        log(f'round {rnd["round"]} seeds {seeds[0]}-{seeds[-1]} rates {rnd["trial_mean_biased_Hz"]} '
            f'all: frac {st_all["frac_neurons_in_band_groups"]:.3f} mean {st_all["mean_rate_biased_Hz"]:.3f} '
            f'runaway {len(bad)} backoff {[x["groups"] for x in backoff]} gain {gain:.3f} '
            f'MN9 {rnd["mn9_summed_spikes"]} '
            f'bias mean {np.average(bias, weights=gsize):.2f} [{bias.min():.2f}, {bias.max():.2f}] '
            f't {res["elapsed_s"]:.0f}s')

    if res['status'] == 'validating' and val_reason is None:
        val_reason = res.get('validation_reason', 'converged (resumed)')
    res['status'] = 'validating'
    res['validation_reason'] = val_reason
    save()
    log(f'validation ({val_reason}) on seeds {VAL_SEEDS[0]}-{VAL_SEEDS[-1]}')
    tr = run_seeds(VAL_SEEDS)
    rate_g = np.mean([t['rate_g'] for t in tr], axis=0)
    st = base.group_stats(rate_g, gsize)
    nrun = int(sum(t['runaway'] for t in tr))
    st['n_runaway'] = nrun
    st['bias_in_limits'] = bool(np.all(np.abs(bias) <= BIAS_LIM))
    st['success'] = bool(st['frac_neurons_in_band_groups'] >= 0.9
                         and MEAN_BAND[0] <= st['mean_rate_biased_Hz'] <= MEAN_BAND[1]
                         and st['bias_in_limits'] and nrun <= 1)
    st['seeds'] = VAL_SEEDS
    st['reason'] = val_reason
    st['round'] = len(res['rounds'])
    mn9 = [int(t['counts_all'][pos.get_indexer(MN9)].sum()) for t in tr]
    st['per_trial'] = [{
        'seed': t['seed'], 'mean_biased_Hz': round(t['mean_biased_Hz'], 4), 'runaway': bool(t['runaway']),
        'kc_mean_Hz': round(float(t['counts_all'][iskc].mean()), 4),
        'latch_mean_Hz': round(float(t['counts_all'][islat].mean()), 4),
        'MN9_summed_spikes': m,
        'spikes_0.5_1.5s': {k: [int(t['counts_all'][pos.get_loc(f)]) for f in v]
                            for k, v in {**VREC, 'MN9': MN9}.items()},
        'v_minus_threshold_mV': {k: [round((t['vmean'][f] - V_TH) * 1e3, 3) for f in v]
                                 for k, v in VREC.items()}} for t, m in zip(tr, mn9)]
    info = {'note': 'information only, NOT part of the pass mark (RETUNE_NOLATCH_RULE.md section 6)',
            'MN9_summed_spikes_per_trial': mn9, 'MN9_mean_summed_spikes': float(np.mean(mn9)),
            'MN9_trials_above_4': int(sum(m > 4 for m in mn9)), 'neurons': {}}
    for k, v in VREC.items():
        for f in v:
            info['neurons'][f'{k}_{f}'] = {
                'mean_rate_Hz': float(np.mean([t['counts_all'][pos.get_loc(f)] for t in tr])),
                'mean_v_minus_threshold_mV': float(np.mean([(t['vmean'][f] - V_TH) * 1e3 for t in tr])),
                'biased': bool(isb[pos.get_loc(f)])}
    info['kc_mean_Hz'] = float(np.mean([t['counts_all'][iskc].mean() for t in tr]))
    info['latch_mean_Hz'] = float(np.mean([t['counts_all'][islat].mean() for t in tr]))
    st['information'] = info
    res['validation'] = st
    res['elapsed_s'] = elapsed()
    res['status'] = 'success' if st['success'] else 'failed'

    lo, hi = rate_g < BAND[0], rate_g > BAND[1]
    q = [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1]
    res['summary'] = {
        'status': res['status'], 'rounds': len(res['rounds']),
        'compute_wall_min': res['elapsed_s'] / 60,
        'tuning_trials': sum(len(r['seeds']) for r in res['rounds']),
        'tuning_runaway_trials': sum(len(r['runaway_seeds']) for r in res['rounds']),
        'validation': {k: st[k] for k in ('frac_neurons_in_band_groups', 'mean_rate_biased_Hz',
                                          'bias_in_limits', 'n_runaway', 'success')},
        'missing_band': {'groups_low': int(lo.sum()), 'neurons_low': int(gsize[lo].sum()),
                         'groups_high': int(hi.sum()), 'neurons_high': int(gsize[hi].sum()),
                         'low_groups_at_plus15': int((lo & (bias >= BIAS_LIM - 1e-9)).sum()),
                         'high_groups_at_minus15': int((hi & (bias <= -BIAS_LIM + 1e-9)).sum())},
        'bias_distribution_mV': {
            'groups_negative': int((bias < 0).sum()), 'neurons_negative': int(gsize[bias < 0].sum()),
            'groups_at_minus15': int((bias <= -BIAS_LIM + 1e-9).sum()),
            'groups_at_plus15': int((bias >= BIAS_LIM - 1e-9).sum()),
            'quantiles_by_group': dict(zip([str(x) for x in q], np.quantile(bias, q).round(3).tolist())),
            'mean_neuron_weighted': float(np.average(bias, weights=gsize))},
        'largest_high_groups': {str(glabels[i]): [int(gsize[i]), round(float(rate_g[i]), 3),
                                                  round(float(bias[i]), 2)]
                                for i in np.argsort(-gsize * hi)[:10] if hi[i]},
        'largest_low_groups': {str(glabels[i]): [int(gsize[i]), round(float(rate_g[i]), 3),
                                                 round(float(bias[i]), 2)]
                               for i in np.argsort(-gsize * lo)[:10] if lo[i]},
        'information': {k: info[k] for k in ('MN9_mean_summed_spikes', 'MN9_trials_above_4',
                                             'neurons', 'kc_mean_Hz', 'latch_mean_Hz')},
    }
    save()
    log(json.dumps(res['summary'], indent=1))


if __name__ == '__main__':
    main()
