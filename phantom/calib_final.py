"""FINAL exploratory tuning attempt, exactly as written in
phantom/exploratory/FINAL_TUNING_RULE.md (committed before this script ran).

Rest start (-52 mV), Kenyon cells unbiased and noise-free, noise on the other biased
neurons, per-group bias in [-15, 15] mV, no stimulus. Warm start from
calib_feasibility_nokc_bias.npy; 8 trials per round on seeds 3001 upward; damped
log-rate update toward 2 Hz; on each runaway trial, mainly excitatory groups above
6 Hz in that trial are lowered by a further 0.5 mV. One validation on seeds
3900-3919, when a round meets the definition with no runaway or when 80 minutes
have elapsed. Budget 90 minutes including the network build.

NOT part of the pre-registered analysis. Saves after every round; a restart resumes.

Usage:
    python phantom/calib_final.py --comp C --con P --annot A
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import state  # noqa: E402
import calib_feasibility_nokc as base  # noqa: E402

T_START = time.time()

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
SEED_TUNE_FIRST = 3001
VAL_SEEDS = list(range(3900, 3920))
WARM = 'phantom/results/calib_feasibility_nokc_bias.npy'
NOTE = ('EXPLORATORY: final tuning attempt before reporting the pre-registered stage 1 outcome, '
        'run exactly as phantom/exploratory/FINAL_TUNING_RULE.md (committed before any run). '
        'Rest start, Kenyon cells unbiased and noise-free, bias in [-15, 15] mV, no stimulus, '
        'calibration seeds 3001+ (tuning) and 3900-3919 (validation). Not the calibrated state '
        'of STAGE1.md.')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--annot', required=True)
    args = ap.parse_args()

    out = Path('phantom/results/calib_final.json')
    bias_path = Path('phantom/results/calib_final_bias.npy')
    prog = open('phantom/results/calib_final_progress.log', 'a')

    def log(msg):
        line = f'{time.strftime("%H:%M:%S")} {msg}'
        print(line, flush=True)
        prog.write(line + '\n')
        prog.flush()

    ids = state.neuron_order(args.comp)
    b = base.biased_nokc(args.comp, args.annot)
    bids = b['ids']
    isb = np.isin(ids, bids)
    glabels, ginv = np.unique(b['groups'].to_numpy().astype(str), return_inverse=True)
    G = len(glabels)
    gsize = np.bincount(ginv, minlength=G).astype(float)
    log(f'biased {len(bids)} groups {G}')

    if out.exists() and bias_path.exists():
        res = json.loads(out.read_text())
        bias = np.load(bias_path)
        res['restarts'] = res.get('restarts', 0) + 1
        log(f'resume at round {len(res["rounds"])}, elapsed {res["elapsed_s"]:.0f} s')
    else:
        res = {'note': NOTE, 'rule': 'phantom/exploratory/FINAL_TUNING_RULE.md',
               'settings': {'per_round': PER_ROUND, 'gain_start': GAIN0, 'gain_min': GAIN_MIN,
                            'gain_max': GAIN_MAX, 'eps_Hz': EPS, 'max_step_mV': MAX_STEP,
                            'runaway_backoff_mV': BACKOFF, 'runaway_Hz': RUNAWAY_HZ,
                            'validate_after_min': VALIDATE_AFTER_MIN, 'budget_min': BUDGET_MIN,
                            'tune_seed_first': SEED_TUNE_FIRST, 'val_seeds': VAL_SEEDS, 'warm': WARM,
                            'comp': args.comp, 'con': args.con, 'annot': args.annot},
               'group_order': 'numpy.unique of group labels of the biased set without Kenyon cells',
               'rounds': [], 'validation': None, 'elapsed_s': 0.0,
               'next_tune_seed': SEED_TUNE_FIRST, 'gain': GAIN0, 'status': 'running'}
        bias = np.load(WARM)
        assert len(bias) == G
        res['warm_start'] = {'file': WARM, 'groups': int(G)}
    gain = res['gain']
    base_elapsed = res['elapsed_s']

    def elapsed():
        return base_elapsed + (time.time() - T_START)

    con = pd.read_parquet(args.con, columns=['Presynaptic_Index', 'Excitatory x Connectivity'])
    wsum = np.bincount(con['Presynaptic_Index'].to_numpy(),
                       weights=con['Excitatory x Connectivity'].to_numpy(), minlength=len(ids))
    del con
    exc_g = np.bincount(ginv, weights=(wsum[isb] >= 0).astype(float), minlength=G) / gsize >= 0.5
    log(f'excitatory groups {int(exc_g.sum())} of {G}')
    iskc = base.kc_mask(ids, args.annot)
    pos = pd.Index(ids)

    def save():
        np.save(bias_path, bias)
        tmp = out.with_suffix('.tmp')
        tmp.write_text(json.dumps(res, indent=1))
        tmp.replace(out)

    base._init(args.comp, args.con, args.annot)
    log(f'network built, elapsed {elapsed():.0f} s')

    def run_seeds(seeds):
        nb_mv = bias[ginv]
        key = hash(nb_mv.tobytes())
        trials = []
        for s in seeds:
            seed, counts, early, wall = base._trial((s, nb_mv, key))
            cb = counts[isb].astype(float)
            rate_g = np.bincount(ginv, weights=cb, minlength=G) / gsize
            mean_b = float(cb.mean())
            trials.append({'seed': int(seed), 'rate_g': rate_g, 'mean_biased_Hz': mean_b,
                           'runaway': mean_b > RUNAWAY_HZ, 'counts_all': counts, 'wall_s': wall})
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
        save()
        log(f'round {rnd["round"]} seeds {seeds[0]}-{seeds[-1]} rates {rnd["trial_mean_biased_Hz"]} '
            f'all: frac {st_all["frac_neurons_in_band_groups"]:.3f} mean {st_all["mean_rate_biased_Hz"]:.3f} '
            f'runaway {len(bad)} backoff {[x["groups"] for x in backoff]} gain {gain:.3f} '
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
    st['per_trial'] = [{
        'seed': t['seed'], 'mean_biased_Hz': round(t['mean_biased_Hz'], 4), 'runaway': bool(t['runaway']),
        'kc_mean_Hz': round(float(t['counts_all'][iskc].mean()), 4),
        'spikes_0.5_1.5s': {k: [int(t['counts_all'][pos.get_loc(f)]) for f in v]
                            for k, v in base.READOUTS.items()}} for t in tr]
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
    }
    save()
    log(json.dumps(res['summary'], indent=1))


if __name__ == '__main__':
    main()
