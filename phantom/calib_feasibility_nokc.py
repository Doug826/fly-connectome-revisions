"""RERUN WITHOUT KENYON CELLS: neurons whose annotation cell_type starts with KC get no bias and
no noise (like the optic lobe); seeds 2001+ tune, 2990-2999 validate; non-KC groups are
warm-started from calib_feasibility_bias.npy. Everything else is as below.

Exploratory feasibility test of per-group bias calibration toward the 2 Hz state.

NOT part of the pre-registered analysis. It tests a proposed amendment to the
circuit state of STAGE1.md section 3: every neuron starts at rest (-52 mV, set
through Trial.v_start), the noise is as now, the biased set and groups are as in
state.py, all neurons of a group share one bias, and biases may range from -15 to
+15 mV. No stimulus is given in any run. Only seeds 1001-1999 are used (inside the
calibration range 1-99,999): tuning seeds count up from 1001, validation seeds are
blocks of 10 counting down from 1990 (1990-1999 first), so the two never overlap.

Each tuning round runs --per-round no-stimulus 1.5 s trials on fresh seeds, measures
every group's mean rate in 0.5-1.5 s, and updates each group's bias by
    delta = gain * (ln(2 Hz) - ln(rate + eps))  mV, clipped to +/- max_step,
then clips biases to [-15, 15] mV. A trial whose mean biased rate in 0.5-1.5 s is over
6 Hz is a runaway: the groups above 4 Hz in that trial get their bias lowered by
--runaway-step, the other groups are updated only from the non-runaway trials (held
if fewer than two), and the gain is shrunk. When a round's average meets the STAGE1
definition, the biases are checked on 10 fresh seeds; the first set that passes ends
the run. Otherwise the run stops after --minutes of wall time and a final validation
of the latest biases says how close it got.

Group biases are saved after every round to <out stem>_bias.npy (one value per group,
mV, in the order of numpy.unique of the group labels of state.biased_neurons), and the
round log to --out, so a restart resumes.

Usage:
    python phantom/calib_feasibility.py --comp C --con P --annot A [--minutes 60]
"""

import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second

sys.path.insert(0, str(Path(__file__).resolve().parent))
import state  # noqa: E402
from runner import Runner, Trial  # noqa: E402

TARGET = 2.0          # Hz
BAND = (1.0, 4.0)     # factor of 2
MEAN_BAND = (1.5, 2.5)  # within 25%
BIAS_LIM = 15.0       # mV
RUNAWAY_HZ = 6.0
DURATION = 1.5
WIN = (0.5, 1.5)
V_REST = -52e-3
SEED_TUNE_FIRST = 2001
SEED_VAL_LAST = 2999
N_VAL = 10
READOUTS = {
    'Scapula': [720575940626826288, 720575940624600840],
    'Roundup': [720575940607272649, 720575940623211725],
    'MN9': [720575940660219265, 720575940618238523],
}
NOTE = ('EXPLORATORY feasibility test, rerun of calib_feasibility.py with Kenyon cells (every neuron '
        'whose annotation cell_type starts with KC) removed from the biased set: no bias, no noise. '
        'All neurons start at -52 mV, per-group bias in [-15, 15] mV, seeds 2001-2999, no stimulus. '
        'Non-KC groups warm-started from calib_feasibility_bias.npy. Not part of the pre-registered '
        'analysis; nothing here is the calibrated state of STAGE1.md.')

_W = {}


def kc_mask(ids, annot):
    ann = pd.read_csv(annot, sep='\t', low_memory=False).set_index('root_id')
    ct = ann['cell_type'].reindex(ids)
    return ct.astype(str).str.startswith('KC').to_numpy() & ct.notna().to_numpy()


def biased_nokc(comp, annot):
    """state.biased_neurons without the Kenyon cells (same format)."""
    b = state.biased_neurons(comp, annot)
    keep = ~kc_mask(b['ids'], annot)
    return {'ids': b['ids'][keep], 'groups': b['groups'][keep]}


def _init(comp, con, annot, lock=None):
    # Builds are done one at a time (lock): two simultaneous builds exceed 8 GB.
    if lock is not None:
        with lock:
            _init(comp, con, annot)
        return
    ids = state.neuron_order(comp)
    b = biased_nokc(comp, annot)
    _W['ids'] = ids
    _W['bids'] = b['ids']
    _W['isb'] = np.isin(ids, b['ids'])
    _W['runner'] = Runner(comp, con, input_pool_ids=[int(ids[0])], bias=True,
                          noise_ids=b['ids'])
    _W['key'] = None


def _trial(args):
    """One no-stimulus trial; returns per-neuron spike counts in the window (all
    neurons, completeness order) and the mean biased rate in 0-0.5 s."""
    seed, neuron_bias_mv, key = args
    r = _W['runner']
    if _W['key'] != key:
        full = np.zeros(len(_W['ids']))
        full[_W['isb']] = neuron_bias_mv * 1e-3
        r.set_bias(full)
        _W['key'] = key
    nc, ns = state.noise_events(seed, len(_W['bids']), DURATION)
    t = Trial(v_start=np.full(len(_W['ids']), V_REST), noise_channels=nc, noise_steps=ns)
    t0 = time.time()
    sp, _ = r.run(t, DURATION * second)
    wall = time.time() - t0
    pos = pd.Index(_W['ids']).get_indexer(sp.flywire_id.to_numpy())
    tt = sp.t.to_numpy()
    w = (tt >= WIN[0]) & (tt < WIN[1])
    counts = np.bincount(pos[w], minlength=len(_W['ids'])).astype(np.int32)
    early = np.bincount(pos[tt < 0.5], minlength=len(_W['ids']))
    early_rate = float(early[_W['isb']].sum() / (_W['isb'].sum() * 0.5))
    return seed, counts, early_rate, wall


def group_stats(rate_g, gsize):
    """STAGE1 definition numbers from group mean rates."""
    nb = gsize.sum()
    inband = (rate_g >= BAND[0]) & (rate_g <= BAND[1])
    return {
        'frac_neurons_in_band_groups': float(gsize[inband].sum() / nb),
        'mean_rate_biased_Hz': float((rate_g * gsize).sum() / nb),
        'groups_in_band': int(inband.sum()),
        'groups_low': int((rate_g < BAND[0]).sum()),
        'groups_high': int((rate_g > BAND[1]).sum()),
        'neurons_low': int(gsize[rate_g < BAND[0]].sum()),
        'neurons_high': int(gsize[rate_g > BAND[1]].sum()),
    }


def meets(st, bias):
    return (st['frac_neurons_in_band_groups'] >= 0.9
            and MEAN_BAND[0] <= st['mean_rate_biased_Hz'] <= MEAN_BAND[1]
            and bool(np.all(np.abs(bias) <= BIAS_LIM)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--annot', required=True)
    ap.add_argument('--out', default='phantom/results/calib_feasibility_nokc.json')
    ap.add_argument('--minutes', type=float, default=60.0)
    ap.add_argument('--per-round', type=int, default=4)
    ap.add_argument('--workers', type=int, default=1)  # 2 builds do not fit in 8 GB
    ap.add_argument('--start-mv', type=float, default=1.0)
    ap.add_argument('--warm', default='phantom/results/calib_feasibility_bias.npy')
    ap.add_argument('--gain', type=float, default=0.3)      # mV per unit of ln rate
    ap.add_argument('--eps', type=float, default=0.25)      # Hz
    ap.add_argument('--max-step', type=float, default=0.75)  # mV
    ap.add_argument('--runaway-step', type=float, default=1.0)  # mV
    ap.add_argument('--backoff-excitatory-only', action='store_true',
                    help='runaway back-off only for groups whose neurons are mostly excitatory '
                         '(sign of summed outgoing weights)')
    ap.add_argument('--reset-gain', type=float, default=None,
                    help='on resume, set the current gain to this value')
    ap.add_argument('--progress', default='phantom/results/calib_feasibility_nokc_progress.log')
    args = ap.parse_args()

    out = Path(args.out)
    bias_path = out.with_name(out.stem + '_bias.npy')
    prog = open(args.progress, 'a')

    def log(msg):
        line = f'{time.strftime("%H:%M:%S")} {msg}'
        print(line, flush=True)
        prog.write(line + '\n')
        prog.flush()

    ids = state.neuron_order(args.comp)
    b = biased_nokc(args.comp, args.annot)
    bids = b['ids']
    isb = np.isin(ids, bids)
    glabels, ginv = np.unique(b['groups'].to_numpy().astype(str), return_inverse=True)
    G = len(glabels)
    gsize = np.bincount(ginv, minlength=G).astype(float)
    log(f'biased {len(bids)} groups {G}')

    if out.exists() and bias_path.exists():
        res = json.loads(out.read_text())
        bias = np.load(bias_path)
        log(f'resume at round {len(res["rounds"])}, elapsed {res["elapsed_s"]:.0f} s')
        change = {k: v for k, v in vars(args).items() if res['settings'].get(k) != v}
        if args.reset_gain is not None:
            res['gain'] = args.reset_gain
        if change:
            res.setdefault('method_changes', []).append(
                {'from_round': len(res['rounds']), 'changed': change})
            res['settings'].update(vars(args))
            log(f'method change: {change}')
    else:
        res = {'note': NOTE, 'settings': vars(args), 'group_order': 'numpy.unique of state.biased_neurons groups',
               'rounds': [], 'validations': [], 'elapsed_s': 0.0, 'next_tune_seed': SEED_TUNE_FIRST,
               'next_val_block_end': SEED_VAL_LAST, 'gain': args.gain, 'status': 'running'}
        bias = np.full(G, args.start_mv)
        if args.warm:
            ball = state.biased_neurons(args.comp, args.annot)
            gl_old = np.unique(ball['groups'].to_numpy().astype(str))
            old = np.load(args.warm)
            assert len(old) == len(gl_old)
            m = dict(zip(gl_old, old))
            bias = np.array([m.get(g, args.start_mv) for g in glabels])
            res['warm_start'] = {'file': args.warm, 'groups_found': int(sum(g in m for g in glabels))}
            log(f'warm start from {args.warm}: {res["warm_start"]["groups_found"]} of {G} groups')
    gain = res['gain']

    # Group sign: excitatory if the summed outgoing weight of its neurons is >= 0.
    con = pd.read_parquet(args.con, columns=['Presynaptic_Index', 'Excitatory x Connectivity'])
    wsum = np.bincount(con['Presynaptic_Index'].to_numpy(),
                       weights=con['Excitatory x Connectivity'].to_numpy(), minlength=len(ids))
    del con
    exc_g = np.bincount(ginv, weights=(wsum[isb] >= 0).astype(float), minlength=G) / gsize >= 0.5
    log(f'excitatory groups {int(exc_g.sum())} of {G}')

    def save():
        np.save(bias_path, bias)
        tmp = out.with_suffix('.tmp')
        tmp.write_text(json.dumps(res, indent=1))
        tmp.replace(out)

    if args.workers > 1:
        ctx = mp.get_context('spawn')
        lock = ctx.Lock()
        pool = ctx.Pool(args.workers, initializer=_init,
                        initargs=(args.comp, args.con, args.annot, lock))
    else:
        _init(args.comp, args.con, args.annot)
        pool = None
    t_session = time.time()
    base_elapsed = res['elapsed_s']

    def elapsed():
        return base_elapsed + (time.time() - t_session)

    def run_seeds(seeds):
        nb_mv = bias[ginv]
        key = hash(nb_mv.tobytes())
        jobs = [(s, nb_mv, key) for s in seeds]
        outs = pool.map(_trial, jobs, chunksize=1) if pool else [_trial(j) for j in jobs]
        outs.sort(key=lambda o: o[0])
        trials = []
        for seed, counts, early, wall in outs:
            cb = counts[isb].astype(float)  # spikes in 1 s window = Hz
            rate_g = np.bincount(ginv, weights=cb, minlength=G) / gsize
            mean_b = float(cb.mean())
            trials.append({'seed': int(seed), 'rate_g': rate_g, 'mean_biased_Hz': mean_b,
                           'early_mean_biased_Hz': early, 'runaway': mean_b > RUNAWAY_HZ,
                           'counts_all': counts, 'wall_s': wall})
        return trials

    def validate(label):
        end = res['next_val_block_end']
        seeds = list(range(end - N_VAL + 1, end + 1))
        res['next_val_block_end'] = end - N_VAL
        assert seeds[0] > res['next_tune_seed'] + 50, 'seed ranges would meet'
        log(f'validation {label} on seeds {seeds[0]}-{seeds[-1]}')
        tr = run_seeds(seeds)
        rate_g = np.mean([t['rate_g'] for t in tr], axis=0)
        st = group_stats(rate_g, gsize)
        st['n_runaway'] = int(sum(t['runaway'] for t in tr))
        st['bias_in_limits'] = bool(np.all(np.abs(bias) <= BIAS_LIM))
        st['meets_definition'] = meets(st, bias)
        st['seeds'] = seeds
        st['label'] = label
        st['round'] = len(res['rounds'])
        st['trial_mean_biased_Hz'] = [round(t['mean_biased_Hz'], 4) for t in tr]
        # Readouts (information only).
        allc = np.mean([t['counts_all'] for t in tr], axis=0)
        pos = pd.Index(ids)
        st['readout_rates_Hz'] = {k: {str(f): float(allc[pos.get_loc(f)]) for f in v}
                                  for k, v in READOUTS.items()}
        st['readout_biased'] = {k: [bool(isb[pos.get_loc(f)]) for f in v] for k, v in READOUTS.items()}
        iskc = kc_mask(ids, args.annot)
        st['kc_mean_rate_Hz_per_trial'] = [round(float(t['counts_all'][iskc].mean()), 4) for t in tr]
        st['per_trial_readout_spikes'] = {
            str(t['seed']): {k: [int(t['counts_all'][pos.get_loc(f)]) for f in v] for k, v in READOUTS.items()}
            for t in tr}
        st['per_trial_runaway'] = [bool(t['runaway']) for t in tr]
        res['validations'].append(st)
        res['_last_val_rate_g'] = rate_g.tolist()
        save()
        log(f'validation result: frac {st["frac_neurons_in_band_groups"]:.3f} mean '
            f'{st["mean_rate_biased_Hz"]:.3f} runaways {st["n_runaway"]} meets {st["meets_definition"]}')
        return st

    while res['status'] == 'running':
        if elapsed() > args.minutes * 60:
            res['status'] = 'time_limit'
            break
        seeds = list(range(res['next_tune_seed'], res['next_tune_seed'] + args.per_round))
        res['next_tune_seed'] += args.per_round
        tr = run_seeds(seeds)
        ok = [t for t in tr if not t['runaway']]
        bad = [t for t in tr if t['runaway']]
        rnd = {'round': len(res['rounds']), 'seeds': seeds,
               'trial_mean_biased_Hz': [round(t['mean_biased_Hz'], 4) for t in tr],
               'runaway_seeds': [t['seed'] for t in bad], 'gain': gain,
               'bias_before': {'mean': float(np.average(bias, weights=gsize)),
                               'min': float(bias.min()), 'max': float(bias.max())}}
        if ok:
            rate_g = np.mean([t['rate_g'] for t in ok], axis=0)
            st = group_stats(rate_g, gsize)
            rnd.update(st)
            rnd['meets_on_round_avg'] = meets(st, bias) and not bad
        else:
            rnd['meets_on_round_avg'] = False
        delta = np.zeros(G)
        if len(ok) >= 2 or (ok and not bad):
            delta = gain * (np.log(TARGET) - np.log(rate_g + args.eps))
            delta = np.clip(delta, -args.max_step, args.max_step)
        if bad:
            hot = np.zeros(G, bool)
            for t in bad:
                hot |= t['rate_g'] > BAND[1]
            if args.backoff_excitatory_only:
                hot &= exc_g
            delta[hot] = np.minimum(delta[hot], -args.runaway_step)
            rnd['runaway_backoff_groups'] = int(hot.sum())
            rnd['runaway_backoff_neurons'] = int(gsize[hot].sum())
            gain = max(0.1, gain * 0.8)
        else:
            gain = min(args.gain, gain * 1.05)
        bias_prev = bias.copy()
        bias = np.clip(bias + delta, -BIAS_LIM, BIAS_LIM)
        res['gain'] = gain
        res['elapsed_s'] = elapsed()
        rnd['elapsed_s'] = res['elapsed_s']
        res['rounds'].append(rnd)
        save()
        log(f'round {rnd["round"]} seeds {seeds[0]}-{seeds[-1]} rates {rnd["trial_mean_biased_Hz"]} '
            f'frac {rnd.get("frac_neurons_in_band_groups", float("nan")):.3f} '
            f'low {rnd.get("neurons_low")} high {rnd.get("neurons_high")} runaway {len(bad)} '
            f'gain {gain:.3f} bias mean {np.average(bias, weights=gsize):.2f} '
            f'[{bias.min():.2f}, {bias.max():.2f}] t {res["elapsed_s"]:.0f}s')
        if rnd['meets_on_round_avg']:
            # The update has already moved the biases; validate the set that met.
            bias_next = bias
            bias = bias_prev
            st = validate(f'after round {rnd["round"]}')
            if st['meets_definition']:
                res['status'] = 'met'
            else:
                bias = bias_next
                save()

    if res['status'] == 'time_limit':
        log('time limit reached; final validation of the latest biases')
        validate('final (time limit)')
    res['elapsed_s'] = elapsed()
    if pool:
        pool.close()
        pool.join()

    # Summary of the validated (last) bias set.
    rate_g = np.array(res.pop('_last_val_rate_g'))
    v = res['validations'][-1]
    lo = (rate_g < BAND[0])
    hi = (rate_g > BAND[1])
    q = [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1]
    res['summary'] = {
        'status': res['status'],
        'rounds': len(res['rounds']),
        'compute_wall_min': res['elapsed_s'] / 60,
        'tuning_trials': sum(len(r['seeds']) for r in res['rounds']),
        'tuning_runaway_trials': sum(len(r['runaway_seeds']) for r in res['rounds']),
        'validation': {k: v[k] for k in ('frac_neurons_in_band_groups', 'mean_rate_biased_Hz',
                                         'bias_in_limits', 'n_runaway', 'meets_definition', 'seeds')},
        'bias_distribution_mV': {
            'groups_negative': int((bias < 0).sum()),
            'neurons_negative': int(gsize[bias < 0].sum()),
            'groups_at_minus15': int((bias <= -BIAS_LIM + 1e-9).sum()),
            'groups_at_plus15': int((bias >= BIAS_LIM - 1e-9).sum()),
            'quantiles_by_group': dict(zip([str(x) for x in q], np.quantile(bias, q).round(3).tolist())),
            'mean_neuron_weighted': float(np.average(bias, weights=gsize)),
        },
        'kc_mean_rate_Hz_per_trial': v['kc_mean_rate_Hz_per_trial'],
        'per_trial_readout_spikes': v['per_trial_readout_spikes'],
        'per_trial_runaway': v['per_trial_runaway'],
        'biased_neurons': int(gsize.sum()), 'groups': int(G),
        'missing_band': {
            'groups_low': int(lo.sum()), 'neurons_low': int(gsize[lo].sum()),
            'groups_high': int(hi.sum()), 'neurons_high': int(gsize[hi].sum()),
            'low_rate_quantiles_Hz': (np.quantile(rate_g[lo], q).round(3).tolist() if lo.any() else []),
            'high_rate_quantiles_Hz': (np.quantile(rate_g[hi], q).round(3).tolist() if hi.any() else []),
            'low_groups_at_plus15': int((lo & (bias >= BIAS_LIM - 1e-9)).sum()),
            'high_groups_at_minus15': int((hi & (bias <= -BIAS_LIM + 1e-9)).sum()),
            'largest_low_groups': {str(glabels[i]): [int(gsize[i]), round(float(rate_g[i]), 3), round(float(bias[i]), 2)]
                                   for i in np.argsort(-gsize * lo)[:10] if lo[i]},
            'largest_high_groups': {str(glabels[i]): [int(gsize[i]), round(float(rate_g[i]), 3), round(float(bias[i]), 2)]
                                    for i in np.argsort(-gsize * hi)[:10] if hi[i]},
        },
        'readout_rates_Hz_validation': v['readout_rates_Hz'],
        'readout_biased': v['readout_biased'],
    }
    np.save(bias_path, bias)
    out.write_text(json.dumps(res, indent=1))
    log(json.dumps(res['summary'], indent=1))


if __name__ == '__main__':
    main()
