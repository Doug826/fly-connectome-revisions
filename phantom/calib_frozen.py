"""Stage 1 calibration on the frozen settings, exactly as written in
phantom/exploratory/FROZEN_CALIBRATION_RULE.md (committed before any run).

Biased set with Kenyon cells, uniform -52..-45 mV starting voltages, noise, per-group
bias in [0, 15] mV, no stimulus. 2 Hz state first, then 5 Hz. Saves after every round;
a restart resumes. The gate is not run.

Usage:
    python phantom/calib_frozen.py --comp C --con P --annot A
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

DURATION = 1.5
WIN = (0.5, 1.5)
BIAS_LIM = 15.0
PER_ROUND = 8
GAIN0, GAIN_MIN, GAIN_MAX = 0.3, 0.1, 0.5
MAX_STEP = 1.0
BACKOFF = 0.5
BUDGET_MIN = 45.0
VALIDATE_AFTER_MIN = 40.0
STATES = [  # name, target Hz, first tuning seed, validation seeds
    ('2Hz', 2.0, 4001, list(range(4900, 4920))),
    ('5Hz', 5.0, 5001, list(range(5900, 5920))),
]
READOUTS = {
    'Scapula': [720575940626826288, 720575940624600840],
    'Roundup': [720575940607272649, 720575940623211725],
    'MN9': [720575940660219265, 720575940618238523],
}
NOTE = 'Stage 1 calibration on the frozen settings (official outcome run)'
OUT = Path('phantom/results/calib_frozen.json')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--annot', required=True)
    args = ap.parse_args()
    T0 = time.time()
    prog = open('phantom/results/calib_frozen_progress.log', 'a')

    def log(msg):
        line = f'{time.strftime("%H:%M:%S")} {msg}'
        print(line, flush=True)
        prog.write(line + '\n')
        prog.flush()

    ids = state.neuron_order(args.comp)
    N = len(ids)
    b = state.biased_neurons(args.comp, args.annot)
    bids = b['ids']
    isb = np.isin(ids, bids)
    assert len(bids) == 44066
    glabels, ginv = np.unique(b['groups'].to_numpy().astype(str), return_inverse=True)
    G = len(glabels)
    assert G == 8645
    gsize = np.bincount(ginv, minlength=G).astype(float)
    log(f'biased {len(bids)} groups {G}')

    ann = pd.read_csv(args.annot, sep='\t', low_memory=False).set_index('root_id')
    ct = ann['cell_type'].reindex(ids)
    iskc = ct.astype(str).str.startswith('KC').to_numpy() & ct.notna().to_numpy()
    del ann
    con = pd.read_parquet(args.con, columns=['Presynaptic_Index', 'Excitatory x Connectivity'])
    wsum = np.bincount(con['Presynaptic_Index'].to_numpy(),
                       weights=con['Excitatory x Connectivity'].to_numpy(), minlength=N)
    del con
    exc_g = np.bincount(ginv, weights=(wsum[isb] >= 0).astype(float), minlength=G) / gsize >= 0.5
    log(f'excitatory groups {int(exc_g.sum())} of {G}')
    pos = pd.Index(ids)

    if OUT.exists():
        res = json.loads(OUT.read_text())
        res['restarts'] = res.get('restarts', 0) + 1
        log('resume')
    else:
        res = {'note': NOTE, 'rule': 'phantom/exploratory/FROZEN_CALIBRATION_RULE.md',
               'settings': {'per_round': PER_ROUND, 'gain_start': GAIN0, 'gain_min': GAIN_MIN,
                            'gain_max': GAIN_MAX, 'max_step_mV': MAX_STEP, 'backoff_mV': BACKOFF,
                            'budget_min': BUDGET_MIN, 'validate_after_min': VALIDATE_AFTER_MIN,
                            'bias_limits_mV': [0, BIAS_LIM], 'start_bias_mV': 0.0,
                            'comp': args.comp, 'con': args.con, 'annot': args.annot},
               'group_order': 'numpy.unique of group labels of the biased set',
               'states': {}, 'outcome': None}

    runner = Runner(args.comp, args.con, input_pool_ids=[int(ids[0])], bias=True, noise_ids=bids)
    log(f'network built, {time.time() - T0:.0f} s (not counted in the state budgets)')

    def save():
        tmp = OUT.with_suffix('.tmp')
        tmp.write_text(json.dumps(res, indent=1))
        tmp.replace(OUT)

    def run_seeds(bias, seeds, target):
        full = np.zeros(N)
        full[isb] = bias[ginv] * 1e-3
        runner.set_bias(full)
        out = []
        for s in seeds:
            nc, ns = state.noise_events(s, len(bids), DURATION)
            t = Trial(v_start=state.starting_voltages(s, N), noise_channels=nc, noise_steps=ns)
            t0 = time.time()
            sp, _ = runner.run(t, DURATION * second)
            wall = time.time() - t0
            p = pos.get_indexer(sp.flywire_id.to_numpy())
            tt = sp.t.to_numpy()
            w = (tt >= WIN[0]) & (tt < WIN[1])
            counts = np.bincount(p[w], minlength=N).astype(np.int32)
            cb = counts[isb].astype(float)
            mean_b = float(cb.mean())  # spikes per neuron over a 1 s window = Hz
            out.append({'seed': int(s), 'rate_g': np.bincount(ginv, weights=cb, minlength=G) / gsize,
                        'mean_biased_Hz': mean_b, 'runaway': mean_b > 3 * target,
                        'counts': counts, 'wall_s': wall})
        return out

    def stats(rate_g, target):
        lo, hi = target / 2, target * 2
        inband = (rate_g >= lo) & (rate_g <= hi)
        return {'frac_neurons_in_band_groups': float(gsize[inband].sum() / gsize.sum()),
                'mean_rate_biased_Hz': float((rate_g * gsize).sum() / gsize.sum()),
                'groups_in_band': int(inband.sum()), 'groups_low': int((rate_g < lo).sum()),
                'groups_high': int((rate_g > hi).sum()),
                'neurons_low': int(gsize[rate_g < lo].sum()),
                'neurons_high': int(gsize[rate_g > hi].sum())}

    def meets(st, target, bias):
        return (st['frac_neurons_in_band_groups'] >= 0.9
                and 0.75 * target <= st['mean_rate_biased_Hz'] <= 1.25 * target
                and bool(np.all((bias >= 0) & (bias <= BIAS_LIM))))

    for name, target, seed0, val_seeds in STATES:
        sres = res['states'].get(name)
        bpath = Path(f'phantom/results/calib_frozen_{name}_bias.npy')
        if sres is None:
            sres = {'target_Hz': target, 'rounds': [], 'validation': None, 'elapsed_s': 0.0,
                    'next_tune_seed': seed0, 'gain': GAIN0, 'status': 'running',
                    'val_seeds': val_seeds, 'trial_log': []}
            res['states'][name] = sres
            np.save(bpath, np.zeros(G))
        if sres['status'] in ('passed', 'failed'):
            if sres['status'] == 'passed':
                break
            continue
        bias = np.load(bpath)
        gain = sres['gain']
        base_el = sres['elapsed_s']
        t_state = time.time()
        eps = 0.125 * target

        def elapsed():
            return base_el + (time.time() - t_state)

        reason = sres.get('validation_reason')
        while sres['status'] == 'running':
            if elapsed() > VALIDATE_AFTER_MIN * 60:
                reason = 'budget (about 40 min used)'
                break
            seeds = list(range(sres['next_tune_seed'], sres['next_tune_seed'] + PER_ROUND))
            assert seeds[-1] < val_seeds[0]
            sres['next_tune_seed'] += PER_ROUND
            tr = run_seeds(bias, seeds, target)
            ok = [t for t in tr if not t['runaway']]
            bad = [t for t in tr if t['runaway']]
            st_all = stats(np.mean([t['rate_g'] for t in tr], axis=0), target)
            rnd = {'round': len(sres['rounds']), 'seeds': seeds, 'gain': gain,
                   'trial_mean_biased_Hz': [round(t['mean_biased_Hz'], 4) for t in tr],
                   'trial_runaway': [bool(t['runaway']) for t in tr],
                   'runaway_seeds': [t['seed'] for t in bad], 'all_trials': st_all,
                   'bias_before': {'mean': float(np.average(bias, weights=gsize)),
                                   'min': float(bias.min()), 'max': float(bias.max())}}
            rnd['meets_on_round_avg'] = meets(st_all, target, bias)
            delta = np.zeros(G)
            if len(ok) >= 2:
                rate_ok = np.mean([t['rate_g'] for t in ok], axis=0)
                rnd['non_runaway'] = stats(rate_ok, target)
                delta = np.clip(gain * (np.log(target) - np.log(rate_ok + eps)), -MAX_STEP, MAX_STEP)
            backoff = []
            for t in bad:
                hot = (t['rate_g'] > 3 * target) & exc_g
                delta[hot] -= BACKOFF
                backoff.append({'seed': t['seed'], 'groups': int(hot.sum()),
                                'neurons': int(gsize[hot].sum())})
            rnd['runaway_backoff'] = backoff
            gain = max(GAIN_MIN, gain * 0.8) if bad else min(GAIN_MAX, gain * 1.05)
            bias_prev = bias.copy()
            bias = np.clip(bias + delta, 0.0, BIAS_LIM)
            sres['gain'] = gain
            sres['elapsed_s'] = elapsed()
            rnd['elapsed_s'] = sres['elapsed_s']
            sres['rounds'].append(rnd)
            sres['trial_log'] += [{'phase': 'tune', 'round': rnd['round'], 'seed': t['seed'],
                                   'mean_biased_Hz': round(t['mean_biased_Hz'], 4),
                                   'runaway': bool(t['runaway'])} for t in tr]
            if rnd['meets_on_round_avg'] and not bad:
                bias = bias_prev
                sres['status'] = 'validating'
                reason = f'converged at round {rnd["round"]}'
            np.save(bpath, bias)
            save()
            log(f'[{name}] round {rnd["round"]} seeds {seeds[0]}-{seeds[-1]} rates '
                f'{rnd["trial_mean_biased_Hz"]} frac {st_all["frac_neurons_in_band_groups"]:.3f} '
                f'mean {st_all["mean_rate_biased_Hz"]:.3f} runaway {len(bad)} gain {gain:.3f} '
                f'bias mean {np.average(bias, weights=gsize):.2f} [{bias.min():.2f}, {bias.max():.2f}] '
                f't {sres["elapsed_s"]:.0f}s')

        if reason is None:
            reason = 'resumed'
        sres['status'] = 'validating'
        sres['validation_reason'] = reason
        np.save(bpath, bias)
        save()
        log(f'[{name}] validation ({reason}) on seeds {val_seeds[0]}-{val_seeds[-1]}')
        tr = run_seeds(bias, val_seeds, target)
        st = stats(np.mean([t['rate_g'] for t in tr], axis=0), target)
        nrun = int(sum(t['runaway'] for t in tr))
        st['n_runaway'] = nrun
        st['bias_in_limits'] = bool(np.all((bias >= 0) & (bias <= BIAS_LIM)))
        st['passed'] = bool(meets(st, target, bias))
        st['seeds'] = val_seeds
        st['reason'] = reason
        st['rounds_before'] = len(sres['rounds'])
        st['per_trial'] = [{
            'seed': t['seed'], 'mean_biased_Hz': round(t['mean_biased_Hz'], 4),
            'runaway': bool(t['runaway']),
            'biased_neurons_spiking': int((t['counts'][isb] > 0).sum()),
            'kc_mean_Hz': round(float(t['counts'][iskc].mean()), 4),
            'spikes_0.5_1.5s': {k: [int(t['counts'][pos.get_loc(f)]) for f in v]
                                for k, v in READOUTS.items()}} for t in tr]
        sres['validation'] = st
        sres['trial_log'] += [{'phase': 'validate', 'seed': p['seed'],
                               'mean_biased_Hz': p['mean_biased_Hz'], 'runaway': p['runaway']}
                              for p in st['per_trial']]
        sres['elapsed_s'] = elapsed()
        sres['status'] = 'passed' if st['passed'] else 'failed'
        rate_g = np.mean([t['rate_g'] for t in tr], axis=0)
        q = [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1]
        sres['summary'] = {
            'rounds': len(sres['rounds']), 'compute_wall_min': sres['elapsed_s'] / 60,
            'tuning_trials': sum(len(r['seeds']) for r in sres['rounds']),
            'tuning_runaway_trials': sum(len(r['runaway_seeds']) for r in sres['rounds']),
            'groups_at_0': int((bias <= 1e-9).sum()), 'neurons_at_0': int(gsize[bias <= 1e-9].sum()),
            'groups_at_15': int((bias >= BIAS_LIM - 1e-9).sum()),
            'neurons_at_15': int(gsize[bias >= BIAS_LIM - 1e-9].sum()),
            'bias_quantiles_by_group': dict(zip([str(x) for x in q], np.quantile(bias, q).round(3).tolist())),
            'bias_mean_neuron_weighted': float(np.average(bias, weights=gsize)),
            'kc_mean_Hz_validation': float(np.mean([p['kc_mean_Hz'] for p in st['per_trial']]))}
        save()
        log(f'[{name}] {sres["status"]}: ' + json.dumps({k: st[k] for k in (
            'frac_neurons_in_band_groups', 'mean_rate_biased_Hz', 'bias_in_limits', 'n_runaway')}))
        if st['passed']:
            break

    states = res['states']
    if any(s['status'] == 'passed' for s in states.values()):
        res['outcome'] = 'A state was calibrated: ' + ', '.join(
            k for k, s in states.items() if s['status'] == 'passed') + '. Gate not run.'
    elif all(s['status'] == 'failed' for s in states.values()) and len(states) == 2:
        res['outcome'] = 'No specified state passed calibration (STAGE1 section 3).'
    save()
    log(f'done: {res["outcome"]}')


if __name__ == '__main__':
    main()
