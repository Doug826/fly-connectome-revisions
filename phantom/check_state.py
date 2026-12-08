"""State check: the circuit-state helpers and the runner's noise path.

Checks, for the plan in phantom/prereg/STAGE1.md sections 3 and 9:
 1. the biased set and calibration groups (44,066 neurons in 8,645 groups);
 2. starting voltages: every neuron, all within [-52, -45] mV, fixed by seed;
 3. noise events: fixed by seed, different across seeds, only on biased
    neurons, about 50 Hz for each sign;
 4. same seed, two conditions: identical noise and starting voltages, and a
    neuron stimulated in both gets an identical input train;
 5. the noise path in the runner: built with noise but fed no noise events it
    gives the same spikes as the runner without noise; noise reaches only
    biased neurons and every kick lands as planned (voltage replay);
 6. same seed, same condition, run twice: identical spikes;
 7. a sanity run (zero bias, noise on, 1.5 s, no stimulus): mean rate of the
    biased neurons and wall time per simulated second, with and without noise.

Results are saved after each step to --out; with --resume, finished steps are
read back and skipped (network runs are redone only if their step is missing).

Usage:
    python phantom/check_state.py --comp PATH --con PATH --annot PATH
"""

import argparse
import gc
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import brian2
from brian2 import second

sys.path.insert(0, str(Path(__file__).resolve().parent))
import state  # noqa: E402
from runner import Runner, Trial  # noqa: E402

PHANTOM = [720575940637763135, 720575940616103218]
SCAPULA = [720575940626826288, 720575940624600840]
SEED = 1          # calibration range (STAGE1.md section 9)
SEED_OTHER = 2
DURATION = 1.5    # s
T_MBR = 20e-3     # s, authors' membrane time constant
V_0 = -52e-3      # V


def save(out, res):
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(json.dumps(res, indent=1))


def spike_set(sp):
    return set(zip(sp.flywire_id.astype(np.int64).tolist(), sp.step.astype(np.int64).tolist()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--annot', required=True)
    ap.add_argument('--out', default='phantom/results/state_check.json')
    ap.add_argument('--resume', action='store_true')
    args = ap.parse_args()

    res = {'brian2': brian2.__version__, 'seed': SEED, 'duration_s': DURATION, 'checks': {}}
    if args.resume and Path(args.out).exists():
        res = json.loads(Path(args.out).read_text())
    chk = res['checks']

    def done(key, row):
        chk[key] = row
        save(args.out, res)
        print(key, json.dumps(row), flush=True)

    ids = state.neuron_order(args.comp)
    n = len(ids)
    b = state.biased_neurons(args.comp, args.annot)
    bids = b['ids']
    nb = len(bids)
    ann = pd.read_csv(args.annot, sep='\t', low_memory=False, usecols=['root_id', 'super_class'])

    # 1. Biased set and groups.
    if 'biased_set' not in chk:
        n_groups = int(b['groups'].nunique())
        done('biased_set', {
            'neurons_biased': nb, 'groups': n_groups,
            'expected': [44066, 8645],
            'neurons_missing_from_annotations': b['n_missing_annotation'],
            'missing_treated_as': 'biased (super_class unknown), each its own group, as in wiring_choices.py',
            'untyped_own_groups': b['n_untyped'],
            'duplicate_root_ids_in_annotations': int(ann.root_id.duplicated().sum()),
            'order_is_completeness_order': bool(np.all(np.diff(np.flatnonzero(np.isin(ids, bids))) > 0)),
            'pass': nb == 44066 and n_groups == 8645,
        })

    # 2. Starting voltages.
    if 'starting_voltages' not in chk:
        v1 = state.starting_voltages(SEED, n)
        v1b = state.starting_voltages(SEED, n)
        v2 = state.starting_voltages(SEED_OTHER, n)
        ok = (len(v1) == n and np.all(v1 >= -52e-3) and np.all(v1 <= -45e-3)
              and np.array_equal(v1, v1b) and not np.array_equal(v1, v2))
        done('starting_voltages', {
            'neurons_covered': int(len(v1)), 'neurons_in_model': n,
            'min_mV': float(v1.min() * 1e3), 'max_mV': float(v1.max() * 1e3),
            'mean_mV': float(v1.mean() * 1e3),
            'same_seed_identical': bool(np.array_equal(v1, v1b)),
            'other_seed_differs': bool(not np.array_equal(v1, v2)),
            'pass': bool(ok),
        })

    # 3. Noise events.
    if 'noise_events' not in chk:
        c1, s1 = state.noise_events(SEED, nb, DURATION)
        c1b, s1b = state.noise_events(SEED, nb, DURATION)
        c2, s2 = state.noise_events(SEED_OTHER, nb, DURATION)
        same = np.array_equal(c1, c1b) and np.array_equal(s1, s1b)
        differ = not (len(c1) == len(c2) and np.array_equal(c1, c2) and np.array_equal(s1, s2))
        counts = np.bincount(c1, minlength=2 * nb)
        plus, minus = counts[:nb], counts[nb:]
        rate_plus = plus.sum() / (nb * DURATION)
        rate_minus = minus.sum() / (nb * DURATION)
        lam = 50 * DURATION
        # No channel may have two events in one step.
        dup = int(pd.DataFrame({'c': c1, 's': s1}).duplicated().sum())
        n_steps = int(round(DURATION / state.DT))
        in_range = bool(s1.min() >= 0 and s1.max() < n_steps)
        # Same-sign events per neuron: Poisson(75) has mean 75 and variance 75.
        ok = (same and differ and abs(rate_plus / 50 - 1) < 0.02 and abs(rate_minus / 50 - 1) < 0.02
              and dup == 0 and in_range and c1.max() < 2 * nb)
        done('noise_events', {
            'events': int(len(c1)), 'channels': 2 * nb,
            'same_seed_identical': bool(same), 'other_seed_differs': bool(differ),
            'pooled_rate_plus_Hz': float(rate_plus), 'pooled_rate_minus_Hz': float(rate_minus),
            'per_neuron_plus_mean_var': [float(plus.mean()), float(plus.var())],
            'per_neuron_minus_mean_var': [float(minus.mean()), float(minus.var())],
            'poisson_expected_mean_var': [lam, lam * (1 - 50 * state.DT)],
            'per_neuron_min_max_plus': [int(plus.min()), int(plus.max())],
            'per_neuron_min_max_minus': [int(minus.min()), int(minus.max())],
            'corr_plus_minus_counts': float(np.corrcoef(plus, minus)[0, 1]),
            'duplicate_channel_step_events': dup, 'steps_within_trial': in_range,
            'pass': bool(ok),
        })

    # 4. Two conditions of one seed. Conditions differ only in stimulated
    # neurons and cuts; the helpers take no condition argument, so the state is
    # built per condition here exactly as a trial loop would build it.
    cut_pairs = [(p, s) for p in PHANTOM for s in SCAPULA]

    def make_trial(seed, stim, cuts, with_noise=True, v=None):
        v_start = state.starting_voltages(seed, n) if v is None else v
        nc, ns = state.noise_events(seed, nb, DURATION) if with_noise else ([], [])
        ii, tt = state.stimulus_inputs(seed, stim)
        return Trial(input_ids=ii, input_times=tt, cut_pairs=cuts, v_start=v_start,
                     noise_channels=nc, noise_steps=ns)

    conds = {
        'no_stimulus': ([], []),
        'phantom_on': (PHANTOM, []),
        'phantom_on_cut': (PHANTOM, cut_pairs),
        'peacock_on': ([720575940612030899, 720575940623687757,
                        720575940627081534, 720575940618563664], []),
    }
    if 'two_conditions' not in chk:
        ta = make_trial(SEED, *conds['phantom_on'])
        tb = make_trial(SEED, *conds['phantom_on_cut'])
        tc = make_trial(SEED, *conds['no_stimulus'])
        same_noise = all(np.array_equal(x.noise_channels, tc.noise_channels)
                         and np.array_equal(x.noise_steps, tc.noise_steps) for x in (ta, tb))
        same_v = all(np.array_equal(x.v_start, tc.v_start) for x in (ta, tb))
        same_train = (ta.input_ids == tb.input_ids
                      and np.array_equal(ta.input_times, tb.input_times))
        tr = {f: state.stimulus_train(SEED, f) for f in PHANTOM}
        tr2 = {f: state.stimulus_train(SEED_OTHER, f) for f in PHANTOM}
        steps = np.concatenate(list(tr.values()))
        ok = (same_noise and same_v and same_train and len(tc.input_ids) == 0
              and not np.array_equal(tr[PHANTOM[0]], tr[PHANTOM[1]])
              and not np.array_equal(tr[PHANTOM[0]], tr2[PHANTOM[0]]))
        done('two_conditions', {
            'conditions_compared': ['no_stimulus', 'phantom_on', 'phantom_on_cut'],
            'identical_noise': bool(same_noise), 'identical_starting_voltages': bool(same_v),
            'phantom_trains_identical_in_both_conditions': bool(same_train),
            'phantom_events_per_neuron': [int(len(tr[f])) for f in PHANTOM],
            'phantom_event_steps_min_max': [int(steps.min()), int(steps.max())],
            'two_phantom_neurons_differ': bool(not np.array_equal(tr[PHANTOM[0]], tr[PHANTOM[1]])),
            'other_seed_train_differs': bool(not np.array_equal(tr[PHANTOM[0]], tr2[PHANTOM[0]])),
            'pass': bool(ok),
        })

    # 5-7. Network runs.
    need_runs = any(k not in chk for k in
                    ['noise_path_off_equivalence', 'noise_reaches_only_biased',
                     'same_condition_twice', 'sanity_run', 'wall_time'])
    if not need_runs:
        print('all steps done')
        return finish(res, args.out)

    walls = res.setdefault('wall_raw', {})
    tp = make_trial(SEED, *conds['phantom_on'], with_noise=False)
    tn = make_trial(SEED, *conds['no_stimulus'], with_noise=False)
    pool = sorted({f for _, (stim, _) in conds.items() for f in stim})

    # Runner without noise (the checked network, bias term on and zero).
    if 'noise_off' not in walls:
        t0 = time.time()
        r0 = Runner(args.comp, args.con, input_pool_ids=pool, bias=True)
        r0.set_bias(np.zeros(n))
        build0 = time.time() - t0
        t0 = time.time(); sp_off_p, _ = r0.run(tp, DURATION * second); w_p = time.time() - t0
        t0 = time.time(); sp_off_n, _ = r0.run(tn, DURATION * second); w_n = time.time() - t0
        walls['noise_off'] = {'build_s': build0, 'phantom_on_s': w_p, 'no_stimulus_s': w_n,
                              'spikes_phantom_on': len(sp_off_p), 'spikes_no_stimulus': len(sp_off_n)}
        res['_off_phantom_spikes'] = sorted(spike_set(sp_off_p))
        save(args.out, res)
        print('noise off', walls['noise_off'], flush=True)
        del r0
        gc.collect()

    # Runner with noise on every biased neuron. Record voltages for a few
    # biased and a few non-biased neurons of each excluded class.
    sc = ann.drop_duplicates('root_id').set_index('root_id')['super_class']
    rng = np.random.default_rng(12345)  # only picks which neurons to record
    rec_b = [int(x) for x in rng.choice(bids, 20, replace=False)]
    nonb = np.setdiff1d(ids, bids)
    rec_n = []
    sc_nonb = sc.reindex(nonb)
    for cls in state.NO_BIAS:
        members = nonb[(sc_nonb == cls).to_numpy()]
        rec_n += [int(x) for x in rng.choice(members, 5, replace=False)]
    t0 = time.time()
    r1 = Runner(args.comp, args.con, input_pool_ids=pool, bias=True,
                noise_ids=bids, record_v_ids=rec_b + rec_n)
    r1.set_bias(np.zeros(n))
    build1 = time.time() - t0
    print(f'noise runner built in {build1:.0f} s', flush=True)

    # 5a. Built with noise, fed no noise: same spikes as without noise.
    if 'noise_path_off_equivalence' not in chk:
        t0 = time.time(); sp, _ = r1.run(tp, DURATION * second); w = time.time() - t0
        ref = {tuple(x) for x in res['_off_phantom_spikes']}
        new = spike_set(sp)
        done('noise_path_off_equivalence', {
            'trial': 'phantom_on, seed 1 starting voltages, no noise events',
            'spikes_runner_without_noise': len(ref), 'spikes_runner_with_noise_path': len(new),
            'only_in_one': len(ref ^ new), 'wall_s': w,
            'pass': ref == new,
        })

    # 5b. Noise reaches only biased neurons: all neurons start at rest, no
    # stimulus, noise on. Replay each recorded neuron's voltage from its own
    # planned kicks with the exact linear update (valid while g = 0, i.e. no
    # spiking presynaptic partner and no own spike).
    if 'noise_reaches_only_biased' not in chk:
        nc, ns = state.noise_events(SEED, nb, DURATION)
        trest = Trial(v_start=np.full(n, V_0), noise_channels=nc, noise_steps=ns)
        sp, vdf = r1.run(trest, DURATION * second)
        spiked = set(sp.flywire_id.astype(np.int64).tolist())
        spiked_idx = np.array([r1.idx[f] for f in spiked], dtype=np.int64)
        has_spiking_pre = set(np.unique(r1.post[np.isin(r1.pre, spiked_idx)]).tolist())
        tgt = np.array([r1.idx[int(f)] for f in r1.noise_ids])
        struct_ok = (set(np.asarray(r1.noise_syn.j[:]).tolist()) == set(r1.idx[int(f)] for f in bids)
                     and np.array_equal(np.asarray(r1.noise_syn.j[:]), np.concatenate([tgt, tgt]))
                     and np.allclose(np.asarray(r1.noise_syn.w_n[:]),
                                     np.concatenate([np.full(nb, 1e-3), np.full(nb, -1e-3)])))
        decay = np.exp(-state.DT / T_MBR)
        bpos = {int(f): k for k, f in enumerate(bids)}
        n_steps = int(round(DURATION / state.DT))
        rows, replay_ok, nonb_flat = [], True, True
        for f in rec_b + rec_n:
            v = vdf[f].to_numpy()
            clean = (f not in spiked) and (r1.idx[f] not in has_spiking_pre)
            kick = np.zeros(n_steps)
            if f in bpos:
                k = bpos[f]
                np.add.at(kick, ns[nc == k], 1e-3)
                np.add.at(kick, ns[nc == nb + k], -1e-3)
            # Monitor records at the start of step k; kicks of step k land after
            # the state update, so v[k+1] = V_0 + (v[k] - V_0) * decay + kick[k].
            pred = np.empty(n_steps)
            pred[0] = V_0
            for s in range(1, n_steps):
                pred[s] = V_0 + (pred[s - 1] - V_0) * decay + kick[s - 1]
            err = float(np.abs(v[:n_steps] - pred).max())
            row = {'id': f, 'biased': f in bpos, 'super_class': str(sc.get(f)),
                   'clean_g0': clean, 'kicks': int((kick != 0).sum()),
                   'v_sd_mV': float(v.std() * 1e3), 'max_replay_err_V': err}
            rows.append(row)
            if clean and err > 1e-9:
                replay_ok = False
            if f not in bpos and clean and np.any(v != V_0):
                nonb_flat = False
        done('noise_reaches_only_biased', {
            'trial': 'all neurons at -52 mV, no stimulus, noise seed 1, zero bias',
            'network_spikes': int(len(sp)), 'neurons_spiking': len(spiked),
            'noise_synapse_targets_equal_biased_set': bool(struct_ok),
            'recorded_non_biased_flat_at_rest': bool(nonb_flat),
            'recorded_voltages_match_planned_kicks': bool(replay_ok),
            'recorded_clean': int(sum(r['clean_g0'] for r in rows)), 'recorded': len(rows),
            'neurons': rows,
            'pass': bool(struct_ok and nonb_flat and replay_ok),
        })

    # 6. Same seed, same condition, twice.
    if 'same_condition_twice' not in chk:
        out = {}
        for cname in ['phantom_on', 'phantom_on_cut']:
            t = make_trial(SEED, *conds[cname])
            sa, va = r1.run(t, DURATION * second)
            sb, vb = r1.run(make_trial(SEED, *conds[cname]), DURATION * second)
            out[cname] = {'spikes': len(sa), 'identical_spikes': spike_set(sa) == spike_set(sb),
                          'identical_voltages': bool(va.equals(vb))}
        out['pass'] = all(v['identical_spikes'] and v['identical_voltages']
                          for k, v in out.items() if isinstance(v, dict))
        done('same_condition_twice', out)

    # 7. Sanity run and wall time with noise.
    if 'sanity_run' not in chk:
        t = make_trial(SEED, *conds['no_stimulus'])
        t0 = time.time(); sp, _ = r1.run(t, DURATION * second); w_n = time.time() - t0
        tpn = make_trial(SEED, *conds['phantom_on'])
        t0 = time.time(); spp, _ = r1.run(tpn, DURATION * second); w_p = time.time() - t0
        t0 = time.time(); state.noise_events(SEED, nb, DURATION); w_gen = time.time() - t0
        isb = np.isin(sp.flywire_id.to_numpy(), bids)
        late = sp.t.to_numpy() >= 0.5
        mn9 = [720575940660219265, 720575940618238523]
        walls['noise_on'] = {'build_s': build1, 'no_stimulus_s': w_n, 'phantom_on_s': w_p,
                             'noise_generation_s': w_gen}
        done('sanity_run', {
            'trial': 'no stimulus, seed 1, zero bias, noise on, random starting voltages, 1.5 s',
            'spikes_total': int(len(sp)), 'spikes_biased': int(isb.sum()),
            'spikes_non_biased': int((~isb).sum()),
            'mean_rate_biased_Hz_0_to_1.5s': float(isb.sum() / (nb * DURATION)),
            'mean_rate_biased_Hz_0.5_to_1.5s': float((isb & late).sum() / nb),
            'biased_neurons_spiking': int(sp.flywire_id[isb].nunique()),
            'mn9_spikes_0.5_to_1.5s': int((sp.flywire_id.isin(mn9) & late).sum()),
            'phantom_on_spikes_total': int(len(spp)),
            'wall_s_per_simulated_s': w_n / DURATION,
            'pass': True,
        })

    if 'wall_time' not in chk:
        off, on = walls['noise_off'], walls['noise_on']
        done('wall_time', {
            'note': 'runner.run() wall time per simulated second, 1.5 s trials, same machine and seed',
            'no_stimulus_noise_off_s_per_s': off['no_stimulus_s'] / DURATION,
            'no_stimulus_noise_on_s_per_s': on['no_stimulus_s'] / DURATION,
            'phantom_on_noise_off_s_per_s': off['phantom_on_s'] / DURATION,
            'phantom_on_noise_on_s_per_s': on['phantom_on_s'] / DURATION,
            'noise_event_generation_s_per_trial': on['noise_generation_s'],
            'build_s_noise_off_on': [off['build_s'], on['build_s']],
            'pass': True,
        })
    return finish(res, args.out)


def finish(res, out):
    res.pop('_off_phantom_spikes', None)
    res['all_pass'] = all(v.get('pass', False) for v in res['checks'].values())
    save(out, res)
    print('ALL PASS' if res['all_pass'] else 'FAIL', flush=True)
    return 0 if res['all_pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
