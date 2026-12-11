"""EXPLORATORY, chosen after seeing results; NOT part of the pre-registered analysis.

What drives the MN9 bursts in calm trials of the final exploratory state
(calib_final_bias.npy: rest start, Kenyon cells unbiased and noise-free, per-group bias,
+/-1 mV noise at 50 Hz on the biased neurons, no stimulus, 1.5 s)? The earlier note
(mn9_burst_note.json) pointed at the CB0216 pair. Stages, run one at a time and saved
to phantom/results/explore_cb0216.json after each piece of work:

  wiring : Q1, no simulation. CB0216 inputs/outputs, bias, reciprocal excitatory pairs.
  mech   : Q2, seeds 3908 3913 3916 under calib_final_bias.npy, spike times of CB0216,
           MN9 and CB0216's strongest inputs; what starts the high-rate state, does it stop.
  tests  : Q3, named conditions on 3 burst seeds (3908 3913 3916) + 3 non-burst seeds
           (3900 3901 3902; MN9 <= 5 spikes per neuron in calib_final validation):
             base     : calib_final_bias.npy unchanged
             a        : CB0216 pair unbiased and noise-free (like the Kenyon cells)
             b        : CB0216 pair silenced (outgoing synapses zero; diagnostic only)
             c_latch  : every neuron in a strongly reciprocal excitatory pair (both weights
                        >= LATCH_W, see wiring stage) unbiased and noise-free
  silent : Q4, authors' silent model (no bias, no noise, rest start, no refractory change
           except the stimulated neurons' 0 ms as in the authors' helper), Roundup at 50 Hz
           for 1 s, one trial; is CB0216 recruited?

Usage: python phantom/exploratory/explore_cb0216.py STAGE [--conds base a ...]
Run from the repo root. Paths are fixed below.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import state  # noqa: E402
import calib_feasibility_nokc as base  # noqa: E402
from runner import Runner, Trial  # noqa: E402

COMP = '/home/claude/ext/shiu_wt/Completeness_783.csv'
CON = '/home/claude/ext/shiu_wt/Connectivity_783.parquet'
ANNOT = '/home/claude/ext/annot/supplemental_files/Supplemental_file1_neuron_annotations.tsv'
BIAS = 'phantom/results/calib_final_bias.npy'
OUT = Path('phantom/results/explore_cb0216.json')
LOG = Path('phantom/results/explore_cb0216_progress.log')
W = 'Excitatory x Connectivity'
CB = [720575940636552805, 720575940633316307]
MN9 = [720575940660219265, 720575940618238523]
ROUNDUP = [720575940607272649, 720575940623211725]
SCAPULA = [720575940626826288, 720575940624600840]
BURST_SEEDS = [3908, 3913, 3916]
CALM_SEEDS = [3900, 3901, 3902]
LATCH_W = 102  # a spike of the partner gives dv = w*0.275 mV*tau/t_mbr = 0.069*w mV; 7 mV gap -> w > 101.8
DURATION = 1.5


def log(msg):
    line = f'{time.strftime("%H:%M:%S")} {msg}'
    print(line, flush=True)
    with open(LOG, 'a') as f:
        f.write(line + '\n')


def load_out():
    return json.loads(OUT.read_text()) if OUT.exists() else {}


def save_out(res):
    tmp = OUT.with_suffix('.tmp')
    tmp.write_text(json.dumps(res, indent=1))
    tmp.replace(OUT)


class Net:
    """Annotation lookups and the pair-level connectivity."""

    def __init__(self):
        self.ids = state.neuron_order(COMP)
        self.pos = pd.Index(self.ids)
        con = pd.read_parquet(CON, columns=['Presynaptic_Index', 'Postsynaptic_Index', W])
        self.M = con.groupby(['Presynaptic_Index', 'Postsynaptic_Index'])[W].sum().reset_index()
        del con
        ann = pd.read_csv(ANNOT, sep='\t', low_memory=False).set_index('root_id')
        self.ann = ann
        self.ctype = ann['cell_type'].fillna(ann['hemibrain_type'])

    def type_of(self, f):
        t = self.ctype.get(int(f), np.nan)
        return str(t) if isinstance(t, str) else 'NA'

    def sc_of(self, f):
        return str(self.ann['super_class'].get(int(f), 'NA'))

    def idx(self, f):
        return int(self.pos.get_loc(int(f)))

    def inputs(self, f):
        m = self.M[self.M.Postsynaptic_Index == self.idx(f)]
        return pd.Series(m[W].to_numpy(), index=self.ids[m.Presynaptic_Index.to_numpy()])

    def outputs(self, f):
        m = self.M[self.M.Presynaptic_Index == self.idx(f)]
        return pd.Series(m[W].to_numpy(), index=self.ids[m.Postsynaptic_Index.to_numpy()])


def bias_setup(net):
    b = base.biased_nokc(COMP, ANNOT)
    glabels, ginv = np.unique(b['groups'].to_numpy().astype(str), return_inverse=True)
    bias = np.load(BIAS)
    assert len(bias) == len(glabels)
    return b, glabels, ginv, bias


def top_inputs(net):
    """Strongest excitatory and inhibitory presynaptic neurons of the CB0216 pair (partner excluded)."""
    sel = {}
    for f in CB:
        s = net.inputs(f)
        s = s[~s.index.isin(CB)]
        for g in list(s.sort_values(ascending=False).index[:8]) + list(s.sort_values().index[:4]):
            sel[int(g)] = {'cell_type': net.type_of(g), 'super_class': net.sc_of(g)}
    return sel


def stage_wiring(net):
    res = load_out()
    b, glabels, ginv, bias = bias_setup(net)
    gl = list(glabels)
    out = {'cb0216': {}}
    for f in CB:
        ins, outs = net.inputs(f), net.outputs(f)

        def bytype(s, n=10):
            d = {}
            for g, w in s.items():
                d[net.type_of(g)] = d.get(net.type_of(g), 0) + int(w)
            return dict(sorted(d.items(), key=lambda kv: -abs(kv[1]))[:n])

        def bysc(s):
            d = {}
            for g, w in s.items():
                d[net.sc_of(g)] = d.get(net.sc_of(g), 0) + int(w)
            return d
        out['cb0216'][str(f)] = {
            'super_class': net.sc_of(f), 'cell_type': net.type_of(f),
            'side': str(net.ann['side'].get(f)), 'top_nt': str(net.ann['top_nt'].get(f)),
            'n_inputs': int(len(ins)), 'excitatory_in_weight': int(ins[ins > 0].sum()),
            'inhibitory_in_weight': int(ins[ins < 0].sum()),
            'in_by_type_top10': bytype(ins), 'in_by_super_class': bysc(ins),
            'top_inputs': [[int(g), net.type_of(g), net.sc_of(g), int(w)]
                           for g, w in ins.iloc[np.argsort(-np.abs(ins.to_numpy()))[:10]].items()],
            'n_outputs': int(len(outs)), 'out_weight_sum': int(outs.sum()),
            'out_by_type_top10': bytype(outs),
            'top_outputs': [[int(g), net.type_of(g), net.sc_of(g), int(w)]
                            for g, w in outs.iloc[np.argsort(-np.abs(outs.to_numpy()))[:10]].items()],
            'weight_to_partner': int(outs.get(CB[1] if f == CB[0] else CB[0], 0)),
            'weight_to_MN9': {str(m): int(outs.get(m, 0)) for m in MN9},
            'weight_to_Roundup': {str(m): int(outs.get(m, 0)) for m in ROUNDUP},
            'weight_to_Scapula': {str(m): int(outs.get(m, 0)) for m in SCAPULA},
            'weight_from_Roundup': {str(m): int(ins.get(m, 0)) for m in ROUNDUP},
            'weight_from_Scapula': {str(m): int(ins.get(m, 0)) for m in SCAPULA},
        }
    j = gl.index('CB0216')
    isb = np.isin(CB, b['ids'])
    out['in_biased_set'] = [bool(x) for x in isb]
    out['group_bias_calib_final_mV'] = float(bias[j])
    out['group_bias_calib_feasibility_nokc_mV'] = float(np.load('phantom/results/calib_feasibility_nokc_bias.npy')[j])
    out['bias_distribution_calib_final_mV'] = {'mean': float(bias.mean()), 'min': float(bias.min()), 'max': float(bias.max())}
    out['MN9_in_biased_set'] = bool(np.isin(MN9, b['ids']).any())
    # Short loops. Kick of one presynaptic spike to a postsynaptic neuron: dv = w*0.275 mV*tau/t_mbr.
    kick = lambda w: 0.275 * 5 / 20 * w
    out['kick_mV_per_spike_partner'] = kick(out['cb0216'][str(CB[0])]['weight_to_partner'])
    out['gap_rest_to_threshold_mV'] = 7.0
    loops = {}
    for src in CB:
        for dst in CB:
            o = net.M[(net.M.Presynaptic_Index == net.idx(src)) & ~net.M.Postsynaptic_Index.isin([net.idx(x) for x in CB])]
            o = o[o[W] > 0]
            r = net.M[(net.M.Postsynaptic_Index == net.idx(dst)) & ~net.M.Presynaptic_Index.isin([net.idx(x) for x in CB])]
            r = r[r[W] > 0]
            m = o.merge(r, left_on='Postsynaptic_Index', right_on='Presynaptic_Index', suffixes=('_1', '_2'))
            m['kick1_mV'] = kick(m[W + '_1'])
            m['kick2_mV'] = kick(m[W + '_2'])
            m = m.assign(mn=np.minimum(m.kick1_mV, m.kick2_mV)).sort_values('mn', ascending=False).head(4)
            loops[f'{src}->X->{dst}'] = [[net.type_of(net.ids[x]), int(a), int(c)] for x, a, c in
                                          zip(m.Postsynaptic_Index_1, m[W + '_1'], m[W + '_2'])]
    out['two_hop_excitatory_loops_via_X_not_CB0216_[type,w_in,w_out]'] = loops
    # Strongly reciprocal excitatory pairs anywhere in the network.
    M = net.M
    fwd = M[M[W] >= LATCH_W]
    rev = fwd.rename(columns={'Presynaptic_Index': 'Postsynaptic_Index', 'Postsynaptic_Index': 'Presynaptic_Index', W: 'w_rev'})
    p = fwd.merge(rev, on=['Presynaptic_Index', 'Postsynaptic_Index'])
    p = p[p.Presynaptic_Index < p.Postsynaptic_Index]
    pairs = [{'a': int(net.ids[a]), 'b': int(net.ids[c]), 'type_a': net.type_of(net.ids[a]), 'type_b': net.type_of(net.ids[c]),
              'super_class_a': net.sc_of(net.ids[a]), 'super_class_b': net.sc_of(net.ids[c]), 'w_ab': int(w1), 'w_ba': int(w2)}
             for a, c, w1, w2 in zip(p.Presynaptic_Index, p.Postsynaptic_Index, p[W], p['w_rev'])]
    out['latch_threshold_w'] = LATCH_W
    out['reciprocal_pairs_both_weights_ge_threshold'] = pairs
    res['wiring'] = out
    save_out(res)
    log(f'wiring done; reciprocal pairs >= {LATCH_W}: {len(pairs)}')
    return out


def make_runner_state(net):
    b, glabels, ginv, bias = bias_setup(net)
    base._init(COMP, CON, ANNOT)
    return b, glabels, ginv, bias


def run_condition(net, b, ginv, bias, seed, cond, latch_ids, record):
    """One 1.5 s no-stimulus trial under a named condition. Returns (summary, spikes dataframe)."""
    ids = net.ids
    bids = b['ids']
    r = base._W['runner']
    nb_mv = bias[ginv].copy()
    free = []
    if cond == 'a':
        free = CB
    elif cond == 'c_latch':
        free = list(latch_ids)
    free = np.asarray(free, dtype=np.int64)
    in_b = np.isin(bids, free)
    nb_mv[in_b] = 0.0
    full = np.zeros(len(ids))
    full[np.isin(ids, bids)] = nb_mv * 1e-3
    r.set_bias(full)
    nc, ns = state.noise_events(seed, len(bids), DURATION)
    if len(free):
        nfree = np.flatnonzero(in_b)
        n = len(bids)
        ch = np.asarray(nc)
        keep = ~(np.isin(ch, nfree) | np.isin(ch, nfree + n))
        nc, ns = ch[keep], np.asarray(ns)[keep]
    tr = Trial(v_start=np.full(len(ids), base.V_REST), noise_channels=nc, noise_steps=ns,
              silence_ids=list(CB) if cond == 'b' else [])
    t0 = time.time()
    sp, _ = r.run(tr, DURATION * second)
    wall = time.time() - t0
    w = (sp.t >= 0.5) & (sp.t < 1.5)
    cnt = lambda f: int(((sp.flywire_id == f) & w).sum())
    biased_spikes = int(np.isin(sp.flywire_id[w], bids).sum())
    summ = {
        'seed': seed, 'cond': cond, 'wall_s': round(wall, 1),
        'MN9_spikes_0.5_1.5s': [cnt(f) for f in MN9],
        'CB0216_Hz_0.5_1.5s': [cnt(f) for f in CB],
        'mean_biased_Hz': biased_spikes / len(bids),
        'n_freed_neurons': int(in_b.sum()),
        'Roundup_spikes': [cnt(f) for f in ROUNDUP], 'Scapula_spikes': [cnt(f) for f in SCAPULA],
    }
    return summ, sp[sp.flywire_id.isin(record)]


def analyse_onset(sp, net, ins_sel):
    """Describe how the CB0216 high-rate state starts and whether it stops."""
    t = {f: np.sort(sp.t[sp.flywire_id == f].to_numpy()) for f in CB}
    allt = np.sort(np.concatenate([t[CB[0]], t[CB[1]]]))
    d = {'n_spikes': [int(len(t[f])) for f in CB],
         'first_spike_s': [float(t[f][0]) if len(t[f]) else None for f in CB],
         'last_spike_s': [float(t[f][-1]) if len(t[f]) else None for f in CB]}
    # latch: three consecutive CB0216 spikes (from alternating neurons or not) each < 12 ms apart, then >= 100 Hz sustained
    lock = None
    for k in range(len(allt) - 5):
        if np.all(np.diff(allt[k:k + 6]) < 0.012):
            lock = float(allt[k])
            break
    d['lock_on_s'] = lock
    if lock is not None:
        after = allt[allt >= lock]
        gaps = np.diff(after)
        big = np.flatnonzero(gaps > 0.05)
        d['n_gaps_over_50ms_after_lock'] = int(len(big))
        d['gaps_over_50ms_after_lock_s'] = [[float(after[i]), float(after[i + 1])] for i in big[:5]]
        d['last_cb0216_spike_s'] = float(after[-1])
        d['rate_after_lock_Hz_per_neuron'] = float(len(after) / 2 / max(DURATION - lock, 1e-9))
        d['lock_until_end_of_trial'] = bool(after[-1] > DURATION - 0.02)
        pre = float(allt[allt < lock].size)
        d['cb0216_spikes_before_lock'] = int(pre)
        # spikes of recorded inputs in the 40 ms before the first spike of the lock burst
        win = (lock - 0.040, lock)
        recent = {}
        for g, meta in ins_sel.items():
            s = sp.t[(sp.flywire_id == g) & (sp.t >= win[0]) & (sp.t < win[1])].to_numpy()
            if len(s):
                recent[str(g)] = {'cell_type': meta['cell_type'], 'n_spikes': int(len(s)),
                                  'times_s': [round(float(x), 4) for x in s]}
        d['inputs_spiking_in_40ms_before_lock'] = recent
        # which spike came first
        first = min(CB, key=lambda f: t[f][t[f] >= lock][0] if (t[f] >= lock).any() else 9)
        d['first_neuron_in_lock'] = int(first)
    # 100 ms bins of CB0216 and MN9 rate
    bins = np.arange(0, DURATION + 1e-9, 0.1)
    d['cb0216_spikes_per_100ms_both'] = np.histogram(allt, bins)[0].tolist()
    tm = sp.t[sp.flywire_id.isin(MN9)].to_numpy()
    d['mn9_spikes_per_100ms_both'] = np.histogram(tm, bins)[0].tolist()
    return d


def stage_mech(net):
    res = load_out()
    ins_sel = top_inputs(net)
    record = set(CB) | set(MN9) | set(ins_sel)
    b, glabels, ginv, bias = make_runner_state(net)
    res.setdefault('mech', {'seeds': {}, 'inputs_recorded': {str(k): v for k, v in ins_sel.items()}})
    for s in BURST_SEEDS:
        summ, sp = run_condition(net, b, ginv, bias, s, 'base', [], record)
        summ['onset'] = analyse_onset(sp, net, ins_sel)
        # mean excitatory input spikes per input in 100 ms bins around lock
        res['mech']['seeds'][str(s)] = summ
        # store raw spike times of CB0216 and its inputs (first 0.4 s) and CB0216/MN9 compact
        lock = summ['onset']['lock_on_s']
        raw = {}
        for f in record:
            tt = sp.t[sp.flywire_id == f].to_numpy()
            if f in MN9:
                continue
            raw[str(f)] = [round(float(x), 4) for x in tt[:60]] if f in CB else [round(float(x), 4) for x in tt]
        res['mech']['seeds'][str(s)]['raw_spike_times_s_CB0216_first60_inputs_all'] = raw
        res['mech']['seeds'][str(s)]['MN9_first_spikes_s'] = [
            [round(float(x), 4) for x in sp.t[sp.flywire_id == f].to_numpy()[:10]] for f in MN9]
        save_out(res)
        log(f'mech seed {s}: MN9 {summ["MN9_spikes_0.5_1.5s"]} lock {lock} CB0216 {summ["CB0216_Hz_0.5_1.5s"]}')


def stage_tests(net, conds):
    res = load_out()
    latch_ids = []
    if 'c_latch' in conds:
        pairs = res['wiring']['reciprocal_pairs_both_weights_ge_threshold']
        latch_ids = sorted({p['a'] for p in pairs} | {p['b'] for p in pairs})
        res.setdefault('tests', {})['c_latch_neurons'] = [[i, net.type_of(i), net.sc_of(i)] for i in latch_ids]
    b, glabels, ginv, bias = make_runner_state(net)
    res.setdefault('tests', {}).setdefault('trials', {})
    for cond in conds:
        for s in BURST_SEEDS + CALM_SEEDS:
            key = f'{cond}_{s}'
            if key in res['tests']['trials']:
                continue
            summ, sp = run_condition(net, b, ginv, bias, s, cond, latch_ids, set())
            summ['group'] = 'burst_seed' if s in BURST_SEEDS else 'calm_seed'
            res['tests']['trials'][key] = summ
            save_out(res)
            log(f'tests {key}: MN9 {summ["MN9_spikes_0.5_1.5s"]} CB0216 {summ["CB0216_Hz_0.5_1.5s"]} biased {summ["mean_biased_Hz"]:.3f}')


def stage_silent(net):
    """Q4: the authors' silent model, Roundup at 50 Hz for 1 s (as check_runner.py / v1.0)."""
    res = load_out()
    del net.M
    import gc
    gc.collect()
    try:
        base._W.clear()
    except Exception:
        pass
    gc.collect()
    r = Runner(COMP, CON, input_pool_ids=ROUNDUP)  # no bias term, no noise
    seed = 7001
    ev, steps = [], []
    for f in ROUNDUP:
        rng = np.random.default_rng([seed, 2, f % 2**32])
        _, st = state.poisson_steps(rng, 1, 0, 10000, 50.0)
        ev += [f] * len(st)
        steps += list(st)
    tr = Trial(input_ids=ev, input_times=[k * r.dt for k in steps], zero_rfc_ids=ROUNDUP)
    sp, _ = r.run(tr, 1.0 * second)
    cnt = lambda f: int((sp.flywire_id == f).sum())
    first = lambda f: (float(sp.t[sp.flywire_id == f].min()) if cnt(f) else None)
    res['silent'] = {
        'note': ('Authors\' silent model (no bias, no noise, every neuron starts at rest), Roundup pair stimulated '
                 'at 50 Hz for 1 s via the runner (as check_runner.py), 1 s trial, one trial, seed 7001 for the input trains.'),
        'seed': seed, 'n_input_events': len(ev), 'total_spikes': int(len(sp)),
        'neurons_active': int(sp.flywire_id.nunique()),
        'CB0216_spikes': [cnt(f) for f in CB], 'CB0216_first_spike_s': [first(f) for f in CB],
        'MN9_spikes': [cnt(f) for f in MN9], 'Roundup_spikes': [cnt(f) for f in ROUNDUP],
        'Scapula_spikes': [cnt(f) for f in SCAPULA],
    }
    save_out(res)
    log(f'silent: {json.dumps(res["silent"])}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=['wiring', 'mech', 'tests', 'silent'])
    ap.add_argument('--conds', nargs='+', default=['base', 'a', 'b'])
    args = ap.parse_args()
    t0 = time.time()
    net = Net()
    if args.stage == 'wiring':
        stage_wiring(net)
    elif args.stage == 'mech':
        stage_mech(net)
    elif args.stage == 'tests':
        stage_tests(net, args.conds)
    else:
        stage_silent(net)
    log(f'stage {args.stage} finished in {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
