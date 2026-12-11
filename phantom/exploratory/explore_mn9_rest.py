"""EXPLORATORY, chosen after seeing results (calib_nolatch validation: MN9 averaged
10.25 summed spikes per trial, 17 of 20 trials above 4). Not part of the
pre-registered analysis; phantom/prereg/ is frozen and untouched.

Question: in the exploratory 2 Hz resting state (explore_calib_nolatch_bias.npy),
what drives the feeding motor neurons MN9, and is there a principled change that
brings MN9 to at most 4 summed spikes per 1 s window without touching the route
Phantom -| Scapula -| Roundup/CB0493/DNge080 -> MN9?

Stages (python phantom/exploratory/explore_mn9_rest.py <stage> [variant ...]):
  drive  : rerun 6 validation seeds in the state, per presynaptic cell type
           drive onto MN9 (spikes x weight, 0.5-1.5 s), wiring of top drivers.
  test   : variants (see VARIANTS; chosen after the drive stage), on the same 6
           seeds plus fresh seeds 7900-7905. Only no-stimulus trials.
Results go to phantom/results/explore_mn9_rest.json, written after every step.
Run from the repo root. Nothing else is changed (runner.py, state.py untouched).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import state  # noqa: E402
import calib_feasibility_nokc as base  # noqa: E402
import calib_nolatch as cn  # noqa: E402
from runner import Runner, Trial  # noqa: E402

OUT = Path('phantom/results/explore_mn9_rest.json')
SEEDS_OLD = [6900, 6901, 6902, 6903, 6904, 6905]
SEEDS_NEW = [7900, 7901, 7902, 7903, 7904, 7905]
MN9 = cn.MN9
ROUTE = {'Roundup', 'CB0493', 'DNge080'}
NOTE = ('EXPLORATORY: chosen after seeing results; not part of the pre-registered analysis. '
        'State = explore_calib_nolatch_bias.npy. No Phantom, Tentacular, control, sham or Scapula-silenced runs.')

# Chosen after the drive stage (json "drive"): DNge062 (descending, 29.6% of MN9 excitatory
# drive, weight ~600 synapses per neuron) and CB0893 (11.4%) are direct excitatory inputs of MN9
# that are not on the Phantom route (Scapula has 0 and -6 synapses onto them). Unbiased and
# noise-free, like the other premotor-output classes the study leaves at rest, they let MN9 be
# driven by the route (and the rest of the network) only, as the study's hypothesis assumes.
# Both types are 2 neurons each, so the biased set loses 2 or 4 neurons out of 38,804.
CELL_TYPES = {
    'A_DNge062_unbiased': ['DNge062'],
    'B_DNge062_CB0893_unbiased': ['DNge062', 'CB0893'],
}
VARIANTS = ['baseline'] + list(CELL_TYPES)


def load():
    return json.loads(OUT.read_text()) if OUT.exists() else {'note': NOTE}


def save(res):
    tmp = OUT.with_suffix('.tmp')
    tmp.write_text(json.dumps(res, indent=1))
    tmp.replace(OUT)


def setup():
    ids = state.neuron_order(cn.COMP)
    b0 = base.biased_nokc(cn.COMP, cn.ANNOT)
    lat = cn.latch_ids()
    keep = ~np.isin(b0['ids'], lat)
    bids, bgroups = b0['ids'][keep], b0['groups'][keep]
    glabels, ginv = np.unique(bgroups.to_numpy().astype(str), return_inverse=True)
    bias = np.load(cn.BIAS_PATH)
    assert len(bias) == len(glabels)
    ann = pd.read_csv(cn.ANNOT, sep='\t', low_memory=False).set_index('root_id')
    ctype = ann['cell_type'].fillna(ann['hemibrain_type'])
    return dict(ids=ids, bids=bids, bgroups=bgroups, glabels=glabels, ginv=ginv, bias=bias,
                ann=ann, ctype=ctype, lat=lat, pos=pd.Index(ids))


def run_trials(runner, S, seeds, bias_n, noise_mask):
    """bias_n: per-neuron bias (mV) for ALL neurons (biased ones filled); noise_mask: bool per
    entry of S['bids'] (True = keeps noise)."""
    ids, pos = S['ids'], S['pos']
    runner.set_bias(bias_n * 1e-3)
    nb = len(S['bids'])
    out = []
    for s in seeds:
        nc, ns = state.noise_events(s, nb, base.DURATION)
        nc, ns = np.asarray(nc), np.asarray(ns)
        if not noise_mask.all():
            m = noise_mask[nc % nb]
            nc, ns = nc[m], ns[m]
        t = Trial(v_start=np.full(len(ids), base.V_REST), noise_channels=nc, noise_steps=ns)
        t0 = time.time()
        sp, _ = runner.run(t, base.DURATION * second)
        p = pos.get_indexer(sp.flywire_id.to_numpy())
        tt = sp.t.to_numpy()
        w = (tt >= base.WIN[0]) & (tt < base.WIN[1])
        counts = np.bincount(p[w], minlength=len(ids)).astype(np.int32)
        out.append({'seed': s, 'counts': counts, 'wall': time.time() - t0})
    return out


def stage_drive():
    S = setup()
    ids, pos, ann, ctype = S['ids'], S['pos'], S['ann'], S['ctype']
    res = load()
    con = pd.read_parquet(cn.CON, columns=['Presynaptic_Index', 'Postsynaptic_Index',
                                           'Excitatory x Connectivity'])
    mi = pos.get_indexer(MN9)
    sel = con[con['Postsynaptic_Index'].isin(mi)]
    pre = sel['Presynaptic_Index'].to_numpy()
    wt = sel['Excitatory x Connectivity'].to_numpy().astype(float)
    postn = sel['Postsynaptic_Index'].to_numpy()
    up = np.unique(pre)
    print('presynaptic partners of MN9', len(up), 'synapse rows', len(sel), flush=True)
    del con
    isb = np.isin(ids, S['bids'])
    bias_n = np.zeros(len(ids))
    bias_n[isb] = S['bias'][S['ginv']]
    runner = Runner(cn.COMP, cn.CON, input_pool_ids=[int(ids[0])], bias=True, noise_ids=S['bids'])
    nm = np.ones(len(S['bids']), bool)
    tr = run_trials(runner, S, SEEDS_OLD, bias_n, nm)
    mn9 = [int(t['counts'][mi].sum()) for t in tr]
    print('MN9 summed spikes', mn9, flush=True)
    val = json.loads(Path(cn.OUT).read_text())['validation']['per_trial']
    ref = {p['seed']: p['MN9_summed_spikes'] for p in val}
    same = [ref[s] for s in SEEDS_OLD]
    print('reference from calib_nolatch validation', same, flush=True)
    # drive per presynaptic neuron
    cnt = np.mean([t['counts'] for t in tr], axis=0)  # mean spikes per trial per neuron
    drive = np.zeros(len(up))
    rows = []
    for k, u in enumerate(up):
        w = wt[pre == u].sum()
        rows.append((int(u), float(w), float(cnt[u])))
    df = pd.DataFrame(rows, columns=['idx', 'w', 'spk'])
    df['fid'] = ids[df['idx']]
    df['type'] = [str(ctype.get(int(f), 'untyped')) if isinstance(ctype.get(int(f), np.nan), str)
                  else 'untyped' for f in df['fid']]
    df['super_class'] = [str(ann['super_class'].get(int(f), 'NA')) for f in df['fid']]
    df['drive'] = df['w'] * df['spk']
    df['biased'] = isb[df['idx'].to_numpy()]
    gb = {}
    for sign, name in [(df['w'] > 0, 'excitatory'), (df['w'] < 0, 'inhibitory')]:
        d = df[sign]
        g = d.groupby('type').agg(drive=('drive', 'sum'), n=('fid', 'count'), spikes=('spk', 'sum'),
                                  w=('w', 'sum')).sort_values('drive', key=abs, ascending=False)
        tot = float(g['drive'].sum())
        gb[name] = {'total_drive': tot,
                    'top': [{'type': t, 'drive': float(r.drive), 'share': float(r.drive / tot),
                             'n_neurons': int(r.n), 'weight_sum': float(r.w),
                             'mean_rate_Hz_per_neuron': float(r.spikes / r.n)}
                            for t, r in g.head(15).iterrows()]}
    exc, inh = df[df.w > 0]['drive'].sum(), df[df.w < 0]['drive'].sum()
    route = df[df['type'].isin(ROUTE)]
    res['drive'] = {
        'seeds': SEEDS_OLD, 'window_s': [0.5, 1.5], 'MN9_summed_spikes': mn9,
        'reference_calib_nolatch': same, 'matches_reference': mn9 == same,
        'mean_MN9_summed_spikes': float(np.mean(mn9)),
        'units': 'drive = mean spikes per trial in 0.5-1.5 s x summed signed weight (Excitatory x Connectivity, synapse counts) onto both MN9',
        'total_excitatory_drive': float(exc), 'total_inhibitory_drive': float(inh),
        'net_drive': float(exc + inh),
        'route_types_drive': {t: float(df[df['type'] == t]['drive'].sum()) for t in sorted(ROUTE)},
        'route_excitatory_share': float(route[route.w > 0]['drive'].sum() / exc),
        'non_route_excitatory_share': float(1 - route[route.w > 0]['drive'].sum() / exc),
        'by_type': gb,
        'n_presynaptic_partners': int(len(up)),
    }
    # top partner neurons table
    df2 = df.reindex(df['drive'].abs().sort_values(ascending=False).index).head(40)
    res['drive']['top_neurons'] = [{'fid': int(r.fid), 'type': r.type, 'super_class': r.super_class,
                                    'w': r.w, 'rate_Hz': r.spk, 'drive': r.drive,
                                    'biased': bool(r.biased)} for r in df2.itertuples()]
    # wiring of top non-route excitatory types
    tops = [x['type'] for x in gb['excitatory']['top'] if x['type'] not in ROUTE][:5]
    wiring = {}
    con = pd.read_parquet(cn.CON, columns=['Presynaptic_Index', 'Postsynaptic_Index',
                                           'Excitatory x Connectivity'])
    gi = dict(zip(S['bids'], S['ginv']))
    for t in tops:
        members = df[df['type'] == t]
        fids = members['fid'].to_numpy()
        midx = members['idx'].to_numpy()
        ex = con[con['Postsynaptic_Index'].isin(midx) & con['Presynaptic_Index'].isin(midx)]
        # inputs onto this type from where
        inp = con[con['Postsynaptic_Index'].isin(midx)]
        inp_exc = inp[inp['Excitatory x Connectivity'] > 0]
        pt = inp_exc.groupby('Presynaptic_Index')['Excitatory x Connectivity'].sum()
        pt_type = pd.Series([str(ctype.get(int(ids[i]), 'untyped')) for i in pt.index], index=pt.index)
        pt_by = pt.groupby(pt_type).sum().sort_values(ascending=False)
        # does MN9 target feed back? (MN9 is motor; outputs)
        # recurrent: weights within type and back from MN9-partners
        # reciprocal excitatory pairs with route neurons
        route_idx = pos.get_indexer([f for f, tt in zip(ids, [str(ctype.get(int(f), '')) for f in ids[:0]])]) if False else None
        biased_flags = [bool(f in gi) for f in fids]
        bvals = [float(S['bias'][gi[f]]) if f in gi else None for f in fids]
        wiring[t] = {
            'n_neurons': int(len(fids)),
            'super_class': sorted(set(members['super_class'])),
            'biased': biased_flags, 'bias_mV': bvals,
            'rates_Hz': [float(x) for x in members['spk']],
            'weights_to_MN9': [float(x) for x in members['w']],
            'within_type_exc_weight': float(ex[ex['Excitatory x Connectivity'] > 0]['Excitatory x Connectivity'].sum()),
            'top_excitatory_input_types': {k: float(v) for k, v in pt_by.head(8).items()},
            'in_latch_set': bool(np.isin(fids, S['lat']).any()),
        }
    res['drive']['wiring_top_nonroute'] = wiring
    save(res)
    print('saved drive', flush=True)


def stage_test():
    S = setup()
    ids, pos, ctype = S['ids'], S['pos'], S['ctype']
    res = load()
    res.setdefault('test', {})
    isb = np.isin(ids, S['bids'])
    bias_full = np.zeros(len(ids))
    bias_full[isb] = S['bias'][S['ginv']]
    runner = Runner(cn.COMP, cn.CON, input_pool_ids=[int(ids[0])], bias=True, noise_ids=S['bids'])
    mi = pos.get_indexer(MN9)
    vr = {k: pos.get_indexer(v) for k, v in cn.VREC.items()}
    seeds = SEEDS_OLD + SEEDS_NEW
    for name in VARIANTS:
        if name in res['test'] and res['test'][name].get('done'):
            continue
        types = CELL_TYPES.get(name, [])
        rem = np.array([f for f in S['bids'] if str(ctype.get(int(f), '')) in types], dtype=np.int64)
        nm = ~np.isin(S['bids'], rem)
        bias_n = bias_full.copy()
        bias_n[pos.get_indexer(rem)] = 0.0
        # remaining biased set and its groups (groups of the original state)
        gin = S['ginv'][nm]
        gsz = np.bincount(gin, minlength=len(S['glabels'])).astype(float)
        live = gsz > 0
        bpos = pos.get_indexer(S['bids'][nm])
        tr = run_trials(runner, S, seeds, bias_n, nm)
        per = []
        rate_g_all = []
        for t in tr:
            c = t['counts']
            cb = c[bpos].astype(float)
            rg = np.bincount(gin, weights=cb, minlength=len(S['glabels']))[live] / gsz[live]
            rate_g_all.append(rg)
            per.append({'seed': t['seed'], 'MN9_summed': int(c[mi].sum()),
                        'mean_biased_Hz': float(cb.mean()), 'runaway': bool(cb.mean() > cn.RUNAWAY_HZ),
                        'removed_neurons_Hz': (float(c[pos.get_indexer(rem)].mean()) if len(rem) else None)})
        def summ(idx):
            sub = [per[i] for i in idx]
            rg = np.mean([rate_g_all[i] for i in idx], axis=0)
            st = base.group_stats(rg, gsz[live])
            m = [p['MN9_summed'] for p in sub]
            rt = {k: [float(np.mean([tr[i]['counts'][j] for i in idx])) for j in v] for k, v in vr.items()}
            return {'n_trials': len(idx), 'MN9_summed_mean': float(np.mean(m)),
                    'MN9_trials_above_4': int(sum(x > 4 for x in m)), 'MN9_per_trial': m,
                    'MN9_per_neuron_Hz': [float(np.mean([tr[i]['counts'][j] for i in idx])) for j in mi],
                    'mean_biased_Hz_groupmean': st['mean_rate_biased_Hz'],
                    'mean_biased_Hz_trialmean': float(np.mean([p['mean_biased_Hz'] for p in sub])),
                    'frac_neurons_in_1_4Hz_groups': st['frac_neurons_in_band_groups'],
                    'n_runaway': int(sum(p['runaway'] for p in sub)),
                    'route_rates_Hz': rt,
                    'pass_definition_1_to_4': bool(st['frac_neurons_in_band_groups'] >= 0.9
                                                   and 1.5 <= st['mean_rate_biased_Hz'] <= 2.5
                                                   and sum(p['runaway'] for p in sub) <= max(1, len(idx) // 20))}
        res['test'][name] = {
            'removed_cell_types': types, 'removed_neurons': [int(x) for x in rem],
            'biased_neurons_remaining': int(len(S['bids'][nm])),
            'seeds_old': SEEDS_OLD, 'seeds_new': SEEDS_NEW,
            'all_12': summ(list(range(12))), 'old_6': summ(list(range(6))), 'new_6': summ(list(range(6, 12))),
            'per_trial': per, 'done': True,
            'note': ('same state otherwise: bias, noise and seeds unchanged; removed neurons get zero bias '
                     'and no noise. Pass flag is the 1-4 Hz/1.5-2.5 Hz definition on these 12 trials only '
                     '(not the 20-trial validation).')}
        save(res)
        a = res['test'][name]['all_12']
        print(name, 'MN9 mean', a['MN9_summed_mean'], '>4:', a['MN9_trials_above_4'], 'meanHz',
              round(a['mean_biased_Hz_groupmean'], 3), 'frac', round(a['frac_neurons_in_1_4Hz_groups'], 4),
              a['route_rates_Hz'], flush=True)


if __name__ == '__main__':
    st = sys.argv[1]
    if st == 'drive':
        stage_drive()
    elif st == 'test':
        stage_test()
    else:
        raise SystemExit('unknown stage')
