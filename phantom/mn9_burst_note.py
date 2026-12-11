"""Information only (exploratory): which presynaptic neurons drove the MN9 burst seen in
validation seed 2992 of calib_feasibility_nokc (no-KC final biases, same conditions:
rest start, Kenyon cells unbiased and noise-free, no stimulus). One trial.

Burst window: from the 10th to the 90th percentile of MN9 spike times in 0.5-1.5 s
(both MN9 neurons pooled). Drive of each presynaptic neuron onto MN9 = its spikes in the
window shifted by the 1.8 ms synaptic delay x its summed signed weight (Excitatory x
Connectivity) onto each MN9 neuron. The same is given for an equally long window just
before the burst for comparison.

Usage: python phantom/mn9_burst_note.py --comp C --con P --annot A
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
import calib_feasibility_nokc as base  # noqa: E402

SEED = 2992
MN9 = [720575940660219265, 720575940618238523]
BIAS = 'phantom/results/calib_feasibility_nokc_bias.npy'
DELAY = 1.8e-3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--annot', required=True)
    args = ap.parse_args()
    t0 = time.time()

    ids = state.neuron_order(args.comp)
    b = base.biased_nokc(args.comp, args.annot)
    glabels, ginv = np.unique(b['groups'].to_numpy().astype(str), return_inverse=True)
    bias = np.load(BIAS)
    assert len(bias) == len(glabels)
    base._init(args.comp, args.con, args.annot)
    nb_mv = bias[ginv]
    full = np.zeros(len(ids))
    full[np.isin(ids, b['ids'])] = nb_mv * 1e-3
    r = base._W['runner']
    r.set_bias(full)
    nc, ns = state.noise_events(SEED, len(b['ids']), base.DURATION)
    sp, _ = r.run(base.Trial(v_start=np.full(len(ids), base.V_REST), noise_channels=nc,
                             noise_steps=ns), base.DURATION * second)

    t_mn9 = sp.t[sp.flywire_id.isin(MN9) & (sp.t >= 0.5) & (sp.t < 1.5)].to_numpy()
    lo, hi = np.quantile(t_mn9, [0.1, 0.9])
    win = (float(lo), float(hi))
    pre_win = (win[0] - (win[1] - win[0]), win[0])

    con = pd.read_parquet(args.con, columns=['Presynaptic_Index', 'Postsynaptic_Index',
                                             'Excitatory x Connectivity'])
    pos = pd.Index(ids)
    mn9_idx = [pos.get_loc(f) for f in MN9]
    c = con[con['Postsynaptic_Index'].isin(mn9_idx)]
    w = c.groupby('Presynaptic_Index')['Excitatory x Connectivity'].sum()
    ann = pd.read_csv(args.annot, sep='\t', low_memory=False).set_index('root_id')
    ctype = ann['cell_type'].fillna(ann['hemibrain_type'])

    spos = pos.get_indexer(sp.flywire_id.to_numpy())
    st = sp.t.to_numpy()

    def drive(wn):
        m = (st >= wn[0] - DELAY) & (st < wn[1] - DELAY)
        cnt = pd.Series(np.bincount(spos[m], minlength=len(ids)))
        d = pd.DataFrame({'weight': w, 'spikes': cnt.reindex(w.index).to_numpy()})
        d['drive'] = d['weight'] * d['spikes']
        d['flywire_id'] = ids[d.index]
        d['cell_type'] = [str(ctype.get(f, 'NA')) for f in d['flywire_id']]
        d['super_class'] = [str(ann['super_class'].get(f, 'NA')) for f in d['flywire_id']]
        return d

    db, dp = drive(win), drive(pre_win)
    top = db.sort_values('drive', key=np.abs, ascending=False).head(15)
    by_type = (db.groupby('cell_type')[['drive', 'spikes']].sum()
               .assign(pre_drive=dp.groupby('cell_type')['drive'].sum())
               .sort_values('drive', key=np.abs, ascending=False).head(10))
    note = {
        'note': ('EXPLORATORY, information only: one extra no-stimulus trial (seed 2992, biases '
                 'from calib_feasibility_nokc_bias.npy, rest start, Kenyon cells unbiased and '
                 'noise-free) to see what drove the MN9 burst. Drive = presynaptic spikes in the '
                 'window (shifted by the 1.8 ms delay) x summed signed weight onto the two MN9s.'),
        'seed': SEED,
        'mn9_spikes_0.5_1.5s': [int(((sp.flywire_id == f) & (sp.t >= 0.5) & (sp.t < 1.5)).sum())
                                for f in MN9],
        'burst_window_s': [round(x, 4) for x in win],
        'pre_burst_window_s': [round(x, 4) for x in pre_win],
        'n_presynaptic_neurons': int(len(w)),
        'total_drive_burst': float(db['drive'].sum()),
        'total_drive_pre_burst': float(dp['drive'].sum()),
        'excitatory_drive_burst': float(db.loc[db['drive'] > 0, 'drive'].sum()),
        'inhibitory_drive_burst': float(db.loc[db['drive'] < 0, 'drive'].sum()),
        'top_inputs': [{'flywire_id': int(rw.flywire_id), 'cell_type': rw.cell_type,
                        'super_class': rw.super_class, 'weight': float(rw.weight),
                        'spikes_in_window': int(rw.spikes), 'drive': float(rw.drive),
                        'pre_window_spikes': int(dp.loc[i, 'spikes'])}
                       for i, rw in top.iterrows()],
        'top_cell_types': {k: {'drive': float(v.drive), 'spikes': int(v.spikes),
                               'pre_burst_drive': float(v.pre_drive)} for k, v in by_type.iterrows()},
        'mean_biased_Hz_0.5_1.5s': float(
            np.isin(sp.flywire_id[(sp.t >= 0.5) & (sp.t < 1.5)], b['ids']).sum() / len(b['ids'])),
        'wall_s': time.time() - t0,
    }
    Path('phantom/results/mn9_burst_note.json').write_text(json.dumps(note, indent=1))
    print(json.dumps(note, indent=1))


if __name__ == '__main__':
    main()
