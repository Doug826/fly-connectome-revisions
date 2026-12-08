"""Wiring-only choices for the stage 1 pre-registration.

Everything here uses the v783 connectivity, the FlyWire annotations and the
published lab results. No simulation is run, so nothing here can preview the
Phantom result. The script fixes:

1. The disinhibition score used to rank routes and cell types: a stimulated
   inhibitory neuron T inhibits X, X inhibits an excitatory premotor neuron P,
   P excites MN9. Weight = syn(T->X) * syn(X->P) * syn(P->MN9 left + right).
2. The control panel: the 8 lab-negative, all-inhibitory cell types from the
   106-type screen with the highest score.
3. Phantom's route: the cell type carrying the largest share of Phantom's score
   (expected to be Scapula, CB0219), and the next three (the parallel cut).
4. Tentacular's route, by the same rule.
5. The sham: two inhibitory central neurons outside the screen with no strong
   path to the route or to MN9 within three steps, matched to Phantom's two
   neurons by output size.
6. Which neurons get a bias in the circuit state, and the calibration groups.
   Sensory, sensory_ascending, motor and optic lobe neurons get none.

Usage:
    python phantom/prereg/wiring_choices.py --con PATH --comp PATH --annot PATH \
        --sez PATH --lab results/fly_feeding_50hz_predictions.csv \
        --inputs results/raw_v783/inputs_batch1.json
"""

import argparse
import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

MN9 = {'left': 720575940660219265, 'right': 720575940618238523}
PHANTOM = [720575940637763135, 720575940616103218]
STRONG = 5  # synapses: an edge counts for the sham path rule at this size or above
# Outdated screen IDs mapped to v783 with flywire.update_ids(..., timestamp='mat_783')
# on 30 November 2026 (overlap 0.953 and 0.964).
ID_MAP = {720575940616172033: 720575940633571020,   # oink
          720575940620527830: 720575940634726113}   # handle
NO_BIAS = ['sensory', 'sensory_ascending', 'motor', 'optic']


def main():
    ap = argparse.ArgumentParser()
    for a in ['--con', '--comp', '--annot', '--sez', '--lab', '--inputs']:
        ap.add_argument(a, required=True)
    ap.add_argument('--out', default='phantom/prereg/wiring_choices.json')
    args = ap.parse_args()

    con = pd.read_parquet(args.con, columns=['Presynaptic_ID', 'Postsynaptic_ID',
                                             'Connectivity', 'Excitatory'])
    comp = pd.read_csv(args.comp, index_col=0)
    ann = pd.read_csv(args.annot, sep='\t', low_memory=False).set_index('root_id')
    sez = pickle.load(open(args.sez, 'rb'))
    lab = pd.read_csv(args.lab).set_index('cell_type')['observed_fraction']
    v783_inputs = json.load(open(args.inputs))
    model_ids = set(comp.index.astype(np.int64))

    sign = con.groupby('Presynaptic_ID').Excitatory.first()
    ctype = ann['cell_type'].fillna(ann['hemibrain_type'])

    def type_of(f):
        t = ctype.get(f, np.nan)
        return str(t) if isinstance(t, str) else f'untyped_{f}'

    # 1. Score of each inhibitory neuron X: how strongly it inhibits MN9's
    #    excitatory premotor neurons, weighted by their drive onto MN9 (L + R).
    to_mn9 = con[con.Postsynaptic_ID.isin(MN9.values()) & (con.Excitatory > 0)]
    m = to_mn9.groupby('Presynaptic_ID').Connectivity.sum()
    xp = con[(con.Excitatory < 0) & con.Postsynaptic_ID.isin(m.index)]
    s_x = (xp.Connectivity * xp.Postsynaptic_ID.map(m)).groupby(xp.Presynaptic_ID).sum()

    def route_table(ids):
        out = con[con.Presynaptic_ID.isin(ids)]
        w = out.groupby('Postsynaptic_ID').Connectivity.sum()
        r = (w * s_x.reindex(w.index).fillna(0))
        r = r[r > 0]
        df = pd.DataFrame({'neuron': r.index, 'weight': r.values})
        df['cell_type'] = [type_of(f) for f in df.neuron]
        by_type = df.groupby('cell_type').agg(weight=('weight', 'sum'),
                                              neurons=('neuron', lambda x: sorted(int(i) for i in x)))
        by_type['share'] = by_type.weight / by_type.weight.sum()
        return by_type.sort_values('weight', ascending=False)

    # 2. Screen types: IDs in v783 (the 17 v1.0 types use their matched IDs).
    rows = []
    for name, ids in sez.items():
        ids = [ID_MAP.get(int(i), int(i)) for i in v783_inputs.get(name, ids)]
        present = [int(i) for i in ids if int(i) in model_ids]
        signs = sign.reindex(present)
        all_inh = len(present) > 0 and bool((signs < 0).all())
        score = float(route_table(present).weight.sum()) if all_inh else np.nan
        rows.append({'cell_type': name, 'ids': present, 'n_listed': len(ids),
                     'n_in_v783': len(present), 'all_inhibitory': all_inh,
                     'lab_fraction': float(lab.get(name, np.nan)), 'score': score})
    screen = pd.DataFrame(rows)
    inh = screen[screen.all_inhibitory].sort_values('score', ascending=False)
    ph_score = float(inh.loc[inh.cell_type == 'phantom', 'score'].iloc[0])
    negatives = inh[(inh.lab_fraction == 0)]
    # Take the 8 highest-scoring lab-negative types, skipping any type that
    # shares a neuron with a higher-ranked type already chosen (overlapping
    # lines would not be independent controls).
    chosen, used, skipped = [], set(), []
    for r in negatives.itertuples():
        if used & set(r.ids):
            skipped.append({'cell_type': r.cell_type,
                            'overlaps': sorted(int(i) for i in used & set(r.ids))})
            continue
        chosen.append(r.Index)
        used |= set(r.ids)
        if len(chosen) == 8:
            break
    panel = negatives.loc[chosen]

    # 3 and 4. Routes for Phantom and Tentacular.
    ph_routes = route_table(PHANTOM)
    tent_ids = inh.loc[inh.cell_type == 'tentacular', 'ids'].iloc[0]
    tent_routes = route_table(tent_ids)

    # 5. Sham: inhibitory central neurons outside the screen, no strong path
    #    (edges >= STRONG synapses) of 3 steps or fewer to the route or MN9.
    targets = set(MN9.values()) | set(ph_routes.neurons.iloc[0])
    for t in ['CB0553', 'CB0493', 'DNge080']:  # Roundup, CB0493, DNge080
        targets |= {int(f) for f in ctype[ctype == t].index}
    strong = con[con.Connectivity >= STRONG]
    reach = set(targets)
    frontier = set(targets)
    for _ in range(3):
        frontier = set(strong[strong.Postsynaptic_ID.isin(frontier)].Presynaptic_ID) - reach
        reach |= frontier
    screen_ids = {i for ids in screen.ids for i in ids}
    out_tot = con.groupby('Presynaptic_ID').Connectivity.sum()
    cand = [f for f in out_tot.index
            if sign.get(f, 0) < 0 and f not in reach and f not in screen_ids
            and ann['super_class'].get(f) == 'central']
    cand = out_tot.reindex(cand)
    sham = []
    for p in PHANTOM:
        pool = cand.drop(sham, errors='ignore')
        best = int((pool - out_tot[p]).abs().idxmin())
        sham.append(best)

    # 6. Bias eligibility and calibration groups.
    sc = ann['super_class'].reindex(comp.index)
    no_bias = sc.isin(NO_BIAS)
    groups = pd.Series([type_of(int(f)) for f in comp.index[~no_bias.values]])

    result = {
        'score_definition': 'syn(T->X) * syn(X->P) * syn(P->MN9 left+right); X inhibitory, P excitatory',
        'phantom_score': ph_score,
        'inhibitory_screen_types': int(len(inh)),
        'lab_negative_inhibitory_types': int(len(negatives)),
        'lab_negative_types_scoring_above_phantom': int((negatives.score > ph_score).sum()),
        'control_panel_skipped_for_overlap': skipped,
        'control_panel': [
            {'cell_type': r.cell_type, 'ids': r.ids, 'n_listed': r.n_listed,
             'n_in_v783': r.n_in_v783, 'score_relative_to_phantom': round(r.score / ph_score, 2)}
            for r in panel.itertuples()],
        'phantom_routes_top5': [
            {'cell_type': t, 'share': round(float(r.share), 3), 'neurons': r.neurons}
            for t, r in ph_routes.head(5).iterrows()],
        'tentacular_ids': tent_ids,
        'tentacular_routes_top5': [
            {'cell_type': t, 'share': round(float(r.share), 3), 'neurons': r.neurons}
            for t, r in tent_routes.head(5).iterrows()],
        'sham': {
            'rule': f'inhibitory, central, not in the screen, no path of 3 steps or fewer '
                    f'(edges of {STRONG}+ synapses) to Scapula, Roundup, CB0493, DNge080 or MN9; '
                    f'closest output size to each Phantom neuron',
            'neurons': sham,
            'output_synapses': [int(out_tot[f]) for f in sham],
            'phantom_output_synapses': [int(out_tot[p]) for p in PHANTOM],
            'candidates': int(len(cand)),
            'neurons_within_3_steps': int(len(reach)),
            'cell_types': [type_of(f) for f in sham],
        },
        'bias': {
            'no_bias_classes': NO_BIAS,
            'neurons_biased': int((~no_bias).sum()),
            'neurons_not_biased': int(no_bias.sum()),
            'calibration_groups': int(groups.nunique()),
            'untyped_neurons_as_own_group': int(groups.str.startswith('untyped_').sum()),
        },
        'screen_types_with_missing_v783_ids': [
            {'cell_type': r.cell_type, 'n_listed': r.n_listed, 'n_in_v783': r.n_in_v783}
            for r in screen.itertuples() if r.n_in_v783 < r.n_listed],
    }
    Path(args.out).write_text(json.dumps(result, indent=1))
    print(json.dumps({k: v for k, v in result.items() if k != 'screen_types_with_missing_v783_ids'}, indent=1))
    print('screen types with missing v783 IDs:', len(result['screen_types_with_missing_v783_ids']))


if __name__ == '__main__':
    main()
