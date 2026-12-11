"""The pre-registered GATE, run once on the amended state (phantom/prereg/AMENDMENT1.md).

Procedure fixed before any trial is run; no tuning, no reruns. Per seed 9001-9100: one
no-stimulus trial and one trial with both Scapula neurons silenced (Trial.silence_ids: every
output synapse of those neurons set to zero, the runner's silence mechanism), same seed.
State: biases from phantom/results/explore_calib_nolatch_bias.npy (sha256 checked), Kenyon
cells and the 85 latch neurons unbiased and noise-free, every neuron starts at -52 mV,
+/-1 mV noise at 50 Hz on biased neurons from default_rng([seed, 1]), 1.5 s trials,
readouts over 0.5-1.5 s.

Per-trial records go to phantom/results/gate_trials.jsonl as they finish; a restart resumes
and never redoes a completed (seed, condition). When all 200 are done the five checks are
computed into phantom/results/gate.json.

Check 5 method (STAGE1 section 7): one-sided sign-flip permutation test of the mean paired
difference D = silenced - no stimulus, 10,000 random sign flips with numpy default_rng(0),
p = (1 + #{flipped mean >= observed mean}) / (10,000 + 1). 95% interval for the mean of D:
two-sided BCa bootstrap, 10,000 resamples, scipy.stats.bootstrap with default_rng(0).

Usage (repo root):  python phantom/gate.py
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from brian2 import second

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / 'exploratory'))
import state  # noqa: E402
import calib_feasibility_nokc as base  # noqa: E402
import calib_nolatch as cn  # noqa: E402
from runner import Runner, Trial  # noqa: E402

SEEDS = list(range(9001, 9101))
BIAS_SHA256 = 'a9b6cdc99c524ca01f631676a9a4f4e513652d95f513ddb907a0033a8a0a453b'
N_BIASED, N_GROUPS = 38804, 8615
SCAPULA = cn.VREC['Scapula']
NEURONS = {  # recorded and counted: both sides each
    'Scapula': cn.VREC['Scapula'], 'Roundup': cn.VREC['Roundup'],
    'CB0493': cn.VREC['CB0493'], 'DNge080': cn.VREC['DNge080'],
}
TRIALS = Path('phantom/results/gate_trials.jsonl')
OUT = Path('phantom/results/gate.json')
V_TH_MV = -45.0
N_FLIPS = 10000
N_BOOT = 10000


def load_done():
    done = {}
    if TRIALS.exists():
        for line in TRIALS.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                done[(r['seed'], r['condition'])] = r
    return done


def compute(done):
    from scipy.stats import bootstrap
    ns = [done[(s, 'nostim')] for s in SEEDS]
    sc = [done[(s, 'scapula_silenced')] for s in SEEDS]
    n = len(SEEDS)
    out = {'n_seeds': n, 'seeds': [SEEDS[0], SEEDS[-1]], 'checks': {}}

    # 1 stable
    mb = np.array([t['mean_biased_Hz'] for t in ns])
    k = int((mb > 6.0).sum())
    out['checks']['1_stable'] = {
        'rule': 'at most 5 of 100 no-stimulus trials with mean biased rate above 6 Hz',
        'n_above_6Hz': k, 'threshold_max': 5, 'margin': 5 - k, 'pass': k <= 5,
        'mean_biased_Hz_mean': float(mb.mean()), 'mean_biased_Hz_max': float(mb.max()),
        'seeds_above_6Hz': [t['seed'] for t in ns if t['mean_biased_Hz'] > 6.0]}

    # 2 Scapula fires
    sp = {str(f): float(np.mean([t['spikes'][str(f)] for t in ns])) for f in SCAPULA}
    out['checks']['2_scapula_fires'] = {
        'rule': 'both Scapula neurons at least 1 Hz on average (no-stimulus trials)',
        'mean_rate_Hz': sp, 'threshold_min': 1.0,
        'margin': {f: v - 1.0 for f, v in sp.items()}, 'pass': all(v >= 1.0 for v in sp.values())}

    # 3 premotor excitable
    c3, ok3 = {}, True
    for name in ('Roundup', 'CB0493', 'DNge080'):
        for f in NEURONS[name]:
            r = float(np.mean([t['spikes'][str(f)] for t in ns]))
            v = float(np.mean([t['vmean_mV'][str(f)] for t in ns]))
            gap = v - V_TH_MV  # negative = below threshold
            p = bool(r >= 1.0 or gap >= -5.0)
            ok3 &= p
            c3[f'{name}_{f}'] = {'mean_rate_Hz': r, 'rate_margin_vs_1Hz': r - 1.0,
                                 'mean_v_mV': v, 'v_minus_threshold_mV': gap,
                                 'voltage_margin_vs_minus5mV': gap + 5.0, 'pass': p}
    out['checks']['3_premotor_excitable'] = {
        'rule': 'each neuron at least 1 Hz on average OR mean voltage within 5 mV of threshold (-45 mV)',
        'neurons': c3, 'pass': bool(ok3)}

    # 4 MN9 room to rise
    m = np.array([t['MN9_summed'] for t in ns])
    n50 = int((m > 50).sum())
    out['checks']['4_mn9_room'] = {
        'rule': 'summed MN9 spikes per no-stimulus trial: mean at most 20, and at most 5 of 100 above 50',
        'mean': float(m.mean()), 'mean_margin_vs_20': 20.0 - float(m.mean()),
        'median': float(np.median(m)), 'min_max': [int(m.min()), int(m.max())],
        'n_above_50': n50, 'n_above_50_margin_vs_5': 5 - n50,
        'pass': bool(m.mean() <= 20.0 and n50 <= 5)}

    # 5 silencing Scapula raises MN9
    a = np.array([t['MN9_summed'] for t in sc], dtype=float)
    D = a - m
    obs = float(D.mean())
    rng = np.random.default_rng(0)
    flips = rng.choice([-1.0, 1.0], size=(N_FLIPS, n))
    perm = (flips * D).mean(axis=1)
    cnt = int((perm >= obs - 1e-12).sum())
    p = (1 + cnt) / (N_FLIPS + 1)
    bs = bootstrap((D,), np.mean, n_resamples=N_BOOT, confidence_level=0.95, method='BCa',
                   random_state=np.random.default_rng(0))
    ci = [float(bs.confidence_interval.low), float(bs.confidence_interval.high)]
    out['checks']['5_silencing_raises_mn9'] = {
        'rule': 'one-sided sign-flip p < 0.05 AND mean increase >= 1 summed MN9 spike',
        'mean_nostim': float(m.mean()), 'mean_silenced': float(a.mean()),
        'mean_difference': obs, 'sd_difference': float(D.std(ddof=1)),
        'ci95_two_sided_BCa_bootstrap_10000': ci,
        'n_pairs_positive_negative_zero': [int((D > 0).sum()), int((D < 0).sum()), int((D == 0).sum())],
        'sign_flip': {'n_flips': N_FLIPS, 'rng': 'numpy default_rng(0)', 'n_ge_observed': cnt,
                      'p_one_sided': p, 'p_formula': '(1 + count) / (N + 1)'},
        'p_margin_vs_0.05': 0.05 - p, 'mean_margin_vs_1_spike': obs - 1.0,
        'pass': bool(p < 0.05 and obs >= 1.0)}

    out['gate_pass'] = bool(all(c['pass'] for c in out['checks'].values()))
    out['pass_by_check'] = {k: v['pass'] for k, v in out['checks'].items()}
    return out


def main():
    ids = state.neuron_order(cn.COMP)
    sha = hashlib.sha256(Path(cn.BIAS_PATH).read_bytes()).hexdigest()
    if sha != BIAS_SHA256:
        sys.exit(f'STOP: bias file sha256 {sha} differs from the amendment')
    b0 = base.biased_nokc(cn.COMP, cn.ANNOT)
    lat = cn.latch_ids()
    keep = ~np.isin(b0['ids'], lat)
    bids, bgroups = b0['ids'][keep], b0['groups'][keep]
    glabels, ginv = np.unique(bgroups.to_numpy().astype(str), return_inverse=True)
    if len(bids) != N_BIASED or len(glabels) != N_GROUPS or int((~keep).sum()) != 85:
        sys.exit(f'STOP: counts differ: biased {len(bids)}, groups {len(glabels)}, latch removed {int((~keep).sum())}')
    isb = np.isin(ids, bids)
    bias = np.load(cn.BIAS_PATH)
    assert len(bias) == len(glabels)
    full = np.zeros(len(ids))
    full[isb] = bias[ginv] * 1e-3
    pos = pd.Index(ids)
    mn9_pos = pos.get_indexer(cn.MN9)
    vrec = [f for v in NEURONS.values() for f in v]
    nb_pos = {f: pos.get_loc(f) for f in vrec}

    done = load_done()
    todo = [(s, c) for s in SEEDS for c in ('nostim', 'scapula_silenced') if (s, c) not in done]
    print(f'{len(done)} done, {len(todo)} to run', flush=True)
    if todo:
        runner = Runner(cn.COMP, cn.CON, input_pool_ids=[int(ids[0])], bias=True, noise_ids=bids,
                        record_v_ids=vrec)
        runner.set_bias(full)
        for s, c in todo:
            nc, nst = state.noise_events(s, len(bids), base.DURATION)
            t = Trial(v_start=np.full(len(ids), base.V_REST), noise_channels=nc, noise_steps=nst,
                      silence_ids=[int(f) for f in SCAPULA] if c == 'scapula_silenced' else [])
            t0 = time.time()
            sp, vv = runner.run(t, base.DURATION * second)
            p = pos.get_indexer(sp.flywire_id.to_numpy())
            tt = sp.t.to_numpy()
            w = (tt >= base.WIN[0]) & (tt < base.WIN[1])
            counts = np.bincount(p[w], minlength=len(ids)).astype(np.int32)
            vw = vv[(vv.index >= base.WIN[0]) & (vv.index < base.WIN[1])]
            rec = {'seed': s, 'condition': c,
                   'mean_biased_Hz': float(counts[isb].mean()),
                   'MN9_summed': int(counts[mn9_pos].sum()),
                   'MN9': [int(counts[i]) for i in mn9_pos],
                   'spikes': {str(f): int(counts[nb_pos[f]]) for f in vrec},
                   'vmean_mV': {str(f): float(vw[f].mean() * 1e3) for f in vrec},
                   'wall_s': round(time.time() - t0, 1)}
            with open(TRIALS, 'a') as fh:
                fh.write(json.dumps(rec) + '\n')
            done[(s, c)] = rec
            print(time.strftime('%H:%M:%S'), s, c, round(rec['mean_biased_Hz'], 3), rec['MN9_summed'],
                  rec['wall_s'], flush=True)
    out = compute(done)
    out['state'] = {'bias_file': cn.BIAS_PATH.as_posix(), 'sha256': sha, 'biased_neurons': int(len(bids)),
                    'groups': int(len(glabels)), 'latch_neurons_removed_from_biased': int((~keep).sum()),
                    'latch_ids_listed': int(len(lat)),
                    'silence_mechanism': 'Trial.silence_ids (runner.py): all output synapses of both '
                                         'Scapula neurons set to zero'}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({'gate_pass': out['gate_pass'], 'checks': out['pass_by_check']}, indent=1))


if __name__ == '__main__':
    main()
