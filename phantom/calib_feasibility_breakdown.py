"""Exploratory, not pre-registered: rerun the 10 validation seeds (1990-1999) of
calib_feasibility.py with the final biases (deterministic, same spikes) and break the
result down per trial, and for the non-runaway trials only. Output printed and saved
to /tmp/cf/breakdown.json, then copied into calib_feasibility.json as
validation_breakdown. Run from the repo root."""
import sys, json, numpy as np
sys.path.insert(0, 'phantom')
import calib_feasibility as cf, state
C='/home/claude/ext/shiu_wt/Completeness_783.csv'; P='/home/claude/ext/shiu_wt/Connectivity_783.parquet'
A='/home/claude/ext/annot/supplemental_files/Supplemental_file1_neuron_annotations.tsv'
cf._init(C, P, A)
ids=cf._W['ids']; isb=cf._W['isb']; b=state.biased_neurons(C, A)
gl, ginv = np.unique(b['groups'].to_numpy().astype(str), return_inverse=True); gs=np.bincount(ginv).astype(float)
bias=np.load('phantom/results/calib_feasibility_bias.npy'); nb=bias[ginv]
pos={int(f):i for i,f in enumerate(ids)}
per=[]; rg=[]
for s in range(1990, 2000):
    seed, counts, early, wall = cf._trial((s, nb, 1))
    cb=counts[isb].astype(float); r=np.bincount(ginv, weights=cb)/gs
    per.append({'seed': s, 'mean_biased_Hz': float(cb.mean()), 'runaway': bool(cb.mean()>6),
                **{k: [int(counts[pos[f]]) for f in v] for k, v in cf.READOUTS.items()}})
    if cb.mean() <= 6: rg.append(r)
    print(per[-1], flush=True)
rate=np.mean(rg, axis=0); st=cf.group_stats(rate, gs)
kc={g: [round(float(bias[i]),3), round(float(rate[i]),3)] for i,g in enumerate(gl) if g in ('KCg-m','KCab')}
json.dump({'per_trial_readout_spikes_0.5_1.5s': per, 'quiet_trials_only': st, 'kc_quiet': kc}, open('/tmp/cf/breakdown.json','w'), indent=1)
print(st, kc)
