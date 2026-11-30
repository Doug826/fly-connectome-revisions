"""Runner check: the new runner must match the authors' code spike for spike.

For each experiment and seed:
1. Seed Brian2 and run one trial with the authors' own run_trial() from their
   model.py (commit 91bdd1e), at 50 Hz as in v1.0.
2. Take the stimulated neurons' spikes as the input events. The authors'
   helper sets those neurons' refractory period to 0 ms, and each Poisson
   event adds 68.75 mV to v, so every event gives exactly one spike one time
   step later.
3. Replay those events through the new runner, with the same refractory
   setting, and compare every spike in the network: same neuron, same step.

v1.0 itself was unseeded, so it can't be replayed this way; its batches are
only used to compare firing rates.

Usage:
    python phantom/check_runner.py --authors-repo PATH --comp PATH --con PATH
"""

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import brian2
from brian2 import Hz, ms

sys.path.insert(0, str(Path(__file__).resolve().parent))
from runner import Runner, Trial  # noqa: E402

EXPERIMENTS = {
    # name: FlyWire IDs of the stimulated neurons (from the v1.0 manifest)
    'phantom': [720575940637763135, 720575940616103218],
    'roundup': [720575940607272649, 720575940623211725],
    'peacock': [720575940612030899, 720575940623687757,
                720575940627081534, 720575940618563664],
}


def load_authors_model(repo):
    spec = importlib.util.spec_from_file_location('authors_model', Path(repo) / 'model.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--authors-repo', required=True)
    ap.add_argument('--comp', required=True)
    ap.add_argument('--con', required=True)
    ap.add_argument('--seeds', type=int, nargs='+', default=[101, 102, 103])
    ap.add_argument('--bias', action='store_true',
                    help='build the runner with the bias term (set to zero)')
    ap.add_argument('--out', default='phantom/results/runner_check.json')
    args = ap.parse_args()

    am = load_authors_model(args.authors_repo)
    params = dict(am.default_params)
    params['r_poi'] = 50 * Hz       # v1.0 stimulation rate
    params['t_run'] = 1000 * ms

    pool = sorted({f for ids in EXPERIMENTS.values() for f in ids})
    t0 = time.time()
    runner = Runner(args.comp, args.con, input_pool_ids=pool, bias=args.bias)
    print(f'runner built in {time.time() - t0:.0f} s', flush=True)
    dt_steps = 1  # an input event at step k gives a spike at step k + 1

    results = []
    for name, stim in EXPERIMENTS.items():
        exc = [runner.idx[f] for f in stim]
        for s in args.seeds:
            brian2.seed(s)
            t0 = time.time()
            ref = am.run_trial(exc, [], [], args.comp, args.con, params)
            t_ref = time.time() - t0
            ref_set = {(int(i), int(round(float(t) / runner.dt)))
                       for i, ts in ref.items() for t in np.asarray(ts)}

            stim_idx = set(exc)
            inputs = sorted((runner.ids[i], step) for i, step in ref_set if i in stim_idx)
            trial = Trial(
                input_ids=[f for f, _ in inputs],
                input_times=[(step - dt_steps) * runner.dt for _, step in inputs],
                zero_rfc_ids=stim,
            )
            t0 = time.time()
            spikes, _ = runner.run(trial, 1000 * ms)
            t_run = time.time() - t0
            new_set = {(runner.idx[int(f)], int(k)) for f, k in zip(spikes.flywire_id, spikes.step)}

            only_ref = ref_set - new_set
            only_new = new_set - ref_set
            row = {
                'experiment': name, 'seed': s,
                'spikes_authors': len(ref_set), 'spikes_runner': len(new_set),
                'neurons_active': len({i for i, _ in ref_set}),
                'only_in_authors': len(only_ref), 'only_in_runner': len(only_new),
                'identical': not only_ref and not only_new,
                'seconds_authors': round(t_ref, 1), 'seconds_runner': round(t_run, 1),
            }
            results.append(row)
            print(json.dumps(row), flush=True)

            if name != 'roundup':
                continue
            # Silencing and cutting: silence the 3 busiest non-stimulated
            # neurons with the authors' own silence(), same seed, and compare
            # with the runner's silence_ids and with cutting every outgoing
            # pair of those neurons (two routes that must agree).
            counts = {}
            for i, _ in ref_set:
                if i not in stim_idx:
                    counts[i] = counts.get(i, 0) + 1
            slnc = [i for i, _ in sorted(counts.items(), key=lambda kv: -kv[1])[:3]]
            slnc_ids = [int(runner.ids[i]) for i in slnc]
            brian2.seed(s)
            ref2 = am.run_trial(exc, [], slnc, args.comp, args.con, params)
            ref2_set = {(int(i), int(round(float(t) / runner.dt)))
                        for i, ts in ref2.items() for t in np.asarray(ts)}
            inputs2 = sorted((runner.ids[i], step) for i, step in ref2_set if i in stim_idx)
            pairs = [(f, int(runner.ids[j])) for f in slnc_ids
                     for j in np.unique(runner.post[runner.pre == runner.idx[f]])]
            for label, extra in [('silence_ids', {'silence_ids': slnc_ids}),
                                 ('cut_pairs', {'cut_pairs': pairs})]:
                trial2 = Trial(input_ids=[f for f, _ in inputs2],
                               input_times=[(k - dt_steps) * runner.dt for _, k in inputs2],
                               zero_rfc_ids=stim, **extra)
                sp2, _ = runner.run(trial2, 1000 * ms)
                new2 = {(runner.idx[int(f)], int(k)) for f, k in zip(sp2.flywire_id, sp2.step)}
                row2 = {
                    'experiment': f'roundup, 3 neurons silenced via {label}', 'seed': s,
                    'spikes_authors': len(ref2_set), 'spikes_runner': len(new2),
                    'spikes_removed_by_silencing': len(ref_set) - len(ref2_set),
                    'only_in_authors': len(ref2_set - new2), 'only_in_runner': len(new2 - ref2_set),
                    'identical': ref2_set == new2,
                }
                results.append(row2)
                print(json.dumps(row2), flush=True)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps({'brian2': brian2.__version__, 'bias_term': args.bias, 'results': results}, indent=1))
    ok = all(r['identical'] for r in results)
    print('ALL IDENTICAL' if ok else 'MISMATCH')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
