"""One-command review check for this repository.

    python scripts/check.py

Needs: python with numpy, pandas, pyarrow, brian2==2.11.0, cython; git; GitHub
access the first time (nothing else is downloaded, no keys, no cost).
Takes about 6 minutes on 2 CPUs. Exit code 0 = every step passed, 1 = a step
failed, 2 = the inputs could not be found or fetched.

Steps:
  1. wiring_choices.py regenerates phantom/prereg/wiring_choices.json byte for byte.
  2. check_state.py passes: biased set and groups 44,066 / 8,645 (STAGE1), seeded
     state and noise replay identically, noise path, same-seed trials identical.
  3. The amended biased set and groups are 38,804 / 8,615 (AMENDMENT1).
  4. check_runner.py at seed 102 (phantom, roundup, roundup with 3 neurons silenced
     by two routes, peacock with about 210,000 spikes): the runner matches the
     authors' run_trial() spike for spike.

Inputs (the authors' model code and data are not in this repo):
  FLY_AUTHORS_REPO  path to a checkout of philshiu/Drosophila_brain_model at
                    91bdd1e (model.py, Completeness_783.csv, Connectivity_783.parquet,
                    sez_neurons.pickle). If unset, it is cloned into the cache.
  FLY_ANNOT_FILE    path to Supplemental_file1_neuron_annotations.tsv from
                    flyconnectome/flywire_annotations at a83b277. If unset, that
                    repo is cloned into the cache.
  FLY_CHECK_CACHE   cache folder (default: .cache/fly-check in the repo, git-ignored).

Nothing in the repo is written: outputs go to a temporary folder.
"""
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
AUTHORS_URL = 'https://github.com/philshiu/Drosophila_brain_model'
AUTHORS_SHA = '91bdd1e7dcf193f3e7ca5a8933497fcef63b7960'
ANNOT_URL = 'https://github.com/flyconnectome/flywire_annotations'
ANNOT_SHA = 'a83b2776d60d5764cef36b927f5f9679c16c47a2'
ANNOT_REL = 'supplemental_files/Supplemental_file1_neuron_annotations.tsv'
RUNNER_SEED = '102'


class InputError(Exception):
    pass


def git(*args, cwd=None):
    r = subprocess.run(['git', *args], cwd=cwd, capture_output=True, text=True)
    if r.returncode:
        raise InputError(f'git {" ".join(args)} failed: {r.stderr.strip()[-300:]}')
    return r.stdout.strip()


def fetch(url, sha, dest, blobless=False):
    if not (Path(dest) / '.git').exists():
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
        extra = ['--filter=blob:none', '--no-checkout'] if blobless else []
        print(f'  cloning {url} into {dest}', flush=True)
        git('clone', '-q', *extra, url, str(dest))
    git('checkout', '-q', sha, cwd=dest)  # also populates a --no-checkout clone


def locate():
    cache = Path(os.environ.get('FLY_CHECK_CACHE') or ROOT / '.cache' / 'fly-check')
    env = os.environ.get('FLY_AUTHORS_REPO')
    if env:
        repo = Path(env)
        if (repo / '.git').exists() and git('rev-parse', 'HEAD', cwd=repo) != AUTHORS_SHA:
            raise InputError(f'{repo} is not at the pinned commit {AUTHORS_SHA[:7]}')
    else:
        repo = cache / 'shiu'
        fetch(AUTHORS_URL, AUTHORS_SHA, repo)
    env = os.environ.get('FLY_ANNOT_FILE')
    if env:
        annot = Path(env)
    else:
        fetch(ANNOT_URL, ANNOT_SHA, cache / 'annot', blobless=True)
        annot = cache / 'annot' / ANNOT_REL
    need = {'comp': repo / 'Completeness_783.csv', 'con': repo / 'Connectivity_783.parquet',
            'sez': repo / 'sez_neurons.pickle', 'model': repo / 'model.py', 'annot': annot}
    for k, p in need.items():
        if not p.is_file():
            raise InputError(f'missing {k}: {p}')
    return {k: str(p) for k, p in need.items()} | {'repo': str(repo)}


def run(cmd, log):
    t0 = time.time()
    with open(log, 'w') as f:
        rc = subprocess.run(cmd, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT).returncode
    return rc, time.time() - t0


def step_wiring(p, tmp):
    out = Path(tmp) / 'wiring_choices.json'
    rc, dt = run([sys.executable, 'phantom/prereg/wiring_choices.py', '--con', p['con'],
                  '--comp', p['comp'], '--annot', p['annot'], '--sez', p['sez'],
                  '--lab', 'results/fly_feeding_50hz_predictions.csv',
                  '--inputs', 'results/raw_v783/inputs_batch1.json', '--out', str(out)],
                 Path(tmp) / 'wiring.log')
    same = rc == 0 and out.read_bytes() == (ROOT / 'phantom/prereg/wiring_choices.json').read_bytes()
    return same, 'regenerated file is byte-identical to wiring_choices.json' if same else \
        f'differs from wiring_choices.json (exit {rc}; see kept log)', dt


def step_state(p, tmp):
    out = Path(tmp) / 'state.json'
    rc, dt = run([sys.executable, 'phantom/check_state.py', '--comp', p['comp'], '--con', p['con'],
                  '--annot', p['annot'], '--out', str(out)], Path(tmp) / 'state.log')
    ok, why = False, f'check_state.py exit {rc} (see kept log)'
    if out.exists():
        res = json.loads(out.read_text())
        bad = [k for k, v in res['checks'].items() if not v.get('pass')]
        bs = res['checks'].get('biased_set', {})
        ok = rc == 0 and res.get('all_pass') and not bad \
            and (bs.get('neurons_biased'), bs.get('groups')) == (44066, 8645)
        why = (f'{len(res["checks"])} checks pass; biased set {bs.get("neurons_biased"):,} '
               f'in {bs.get("groups"):,} groups' if ok else f'failed checks: {bad or rc}')
    return bool(ok), why, dt


def step_amended(p, tmp):
    code = (
        "import sys, json\n"
        f"sys.path[:0] = ['phantom', 'phantom/exploratory']\n"
        "import numpy as np, state\n"
        "import calib_feasibility_nokc as base, calib_nolatch as cn\n"
        f"b = base.biased_nokc({p['comp']!r}, {p['annot']!r})\n"
        "keep = ~np.isin(b['ids'], cn.latch_ids())\n"
        "print(json.dumps([int(keep.sum()), int(len(np.unique(b['groups'][keep].to_numpy().astype(str))))]))\n")
    t0 = time.time()
    r = subprocess.run([sys.executable, '-c', code], cwd=ROOT, capture_output=True, text=True)
    dt = time.time() - t0
    try:
        got = json.loads(r.stdout.strip().splitlines()[-1])
    except Exception:
        return False, f'could not compute: {r.stderr.strip()[-200:]}', dt
    ok = got == [38804, 8615]
    return ok, f'amended biased set {got[0]:,} in {got[1]:,} groups' + ('' if ok else ' (expected 38,804 / 8,615)'), dt


def step_runner(p, tmp):
    out = Path(tmp) / 'runner.json'
    rc, dt = run([sys.executable, 'phantom/check_runner.py', '--authors-repo', p['repo'],
                  '--comp', p['comp'], '--con', p['con'], '--seeds', RUNNER_SEED,
                  '--out', str(out)], Path(tmp) / 'runner.log')
    if not out.exists():
        return False, f'check_runner.py exit {rc} (see kept log)', dt
    rows = json.loads(out.read_text())['results']
    n_ok = sum(r['identical'] for r in rows)
    top = max(r['spikes_authors'] for r in rows)
    ok = rc == 0 and n_ok == len(rows) and len(rows) == 5
    return ok, f'{n_ok}/{len(rows)} comparisons spike for spike (largest: {top:,} spikes)', dt


def main():
    t_all = time.time()
    print('fly-connectome-revisions check')
    try:
        p = locate()
    except InputError as e:
        print(f'INPUT ERROR: {e}')
        return 2
    print(f'  authors repo: {p["repo"]}\n  annotations:  {p["annot"]}', flush=True)
    results = []
    with tempfile.TemporaryDirectory(prefix='fly-check-') as tmp:
        for name, fn in [('wiring_choices reproduces json', step_wiring),
                         ('state check (44,066 / 8,645, seeding)', step_state),
                         ('amended set (38,804 / 8,615)', step_amended),
                         ('runner vs authors, seed 102', step_runner)]:
            print(f'- {name} ...', flush=True)
            try:
                ok, msg, dt = fn(p, tmp)
            except Exception as e:  # a broken step is a failure, not a crash
                ok, msg, dt = False, f'error: {e!r}', 0.0
            results.append(ok)
            print(f'  {"PASS" if ok else "FAIL"} ({dt:.0f} s): {msg}', flush=True)
        failed = not all(results)
        if failed:
            for f in Path(tmp).glob('*.log'):  # keep logs for the reader
                keep = Path(tempfile.gettempdir()) / f'fly-check-{f.name}'
                keep.write_text(f.read_text())
                print(f'  log kept: {keep}')
    print(f'{"CHECK FAILED" if failed else "CHECK PASSED"} in {time.time() - t_all:.0f} s')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
