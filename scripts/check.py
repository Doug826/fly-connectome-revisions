"""One-command review check for this repository.

    python scripts/check.py
    python scripts/check.py --add-to-manifest PATH   (see below)

Needs: python with numpy, pandas, pyarrow, brian2==2.11.0, cython; git; GitHub
access the first time (nothing else is downloaded, no keys, no cost).
Takes about 3-4 minutes on 2 CPUs with a warm cache (measured about 3.2 minutes; the
first run also clones the inputs). Exit code 0 = every step passed, 1 = a step
failed, 2 = the inputs could not be found, fetched or verified.

Steps:
  0. frozen files unchanged: every file listed in scripts/check_manifest.sha256
     (phantom/prereg/* and the phantom/results/* files of origin/main when the
     manifest was made) has the same sha256. A changed or missing file fails. A new
     file under those folders is reported as new and is not a failure.
  1. wiring_choices.py regenerates phantom/prereg/wiring_choices.json byte for byte.
  2. check_state.py passes. It reports 9 checks; 7 are substantive (biased set and
     groups 44,066 / 8,645 per STAGE1, starting voltages, noise events, two
     conditions, noise path off equivalence, noise reaches only biased, same
     condition twice). sanity_run and wall_time always pass and are informational.
  3. "amended set": imports phantom/exploratory/calib_nolatch.py and checks the
     amended biased set and groups are 38,804 / 8,615 (AMENDMENT1).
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

Input pinning: the authors' repo must be at the pinned commit and clean (no changed
files), and the five input files used (model.py, the two data files, the pickle and
the annotations TSV) must match the sha256 recorded below. A folder without .git is
accepted only if those hashes match. Any mismatch exits 2.

Frozen manifest: to add a new results file on purpose, run
    python scripts/check.py --add-to-manifest phantom/results/NEW_FILE
which appends its hash to scripts/check_manifest.sha256; commit that change. An
existing entry must not be changed without an amendment (a dated file in
phantom/prereg/) or a clear stated reason in the commit message.

Writes no tracked file: outputs go to a temporary folder. Clones are cached in
.cache/ and Python writes __pycache__; both are git-ignored.
"""
import hashlib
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
MANIFEST = ROOT / 'scripts' / 'check_manifest.sha256'
FROZEN_DIRS = ('phantom/prereg', 'phantom/results')
# sha256 of the input files, recorded from the pinned clones (STAGE1.md lists the two data hashes).
INPUT_SHA256 = {
    'comp': 'bbb847a4cc2caaa7a16349722d220c087317b946d148d4d592d94d250617a311',
    'con': 'efeb23fb99098e9c390f6869969b2a121a2ee92c833cfc45ecb2c1d8e1af0347',
    'sez': '2bc5a2a8289924f2de39a8e68bdc07025cb6d6c6c6ddc83a973c0cace7cec2ce',
    'model': 'fc45837d7122c6ce2a7f3f2f23c515992e4b232aadb919efabb72337fac88e4e',
    'annot': 'b214970b55d2fbe0853bba536fdcb9e28730f4eb7ab06f600491df795da683cd',
}
# informational checks inside check_state.py: they always pass
STATE_INFO = ('sanity_run', 'wall_time')


class InputError(Exception):
    pass


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_manifest():
    out = {}
    for line in MANIFEST.read_text().splitlines():
        if line.strip():
            digest, rel = line.split(None, 1)
            out[rel.strip()] = digest
    return out


def frozen_files():
    r = subprocess.run(['git', 'ls-files', *FROZEN_DIRS], cwd=ROOT, capture_output=True, text=True)
    if r.returncode == 0 and r.stdout.strip():
        return sorted(r.stdout.splitlines())
    return sorted(str(p.relative_to(ROOT)).replace(os.sep, '/') for d in FROZEN_DIRS
                  for p in (ROOT / d).rglob('*') if p.is_file() and '__pycache__' not in p.parts)


def add_to_manifest(path):
    rel = str(Path(path).resolve().relative_to(ROOT)).replace(os.sep, '/')
    if not rel.startswith(FROZEN_DIRS) or not (ROOT / rel).is_file():
        print(f'{rel}: not a file under {" or ".join(FROZEN_DIRS)}')
        return 2
    if rel in read_manifest():
        print(f'{rel} is already in the manifest; changing an entry needs an amendment or a stated reason')
        return 2
    with open(MANIFEST, 'a') as f:
        f.write(f'{sha256(ROOT / rel)}  {rel}\n')
    print(f'added {rel}; commit scripts/check_manifest.sha256')
    return 0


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
    if (repo / '.git').exists():
        if git('rev-parse', 'HEAD', cwd=repo) != AUTHORS_SHA:
            raise InputError(f'{repo} is not at the pinned commit {AUTHORS_SHA[:7]}')
        if git('status', '--porcelain', '--untracked-files=no', cwd=repo):
            raise InputError(f'{repo} has changed tracked files; use a clean checkout')
    for k, want in INPUT_SHA256.items():  # also the only check for a folder without .git
        got = sha256(need[k])
        if got != want:
            raise InputError(f'{need[k]} has sha256 {got[:12]}..., expected {want[:12]}...')
    return {k: str(p) for k, p in need.items()} | {'repo': str(repo)}


def run(cmd, log):
    t0 = time.time()
    with open(log, 'w') as f:
        rc = subprocess.run(cmd, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT).returncode
    return rc, time.time() - t0


def step_frozen(p, tmp):
    t0 = time.time()
    man = read_manifest()
    bad = []
    for rel, want in man.items():
        f = ROOT / rel
        if not f.is_file():
            bad.append(f'missing {rel}')
        elif sha256(f) != want:
            bad.append(f'changed {rel}')
    new = [r for r in frozen_files() if r not in man]
    note = f'; {len(new)} new file(s) not in manifest: {", ".join(new)}' if new else ''
    if bad:
        return False, f'{len(bad)} frozen file(s) differ: {"; ".join(bad)}', time.time() - t0
    return True, f'{len(man)} frozen files match the manifest{note}', time.time() - t0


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
        sub = [k for k in res['checks'] if k not in STATE_INFO]
        why = (f'{len(sub)} substantive checks pass (plus informational {", ".join(STATE_INFO)}); biased set {bs.get("neurons_biased"):,} '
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
    if r.returncode != 0:
        return False, f'amended-set subprocess exit {r.returncode}: {r.stderr.strip()[-200:]}', dt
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
    if len(sys.argv) == 3 and sys.argv[1] == '--add-to-manifest':
        return add_to_manifest(sys.argv[2])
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
        for name, fn in [('frozen files unchanged', step_frozen),
                         ('wiring_choices reproduces json', step_wiring),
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
