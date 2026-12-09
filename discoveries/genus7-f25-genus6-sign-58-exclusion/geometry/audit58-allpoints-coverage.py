"""Cross-check the profile gate by literal all-point counting on raw sections."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from checkpoint58 import locate, open_data
from orbit import canonical

p = argparse.ArgumentParser()
p.add_argument('z', type=int, choices=(0, 2))
p.add_argument('stem')
p.add_argument('--period', type=int, default=1, help='check every k-th raw section')
p.add_argument('--offset', type=int, default=0)
p.add_argument('--threads', type=int, default=2)
a = p.parse_args()
assert 0 <= a.offset < a.period
z = a.z
phase = Path(f'z{z}-phase')
keys = Path(f'z{z}-arith/full.txt')
early_path = Path(f'z{z}-arith/early.txt')
full = {tuple(map(int, s.split())) for s in keys.read_text().splitlines()}
early = {tuple(map(int, s.split())) for s in early_path.read_text().splitlines()}
assert early == {(n2, j, b) for n1, n2, n3, j, b, c in full}
report = json.loads((phase / (a.stem + '.json')).read_text())
assert report['z'] == z and (report['lo'], report['hi']) == tuple(map(int, a.stem.split('-')))

def arr(line):
    w = line.split()
    assert w[:4] == ['candidate', 'N', '58', 'A'] and w[10] == 'B' and len(w) == 15
    return tuple(map(int, w[4:10]+w[11:]))

orbits = {}
for line in (phase / (a.stem + '.orbits')).read_text().splitlines():
    sig, row = line.split(' ; ')
    v = arr(row)
    assert v not in orbits
    orbits[v] = tuple(map(int, sig.split()))
assert len(orbits) == report['orbits_in_shard']

env = {**os.environ, 'OMP_NUM_THREADS': str(a.threads)}
raw = accepted = 0
observed = {}
fingerprint = hashlib.sha256()
source = locate(Path(f'z{z}-f1'), a.stem)
with open_data(source) as f:
    def scan():
        global raw
        for line in f:
            if line.startswith('tasks '):
                assert int(line.split()[-1]) == raw == report['smooth'] and not f.read()
                return
            assert line.startswith('candidate N 58 A ')
            if raw % a.period == a.offset:
                fingerprint.update(line.encode())
                yield line
            raw += 1
        raise RuntimeError('no coverage footer')

    def batch(data):
        global accepted
        out = subprocess.run(['./profile58-all-points', str(early_path)], input=''.join(data),
                             text=True, capture_output=True, check=True, env=env).stdout
        input_rows = {r.rstrip("\n") for r in data}
        assert len(input_rows) == len(data)
        for line in out.splitlines():
            stats, row = line.split('; ')
            input_rows.remove(row)
            sig = tuple(map(int, stats.split()))
            assert (sig[1], sig[3], sig[4]) in early
            is_full = sig in full
            selected = canonical(arr(row))
            assert is_full == (selected in orbits), (selected, sig, is_full)
            if is_full:
                assert orbits[selected] == sig == observed.setdefault(selected, sig)
            accepted += is_full
        assert all(canonical(arr(row)) not in orbits for row in input_rows)
        return len(data) - len(input_rows)

    from itertools import islice
    it = scan()
    checked = passed = 0
    while data := list(islice(it, 8192)):
        checked += len(data)
        passed += batch(data)
assert checked > 0
if a.period == 1:
    assert raw == checked and passed == report['pass2'] and accepted == report['match']
    assert observed == orbits
print(f'z={z} shard={a.stem}; literal all-point count, {checked}/{raw} raw profiles; early={passed}; accepted={accepted}; matched_orbits={len(observed)}; sample_sha256={fingerprint.hexdigest()}')
