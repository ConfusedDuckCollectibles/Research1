import sys
from pathlib import Path

a = Path(sys.argv[1]).read_text().splitlines()
b = Path(sys.argv[2]).read_text().splitlines()
assert a.pop(0) == "tables ready"
assert len(a) == len(b) == 4
for j, size, invalid in [(0,34636833,1452),(2,33554432,0)]:
    assert a[j].split()[:7] == b[j].split()
    counts = dict(tuple(map(int,t.split(":"))) for t in a[j+1].split())
    assert counts == dict(tuple(map(int,t.split(":"))) for t in b[j+1].split())
    assert int(b[j].split()[2]) == size and int(b[j].split()[4]) == invalid
    assert sum(counts.values()) == size-invalid and 72 not in counts
print("Full histograms match; no 72-point cubic cover.")
