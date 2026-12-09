from hashlib import sha256
from pathlib import Path
from sys import argv
import re

reference = Path(argv[1])
for line in (reference / "checksums.txt").read_text().splitlines():
    expected, name = line.split()
    assert sha256(Path(name).read_bytes()).hexdigest() == expected, name

def lines(p):
    return Path(p).read_bytes().splitlines()
def count(p):
    with open(p, "rb") as f:
        return sum(1 for _ in f)

run = Path('census.log').read_text()
run += f"exact real polynomial vectors {count('real.txt')}\n"
run += f"arithmetic polynomial rows {count('formal.out')}\n"
run += re.search(r'^arithmetic rows \d+$',Path('formal.log').read_text(),re.M)[0]+'\n'
run += Path('early.log').read_text()
run += f"independent degree-two passes {count('degree-two.sorted')}\n"
run += Path('orbit.log').read_text()
run += Path('direct.log').read_text()
orbits = lines("orbits.txt")
assert len(orbits)==len(set(orbits))
for l in orbits:
    profile=l.partition(b';')[0].split()
    assert profile[0]==b'61' and profile[3]==b'3'
for label,name in [('A','ray-a.sorted'),('B','ray-b.sorted')]:
    seen=set()
    for l in lines(name):
        m=re.fullmatch(rb"candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)",l)
        assert m,l
        index,n,places,r,s=map(int,m.groups())
        assert 0<=index<len(orbits) and index not in seen and 0<n<=64 and places==29 and 0<=r<=29 and s==0,l
        seen.add(index)
    assert len(seen)==len(orbits)
    run += f"schedule {label}: {len(seen)} orbits, {len(seen)*29} total-place choices, 0 surviving\n"
assert lines("scalar.sorted")==lines("ray-b.sorted")
run += "full scalar schedule B agrees\n"
assert run==(reference/"results.txt").read_text(),run
print(run,end='')
