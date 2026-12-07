#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src="$PWD"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cd "$d"
cp "$src"/*.py "$src"/*.cpp "$src/basis32.txt" .
export PYTHONDONTWRITEBYTECODE=1
python3 sections32.py > basis.out
python3 - <<'PY'
import ast
from pathlib import Path
printed = ast.literal_eval(Path("basis.out").read_text().split(" point count")[0][6:])
assert [int(t) for t in Path("basis32.txt").read_text().split()] == sum(printed, [])
PY
for n in enumerate32 allsing32 degree2-32 degree2-alt32 base-replay32; do
  "${CXX:-c++}" -std=c++17 -O3 "$n.cpp" -o "$n"
done
./enumerate32 > survivors32.txt 2>hist32.txt
./allsing32 > allsing32.txt 2>allsing32.hist
./base-replay32 > base-replay32.survivors 2>base-replay32.log
diff <(LC_ALL=C sort survivors32.txt) <(LC_ALL=C sort base-replay32.survivors)
diff <(LC_ALL=C sort allsing32.txt) <(sed -n 's/^S //p' base-replay32.log | LC_ALL=C sort)
diff hist32.txt <(grep -v '^S ' base-replay32.log)
./degree2-32 > d2-out 2>d2-log
./degree2-alt32 > d2-alt-out 2>d2-alt-log
test ! -s d2-out
test ! -s d2-alt-out
diff d2-log d2-alt-log
grep -Fxq 'degree-two sites 467544 ranks 0 0 0 0 2322 465222' d2-log
python3 rational-sing-type.py > rational.out
python3 - <<'PY'
from pathlib import Path
from collections import Counter
import ast
hist = dict(tuple(map(int,l.split())) for l in Path('hist32.txt').read_text().splitlines())
assert sum(hist.values()) == 1082401
counts = Counter()
for l in Path('rational.out').read_text().splitlines():
    if l.startswith('('):
        t, value = l.rsplit(' ',1)
        if not t.startswith('(7') or t.startswith('(72, [') or t.startswith('(71, ['): continue
        n, types = ast.literal_eval(t)
        counts[n,types] = int(value)
assert counts[72, ((True,0),(True,0))] == 30
assert sum(v for (n,t),v in counts.items() if len(t)==2)==30
assert "higher Counter({(71, 'cusp delta1'): 90, (72, 'cusp delta1'): 30})" in Path('rational.out').read_text()
assert "EXCEPTION" not in Path('rational.out').read_text()
print('1,082,401 divisors; 30 two-node candidates, all have two nonsplit nodes.')
PY
python3 lower_witness.py | tail -1
cat d2-log
