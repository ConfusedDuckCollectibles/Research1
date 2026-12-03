"""Independent exact-rational audit; no external packages or participant data."""
from fractions import Fraction as F
from itertools import product

# (visit denominator, printed improvement %, printed no-decline %)
visits = [(50, 60, 76), (58, 28, 55), (36, 56, 69), (29, 62, 66)]
rows = []
for n, improve, no_decline in visits:
    ir, nr = [[k for k in range(n+1) if p-F(1,2) <= F(100*k,n) < p+F(1,2)]
              for p in (improve, no_decline)]
    assert len(ir) == len(nr) == 1
    rows.append((ir[0], nr[0]-ir[0], n-nr[0]))
assert rows == [(30,8,12),(16,16,26),(20,5,11),(18,1,10)]
print("Recovered categories:", rows)
for cols in [1,2]:
    ta, pa = (sum(row[:cols]) for row in rows[:2])
    diffs = [F(ta+i,70)-F(pa+j,71) for i,j in product(range(21),range(14))]
    extrema = min(diffs),max(diffs)
    expected = (F(100,4970), F(2430,4970)) if cols == 1 else (F(-452,4970), F(1878,4970))
    assert extrema == expected
    print("18-month contrast (percentage points):", [float(100*d) for d in extrema])
assert tuple(x-y for x,y in zip(rows[2],rows[3])) == (2,4,1)
for k in [18,19]:
    print("60-month bounds % and additional statuses for strict majority:",
          [float(F(100*x,70)) for x in [k,k+41]],36-k)
for tx,ct,xt,xc,h in [(F('61.9'),F('77.5'),F('.05'),F('.05'),36),
                      (F(31),F('48.7'),F('.05'),F('.05'),49),
                      (F(31),F('48.7'),F('.5'),F('.05'),49)]:
    x=[100*(1-a/b) for a,b in product([tx-xt,tx+xt],[ct-xc,ct+xc])]
    assert max(x) < h
    print("Five-year risks: gap, relative difference, rounding bounds =",
          float(ct-tx),float(100*(1-tx/ct)),float(min(x)),float(max(x)))
