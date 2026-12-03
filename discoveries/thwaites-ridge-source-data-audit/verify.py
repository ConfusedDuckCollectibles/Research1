"""Replay the Thwaites Figure 5 and Figure 4b source-data checks."""
from decimal import Decimal as D
from hashlib import sha256
from pathlib import Path
import sys
from openpyxl import load_workbook

workbook = Path(sys.argv[1])
expected = "6ce679fd254b49c95103ef334b6dee4275129b29253c4506bc27a39b602fe75e"
if sha256(workbook.read_bytes()).hexdigest() != expected:
    raise SystemExit("Unexpected workbook; check whether publisher changed it.")
wb = load_workbook(workbook, read_only=True, data_only=True)

def rows(name):
    raw = iter(wb[name].values)
    headers = next(raw)
    rs = [dict(zip(headers, row)) for row in raw]
    by_year = {r["Year"]: r for r in rs}
    assert len(rs) == len(by_year)
    return by_year

ridge = rows("Figure 5")
assert set(ridge) == set(range(1996, 2101))
for k, crosses in enumerate((0, 7, 7, 8, 9, 9, 9)):
    col = f"L={k} km probability"
    values = [D(str(r[col])) for r in ridge.values()]
    assert all(abs(15*p - round(15*p)) < D("1e-12") for p in values)
    first = min((y for y, r in ridge.items() if r[col] > 0), default=None)
    p = D(str(ridge[2100][col]))
    assert round(15*p) == crosses
    print(f"L={k}: {100*p:.3f}% in 2100; first positive row: {first}")
assert min(y for y, r in ridge.items() if r["L=1 km probability"] > 0) == 2032
sle = rows("Figure 4b")[2100]
base, case, long = (D(str(sle[k])) for k in (
    "ISMIP6 ensemble mean [mm]", "GZ 3 km SLE [mm]", "GZ 5 km SLE [mm]"))
assert D("27.80") < 100*(case/base-1) < D("27.81")
assert D("1.98") < long/base < D("1.99")
print(f"3 km vs ISMIP6: {case:.6f} mm vs {base:.6f} mm, +{100*(case/base-1):.6f}%")
print(f"5 km vs ISMIP6: {long:.6f} mm / {base:.6f} mm = {long/base:.6f}x")
wb.close()
