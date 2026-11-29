"""Independent workbook import and formula cross-check (pip install openpyxl)."""
import sys
from pathlib import Path
from openpyxl import load_workbook
from replay import read_cells

path = Path(sys.argv[1])
expected = read_cells(path)
sheet = load_workbook(path, read_only=True, data_only=True)["Global Carbon Budget"]
seen = set()
for y, f, u, a, o, m, c, b in sheet.iter_rows(min_col=1, max_col=8, values_only=True):
    if not isinstance(y, (int, float)) or y not in expected:
        continue
    seen.add(y)
    residual = f + u - a - o - c
    assert all(abs(x - float(z)) < 1e-10 for x, z in zip((m, residual, residual-u, b), expected[y])), y
assert seen == set(expected)
print("All 68 years match across both independent workbook readers.")
