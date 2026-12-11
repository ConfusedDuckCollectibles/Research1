# A row-alignment error in an earlier soil-moisture swing data release

**Use Zenodo record [24448228](https://doi.org/10.5281/zenodo.24448228) for the published maps.** The [paper](https://doi.org/10.1038/s41558-026-02819-2) links to that record, but the README inside the downloaded archive points back to [23579027](https://doi.org/10.5281/zenodo.23579027). These are separate records, not interchangeable downloads. The earlier workbook sums stage values by spreadsheet row even when a row represents different locations on different sheets. The paper-linked workbook sums by coordinates.

This is a reproducibility finding about the archived data, **not a correction to the paper's global estimate** or a new estimate of plant productivity.

| Figure 3 total | Shared map cells | Totals that differ | Positive-to-negative or negative-to-positive | Earlier → paper-linked total |
|---|---:|---:|---:|---:|
| Dry → wet (panel d) | 231,151 | 203,771 (88.2%) | 31,684 | −171.8232 → −171.0856 TgC/year |
| Wet → dry (panel h) | 177,697 | 137,052 (77.1%) | 24,640 | −68.8776 → −69.3238 TgC/year |

Example: at **90.375° W, 0.875° S**, the earlier dry-to-wet map gives **+0.0003 TgC/year**. Joining the stage rows by location gives **−0.0315 TgC/year**, as does the paper-linked workbook. Global totals across both directions are close (−240.7008 vs −240.4094 TgC/year); summing over the globe hides the location error.

The earlier values reproduce a positional row sum for **every total row** in both panels. The paper-linked values reproduce a coordinate-joined sum for **every total cell**. Differences are counted at an absolute tolerance of 10⁻⁸ in workbook units. Sign reversals exclude changes to or from zero.

## Reproduce

Requires Python 3 and `openpyxl`. Download both original ZIPs using the links above. To verify the inputs, their Zenodo MD5 checksums are `2302e6c6e13f5b563a9d0e13fee84f26` (23579027) and `63471f1b53312eee874da820dbba8bf4` (24448228). Save the code as `check.py` and run `python check.py earlier.zip paper-linked.zip`. This compares the released workbooks, not the underlying event detection or counterfactual model.

```python
from io import BytesIO
from itertools import zip_longest
from math import fsum
from sys import argv
from zipfile import ZipFile

from openpyxl import load_workbook

def workbook(path):
    with ZipFile(path) as archive:
        filename, = [n for n in archive.namelist()
                     if n.endswith("/fig3_source_data.xlsx")]
        return load_workbook(BytesIO(archive.read(filename)),
                             read_only=True, data_only=True)

def read(book, panel):
    rows = [((x, y), z) for x, y, z in book[f"Fig3{panel}"].iter_rows(
        min_row=2, max_col=3, values_only=True)
        if all(isinstance(v, (int, float)) for v in (x, y, z))]
    assert len(dict(rows)) == len(rows), "duplicate coordinates"
    return rows

old, current = map(workbook, argv[1:3])
eps = 1e-8
for panels in ("abcd", "efgh"):
    earlier = [read(old, p) for p in panels]
    released = [dict(read(current, p)) for p in panels]
    old_total = dict(earlier[-1])
    new_total = released[-1]
    assert all(v.keys() == new_total.keys() for v in released[:3])
    for total, *stages in zip_longest(earlier[-1], *earlier[:3]):
        if total is not None:
            assert abs(total[1] - fsum(r[1] for r in stages if r)) < eps
    for cell, total in new_total.items():
        assert abs(total - fsum(m[cell] for m in released[:3])) < eps
    common = old_total.keys() & new_total.keys()
    old_stages = list(map(dict, earlier[:3]))
    assert all(all(k in m for m in old_stages) for k in common)
    assert all(abs(new_total[k] - fsum(m[k] for m in old_stages)) < eps
               for k in common)
    print(panels[-1], len(common),
          sum(abs(old_total[k] - new_total[k]) > eps for k in common),
          sum(old_total[k] * new_total[k] < 0 for k in common),
          round(fsum(old_total.values()) * .01, 4),
          round(fsum(new_total.values()) * .01, 4))
```

Audit prepared with AI assistance and verified by two local parsers. No external peer review.
