"""Replay Figure 4b/5 checks from the article's Source Data workbook. Standard library only."""
import sys
import zipfile
from fractions import Fraction as Q
from xml.etree import ElementTree as ET

p = sys.argv[1] if len(sys.argv) > 1 else "41467_2026_77976_MOESM3_ESM.xlsx"
X = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"

def rows(z, sheet):
    tree = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet}.xml"))
    for row in tree.iter(X+"row"):
        v = {c.attrib["r"].rstrip("0123456789"): c.findtext(X+"v")
             for c in row if c.find(X+"v") is not None and c.get("t") not in ("s", "inlineStr")}
        if "A" in v:
            y = int(v.pop("A"))
            yield y, {c: Q(x) for c, x in v.items()}

with zipfile.ZipFile(p) as z:
    seas = dict(rows(z, 2))[2100]
    exceed = dict(rows(z, 3))
print("2100 ISMIP6 mean: %.6f mm" % float(seas["B"]))
for width, col in enumerate("DFHJLN P".replace(" ", "")):
    print("%d km: %.6f mm, %+.4f%% vs ISMIP6" %
          (width, float(seas[col]), 100 * float(seas[col]/seas["B"]-1)))
print("width, first recorded crossing year, count through 2023, count through 2100, fraction among runs not already across in 2023")
for width, col in enumerate(("D","H","L","P","T","X","AB")):
    times = sorted(exceed)
    rounded = {t: round(15*exceed[t][col]) for t in times}
    assert all(abs(15*exceed[t][col]-rounded[t]) < Q("0.0000001") for t in times)
    assert all(rounded[a] <= rounded[b] for a,b in zip(times,times[1:]))
    first = next((t for t in times if rounded[t]), None)
    a,b = rounded[2023],rounded[2100]
    print(width,first,a,b,Q(b-a,15-a))
    if width == 1:
        assert (first,a,b) == (2032,0,7) and rounded[2099] == 6
    if width in (4,5,6):
        assert b == 9 and a == {4:5,5:3,6:5}[width]
assert abs(100*(seas["J"]/seas["B"]-1)-Q("27.80577")) < Q(".00001")
