#!/usr/bin/env python3
"""Match the released Figure 4 pressure–temperature data to published criteria."""
import argparse
from decimal import Decimal
from math import fsum
from pathlib import Path, PurePosixPath
import re
from statistics import mean
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def table(path, sheet):
    with ZipFile(path) as zip_:
        workbook = ET.fromstring(zip_.read("xl/workbook.xml"))
        sheets = {s.attrib["name"]: next(v for k, v in s.attrib.items() if k.endswith("}id"))
                  for s in workbook.findall(".//{*}sheet")}
        rels = ET.fromstring(zip_.read("xl/_rels/workbook.xml.rels"))
        target = next(s.attrib["Target"] for s in rels if s.attrib["Id"] == sheets[sheet])
        filename = str(PurePosixPath("xl", target)) if not target.startswith("/") else target[1:]
        root = ET.fromstring(zip_.read(filename))
    cells = {}
    for c in root.findall(".//{*}c"):
        col, r = re.fullmatch(r"([A-Z]+)([0-9]+)", c.attrib["r"]).groups()
        if int(r) >= 4 and len(col) == 1 and "A" <= col <= "U" and c.attrib.get("t", "n") == "n":
            v = c.find("{*}v")
            if v is not None and v.text is not None:
                cells[int(r),ord(col)-65] = Decimal(v.text)
    ret = {}
    for row in range(4, max(r for r, _ in cells)+1):
        for col in range(0,21,3):
            vals = [cells.get((row,col+i)) for i in range(3)]
            if all(v is None for v in vals):
                continue
            assert all(v is not None for v in vals)
            p,u,t = vals
            k = (col//3+1,p)
            assert k not in ret
            ret[k] = (u,t)
    return ret


def slope(data):
    p = [float(k[1]) for k in data]
    t = [float(v[1]) for v in data.values()]
    pc,tc = mean(p),mean(t)
    return fsum((x-pc)*(y-tc) for x,y in zip(p,t))/fsum((x-pc)**2 for x in p)


def picture(path, onset, alternative):
    from PIL import Image
    im = Image.open(path).convert("RGB")
    assert im.size == (1055,769), "Use the linked lw1200 PNG, not a rescaled screenshot"
    # Two unambiguous blue circles, in windows containing both possible y values.
    for p,xlo,xhi,ylo,yhi in [("91.5",947,973,375,427),("78.6",826,847,395,454)]:
        pixels = []
        for x in range(xlo,xhi):
            for y in range(ylo,yhi):
                r,g,b = im.getpixel((x,y))
                if 90 <= r <= 116 and 141 <= g <= 169 and b >= 242:
                    pixels.append(y)
        assert len(pixels) >= 200
        plotted = (692-mean(pixels))*160/651  # y=692 at 0 K, y=41 at 160 K
        candidates = [k for k in onset if k[0] == 2 and abs(k[1]-Decimal(p)) < Decimal('0.000001')]
        assert len(candidates) == 1
        a,b = (float(q[candidates[0]][1]) for q in (onset,alternative))
        assert abs(plotted-a) < .5 and abs(plotted-b) > 5
        print(f"Figure marker at {p} GPa: approximately {plotted:.2f} K")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("--image",type=Path)
    a=p.parse_args()
    f=a.inputs
    main = table(f/"fig4.xlsx","Figure 4 (1)")
    criteria = {k:table(f/"ed8.xlsx","Extended Data Fig. 8"+c)
                for k,c in zip(("99.5%","90%","50%","10%"),"abcd")}
    assert len(main) == 49
    for data in criteria.values():
        assert main.keys() == data.keys() and all(data[k][0] == main[k][0] for k in main)
    assert main == criteria["90%"] and main != criteria["99.5%"]
    onset = criteria["99.5%"]
    maximum,k = max((onset[k][1]-main[k][1],k) for k in main)
    assert all(onset[k][1]>main[k][1] for k in main)
    print(f"Figure 4 spreadsheet equals the 90% criterion at all {len(main)} rows")
    print(f"Maximum temperature difference: {maximum} K (sample {k[0]}, {k[1]} GPa)")
    for key,data in [("Figure 4 workbook",main),*criteria.items()]:
        print(f"{key:17s} slope {slope(data):.6f} K/GPa; sample 2 at 91.5 GPa: {data[2,Decimal('91.5')][1]} K")
    if a.image:
        picture(a.image,onset,main)
