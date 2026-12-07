#!/usr/bin/env python3
"""Replay the published figure numbers from the authors' Zenodo ZIP.

Pass the intact Rapid_soil_moisture_swings.zip as argv[1]. No dependencies.
Preprocessing, event inference, or causality are not tested here.
"""
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ARCHIVE_SHA = "9c7b27a3885e6a93d789d773239f9065b463a1daae1edd80ae20ac25fa1c356d"
tag = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
ROOT = "Rapid_soil_moisture_swings/data/"


def read(archive, fig, panel, wanted):
    with ZipFile(BytesIO(archive.read(ROOT + f"fig{fig}_source_data.xlsx"))) as xlsx:
        index = 1 + ord(panel) - ord("a")
        workbook = ET.fromstring(xlsx.read("xl/workbook.xml"))
        assert workbook.find(tag + "sheets")[index - 1].get("name") == f"Fig{fig}{panel}"
        with xlsx.open(f"xl/worksheets/sheet{index}.xml") as stream:
            events = ET.iterparse(stream, ("start", "end"))
            rows = None
            for ev, elem in events:
                if ev == "start" and elem.tag == tag + "sheetData":
                    rows = elem
                if ev != "end" or elem.tag != tag + "row":
                    continue
                if elem.get("r") != "1":
                    values = {}
                    for cell in elem:
                        k = cell.get("r").rstrip("0123456789")
                        if k in wanted and cell.get("t", "n") == "n":
                            v = cell.findtext(tag + "v")
                            if v is not None:
                                values[k] = Decimal(v)
                    if all(k in values for k in wanted):
                        yield tuple(values[k] for k in wanted)
                rows.remove(elem)


def map_cells(archive, fig, panel):
    result = {}
    # Both sheets report values to 0.01 of their labeled units. Check, don't assume.
    for x, y, v in read(archive, fig, panel, "ABC"):
        key = int(8*x), int(8*y)
        assert key[0] == 8*x and key[1] == 8*y and key[0] % 2 and key[1] % 2
        assert key not in result and abs(100*v - round(100*v)) < Decimal("1e-9"), (key, v)
        # Carry exact integer units of 10^-5 Tg C/y throughout.
        result[key] = round(100*v) * (10 if fig == 3 else 1)
    return result


def out(label, v):
    print(f"{label}: {v/100000:+.5f} Tg C/y")


def main():
    path = Path(sys.argv[1])
    with path.open("rb") as stream:
        assert sha256(stream.read()).hexdigest() == ARCHIVE_SHA
    with ZipFile(path) as archive:
        net = {}
        for panel in "ad":
            bas = {}
            for k, cols, start, end in [
                ("historical","AB",1950,1979),("recent","AB",1992,2021),
                ("low","AD",2070,2099),("high","AF",2070,2099)
            ]:
                r = dict(read(archive, 2, panel, cols))
                bas[k] = sum((Fraction(r[y]) for y in range(start,end+1)), Fraction()) / 30
            print(panel,"rates", {k:float(v) for k,v in bas.items()})
            for k in ("low","high"):
                print(panel,k,"change vs early/recent (%)",
                      *(round(100*float(bas[k]/bas[b]-1),4) for b in ("historical","recent")))
        compound = {}
        for panel in "ab":
            a = map_cells(archive,4,panel)
            compound[panel] = a
            s = sum(a.values())
            out("compound "+panel,s)
            out("compound "+panel+" negative cells",sum(v for v in a.values() if v<0))
            out("compound "+panel+" positive cells",sum(v for v in a.values() if v>0))
        residual = defaultdict(int)
        for start, through, stop, whole, c in ("abcda","efghb"):
            a,b,d,g = [map_cells(archive,3,p) for p in (start,through,stop,whole)]
            print("Fig3 supports", [len(q) for q in (a,b,d,g)],
                  "all agree", set(a)==set(b)==set(d)==set(g))
            for p,q in zip((start,through,stop,whole),(a,b,d,g)):
                net[p] = sum(q.values())
                out("stage "+p,net[p])
            cc = compound[c]
            print("extra compound coordinates", len(set(cc)-set(g)), "reverse", len(set(g)-set(cc)))
            out("extra compound cells",sum(cc[k] for k in set(cc)-set(g)))
            print("stage cell discrepancies",sum(g[k]!=a[k]+b[k]+d[k] for k in g))
            for k in set(a)|set(b)|set(d)|set(g):
                residual[whole] += g.get(k,0)-a.get(k,0)-b.get(k,0)-d.get(k,0)
            out("whole minus sum of stage panels",residual[whole])
        gross = sum(net[p] for p in "dh")
        ctotal = sum(sum(q.values()) for q in compound.values())
        out("net over both full events",gross)
        out("net compound both directions",ctotal)
        print("compound share", float(Fraction(ctotal,gross))*100)
        print("dry phase share",float(Fraction(net["a"]+net["g"],gross))*100)


if __name__ == "__main__":
    main()
