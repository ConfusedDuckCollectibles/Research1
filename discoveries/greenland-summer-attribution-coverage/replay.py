#!/usr/bin/env python3
"""Replay the Greenland coverage check from unmodified public inputs."""
import csv
from hashlib import sha256
from io import BytesIO
from math import fsum, isclose
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ZH = "fe29556f1105d35c983d9dde16ede0daf28b4fa1cebaf7d2dab81a090dca0a82"
GH = "291d721b47750351f20119bf575158c87a583d1629ee77ac76e2f105611a01d0"
N = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
COLS = ("year", "WWE_positive_SMB", "WWE_negative_SMB", "WDE_total_SMB", "Total_SMB")

def slope(x, y):
    xm, ym = fsum(x)/len(x), fsum(y)/len(y)
    return fsum((a-xm)*(b-ym) for a,b in zip(x,y))/fsum((a-xm)**2 for a in x)

def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: python3 replay.py main_data.zip MB_SMB_D_BMB.csv")
    z, g = map(Path, sys.argv[1:])
    assert sha256(z.read_bytes()).hexdigest() == ZH, "Main-data input hash mismatch"
    assert sha256(g.read_bytes()).hexdigest() == GH, "GEUS input hash mismatch"
    with ZipFile(z) as outer:
        with ZipFile(BytesIO(outer.read("main_data/4_SMB_extreme_events_results(1).xlsx"))) as workbook:
            ss = ET.fromstring(workbook.read("xl/sharedStrings.xml"))
            strings = ["".join(k.text or "" for k in si.iter(N+"t")) for si in ss]
            xml = ET.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    parsed=[]
    for row in xml.find(N+"sheetData"):
        result={}
        for cell in row:
            col=cell.attrib["r"].rstrip("0123456789")
            v=cell.find(N+"v")
            if col in "ABCDE" and v is not None:
                result[col] = strings[int(v.text)] if cell.attrib.get("t")=="s" else v.text
        parsed.append(tuple(result[c] for c in "ABCDE"))
    assert parsed[0] == COLS
    yr, wp, wn, dry, smb = zip(*(tuple(map(float,r)) for r in parsed[1:]))
    assert list(yr) == list(range(1979,2024))
    removed = [a+b+c for a,b,c in zip(wp,wn,dry)]
    s0=slope(yr,smb)
    s1=slope(yr,[b-a for a,b in zip(removed,smb)])
    share=100*slope(yr,removed)/s0
    assert all(isclose(a,b,abs_tol=1e-8) for a,b in zip((s0,s1,share),(-5.9362017507,-2.4344825638,58.9892212886)))
    print(f"Author workbook {int(yr[0])}–{int(yr[-1])} ({len(yr)} summers): {s0:.6f}, {s1:.6f} Gt/yr; share {share:.4f}%")
    fields=("SMB_MAR","SMB_RACMO","SMB_HIRHAM")
    series={k:{a:[] for a in range(1986,2025)} for k in fields}
    with g.open(newline="") as f:
        for row in csv.DictReader(f):
            y,m,_=map(int,row["time"].split("-"))
            if 1986<=y<=2024 and 6<=m<=8:
                for k in fields:
                    series[k][y].append(float(row[k]))
    for k,expect in zip(fields,[( -4.6515689909,-3.9879865518),(-4.3077589293,-3.6658611721),(-2.2725168738,-1.8631200998)]):
        y=list(series[k])
        assert all(len(v)==92 for v in series[k].values())
        t=[fsum(series[k][a]) for a in y]
        a,b=slope(y[:-1],t[:-1]),slope(y,t)
        assert all(isclose(u,v,abs_tol=1e-8) for u,v in zip((a,b),expect))
        print(f"{k}: {a:.4f} to {b:.4f} Gt/yr ({100*(1-b/a):.2f}% smaller decline)")

if __name__=="__main__":
    main()
