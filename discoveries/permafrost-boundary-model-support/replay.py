"""Recheck Su et al. permafrost control variables from archived spreadsheet cells."""
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import floor
from pathlib import Path
from statistics import mean
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ARCHIVE_HASH = "181cfbea215621f0b68a58711c5b016d9b69dd63e35580605ff1a1006a26c837"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
MODELS = ("gfdl-esm4", "ipsl-cm6a-lr", "mpi-esm1-2-hr", "mri-esm2-0", "ukesm1-0-ll")

def table(xlsx):
    with ZipFile(BytesIO(xlsx)) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for s in ET.fromstring(z.read("xl/sharedStrings.xml")):
                shared.append("".join(t.text or "" for t in s.iter(NS + "t")))
        root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in root.iter(NS + "row"):
        cells = {}
        for c in row.findall(NS + "c"):
            name = "".join(j for j in c.attrib["r"] if j.isalpha())
            v = c.find(NS + "v")
            if c.get("t") == "inlineStr":
                cells[name] = "".join(t.text or "" for t in c.iter(NS + "t"))
            elif v is not None:
                cells[name] = shared[int(v.text)] if c.get("t")=="s" else float(v.text)
        if cells:
            rows.append(cells)
    col = {v:k for k,v in rows[0].items()}
    return {int(r[col["time"]]):r[col["data"]] for r in rows[1:]}

def percentile(values, q):
    z = sorted(values)
    at = (len(z)-1)*q
    i = floor(at)
    return z[i] if i==len(z)-1 else z[i]+(at-i)*(z[i+1]-z[i])

def mix(rows):
    return {y:mean(t[y] for t in rows) for y in rows[0]}

def trailing(z, w):
    return {y:mean(z[t] for t in range(y-w+1,y+1)) for y in range(min(z)+w-1,max(z)+1)}

def diag(row, q, warm):
    base = percentile([v for y,v in row.items() if 1850 <= y <= 1899], q)
    recent = mean(v for y,v in row.items() if 2000 <= y <= 2014)
    by_year = {y:(v>base if warm else v<base) for y,v in row.items() if y>=1900}
    first = next((y for y,flag in by_year.items() if flag), None)
    back = next((y for y,flag in reversed(list(by_year.items())) if not flag), min(by_year)-1)
    continuous = back+1 if back<max(by_year) else None
    return base, recent, recent-base, first, continuous

def main():
    fn = Path(sys.argv[1] if len(sys.argv)>1 else "cryo.zip")
    assert sha256(fn.read_bytes()).hexdigest()==ARCHIVE_HASH
    with ZipFile(fn) as z:
        for folder, var, q, warm in (("MAGT","MAGT",.95,True),("Area","Area",.05,False)):
            def get(model):
                suffix=f"/draw_data/permafrost/{folder}/Permafrost {var}_{model}.xlsx"
                if warm and model=="CESM2":
                    suffix="/draw_data/permafrost/MAGT/0Permafrost MAGT_CESM2.xlsx"
                n, = [s for s in z.namelist() if s.endswith(suffix)]
                return table(z.read(n))
            d={k:get(k) for k in MODELS}
            a = get("AME")
            check=mix(list(d.values()))
            assert max(abs(a[y]-check[y]) for y in a)<1e-11
            print(folder)
            for name,v in [*d.items(),("AME",a),("CESM2",get("CESM2"))]:
                print(name, "base %.6f recent %.6f gap %+.6f first %s continuous %s"%diag(v,q,warm))
            print("AME trailing-10", diag(trailing(a,10),q,warm))
            loo=[diag(mix([v for k,v in d.items() if k!=skip]),q,warm) for skip in MODELS]
            print("leave-one-model-out recent gaps", min(t[2] for t in loo),max(t[2] for t in loo))
            print("leave-one-model-out continuous departure years", sorted(set(t[4] for t in loo)))
            vote=Counter((diag(v,q,warm)[2]>0)==warm for v in d.values())
            print("paired models beyond their own envelope:",vote[True],"of",len(d))

if __name__ == "__main__":
    main()
