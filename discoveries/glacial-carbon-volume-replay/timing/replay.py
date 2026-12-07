from pathlib import Path
from statistics import mean
from fractions import Fraction as F
from itertools import product
from urllib.request import urlopen
from urllib.parse import quote
import csv, argparse, hashlib

SITES = {
    "U1542": ("Site U1542", "55d566ff93faeb552b1cee368e2d9502"),
    "U1544": ("Site U1544", "d5fb123640f9b4de91718041b092e328"),
    "MR16-09_PC03": ("MR16-09_PC03", "87ed5d43ad428f2db495a4a7165bf935"),
    "U1539": ("Site U1539", "3353b3eadc25be6faf13572377f78975"),
}
STAGES = {"5e to 5d-b": (86, 115, 132), "5a to 4": (59, 73, 86), "3 to 2": (16, 37, 59)}

def get(site, folder, download):
    key, checksum = SITES[site]
    path = folder / (site + ".csv")
    if not path.exists() and download:
        uri = "https://zenodo.org/records/21904703/files/" + quote("Sediment Core Data for " + key + ".csv") + "?download=1"
        with urlopen(uri, timeout=30) as resp:
            path.write_bytes(resp.read())
    assert hashlib.md5(path.read_bytes()).hexdigest() == checksum
    with path.open(encoding="utf-8-sig", newline="") as fd:
        next(fd)
        return [(F(r["Age (ka)"].strip()), F(r["[CO32-] (µmol kg-1)"].strip()))
                for r in csv.DictReader(fd)
                if r["Age (ka)"].strip() and r["[CO32-] (µmol kg-1)"].strip()]

def contrast_site(series, bounds, shift):
    a,b,c = bounds
    older = [v for t,v in series if b <= t+shift < c]
    newer = [v for t,v in series if a <= t+shift < b]
    if not older or not newer:
        return None
    return mean(newer)-mean(older)

def bounds_for_site(series, bounds, shift_limit):
    S = {-shift_limit, shift_limit}
    S.update(k-t for t,_ in series for k in bounds if -shift_limit < k-t < shift_limit)
    S = sorted(S)
    S += [(a+b)/2 for a,b in zip(S,S[1:])]
    vals = [(d,s) for s in S if (d:=contrast_site(series,bounds,s)) is not None]
    return min(vals),max(vals)

def profile(data, bounds, limit):
    mins,maxs = zip(*(bounds_for_site(d,bounds,limit) for d in data))
    lo=(mins[2][0]+mins[3][0]-maxs[0][0]-maxs[1][0])/2
    hi=(maxs[2][0]+maxs[3][0]-mins[0][0]-mins[1][0])/2
    return lo,hi,mins,maxs

def main():
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path,nargs="?",default=Path("."))
    p.add_argument("--download",action="store_true")
    args=p.parse_args()
    data = [get(s,args.folder,args.download) for s in SITES]
    for lab,knots in STAGES.items():
        knots=tuple(map(F,knots))
        print(lab)
        print(" changes", [round(float(contrast_site(d,knots,0)),3) for d in data])
        for lim in (0,1,4,5):
            lo,hi,mins,maxs=profile(data,knots,F(lim))
            print(f" shift {lim}: {float(lo):.3f} .. {float(hi):.3f}")
            if lim==5:
                print(" site ranges",[[round(float(a[0]),3),round(float(b[0]),3)] for a,b in zip(mins,maxs)])
                shifts=[m[1] for m in maxs[:2]]+[m[1] for m in mins[2:]]
                print(" min witness offsets",list(map(float,shifts)))
        alternatives = [profile(data,tuple(k+i for k,i in zip(knots,delta)),F(5))[:2]
                        for delta in product((F(-1,2),F(0),F(1,2)),repeat=3)]
        print(f" 27 endpoint variants: {float(min(a for a,b in alternatives)):.3f} .. {float(max(b for a,b in alternatives)):.3f}")

if __name__=="__main__":
    main()
