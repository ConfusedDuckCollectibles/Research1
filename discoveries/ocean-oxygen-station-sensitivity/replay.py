#!/usr/bin/env python3
"""Replay signed trend-component/station tests using only the standard library.

Run: python verify.py LOCAL_DATA_DIRECTORY
For retrieval metadata and scope see README. This script does not download data.
"""
import csv
from decimal import Decimal, getcontext
from itertools import product
from pathlib import Path
from statistics import mean
import sys
getcontext().prec = 38
D = Decimal
xO2, beta = D(".209436"), D("1.05")
M = D("1.7727e20") * xO2 * D("12.01") / D("1e21")
TMOL_TO_PGC = D(".01201")
directory = Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
NOR, SOU = ("ALT", "LJO", "MLO"), ("CGO", "SPO")
W = {"ALT": D(".25"), "LJO": D(".25"), "CGO": D(".5")}
MONTH_MODES = {"seasonally adjusted, filled": (9, 12),
               "seasonally adjusted, fit": (7, 12),
               "seasonally adjusted, measured only": (5, 4)}

def trend(years, values):
    x = [y - mean(map(D, years)) for y in years]
    return sum(D(10)*a*b for a,b in zip(x,values,strict=True))/sum(a*a for a in x)

def load_terms():
    with open(directory / "global_terms.csv", newline="") as fh:
        return {int(r["start.yr"]): {k: D(v) for k,v in r.items()} for r in csv.DictReader(fh)}

def read_station(code, gas, col):
    with open(directory / f"{code.lower()}.{gas}.csv", newline="") as fh:
        return {(int(r[0]), int(r[1])): D(r[col])
                for r in csv.reader(fh) if len(r)>col and r[0].strip().isdigit()}

def energy(code, col, nmin):
    o2, co2 = (read_station(code,gas,col) for gas in ["o2", "co2"])
    yr = {}
    for (y,m) in sorted(o2.keys() & co2.keys()):
        if o2[y,m].is_finite() and co2[y,m].is_finite():
            yr.setdefault(y+int(m>=7), []).append(o2[y,m]+beta/xO2*(co2[y,m]-350))
    return {y: mean(vals) for y,vals in yr.items() if len(vals)>=nmin}

def main():
    table = load_terms()
    assert list(table)==list(range(1990,2015))
    assert all(r["end.yr"] == y+9 for y,r in table.items())
    for r in table.values():
        assert r["a.lnd"]==beta
        assert abs(r["land2"]+r["ocean2"]+r["DCO2"]-r["fossil"])<=D(".01")
    def coeff(y, var):
        r=table[y]
        return {"ocean": r["ocean2"], "land": r["land2"],
                "total": r["fossil"]-r["DCO2"],
                "fossil": r["fossil"]*(1-r["a.foss"]/beta),
                "outgassing": r["z.eff"]*TMOL_TO_PGC/beta,
                "metals": r["z.met"]*TMOL_TO_PGC/beta}[var]

    def components(years):
        return {v:trend(years,[coeff(y,v) for y in years])
                for v in ("ocean","land","total","fossil","outgassing","metals")}

    t = components(list(table))
    print("25-window published ocean, land:", f"{t['ocean']:.6f}",f"{t['land']:.6f}")
    print("Ocean trend with no outgassing trend / neither outgassing nor metals trend:",
          f"{t['ocean']-t['outgassing']:.6f}",
          f"{t['ocean']-t['outgassing']-t['metals']:.6f}")
    print("Slope contributions fossil/outgassing/metals/oxygen residual:",
          *(f"{t[v]:.6f}" for v in ("fossil","outgassing","metals")),
          f"{t['ocean']-t['fossil']-t['outgassing']-t['metals']:.6f}")
    assert round(t["ocean"],6)==D(".626692")
    assert round(t["ocean"]-t["outgassing"],6)==D(".530488")

    ys=list(range(1993,2015))
    t=components(ys)
    ybar=mean(map(D,ys))
    x=[D(y)-ybar for y in ys]
    # If each archive number is rounded to nearest 0.01, O-(F-DCO2)/2
    # has at most 0.01 PgC/yr total row rounding uncertainty by triangle inequality.
    roundtol=D(".01")*sum(map(abs,x))*10/sum(a*a for a in x)
    print("22-window published ocean, budget total, tie threshold, rounding-only bound:",
          *(f"{z:.6f}" for z in [t["ocean"],t["total"],t["total"]/2,roundtol]))
    for lab,(col,minmonths) in MONTH_MODES.items():
        singles={}
        for c in (*NOR,*SOU):
            a=energy(c,col,minmonths)
            ato=trend(ys,[-(M/beta)*(a[y+10]-a[y])/10 for y in ys])
            singles[c]=ato+t["fossil"]+t["outgassing"]+t["metals"]
        ref=sum(W[s]*singles[s] for s in W)
        cand=sorted(((singles[n]+singles[s])/2,n,s) for n,s in product(NOR,SOU))
        low,high=cand[0],cand[-1]
        pa,pb=(z[0]+t["ocean"]-ref for z in (low,high))
        lmin=pa-t["outgassing"]
        print(lab)
        print("  three-station reference and pair range:",
              f"{ref:.6f}", f"{low[0]:.6f}", f"{high[0]:.6f}", low[1:], high[1:])
        print("  archive-anchored pairs, low-pair land, low-pair ocean with outgassing trend held flat:",
              f"{pa:.6f}", f"{pb:.6f}", f"{t['total']-pa:.6f}", f"{lmin:.6f}")
        assert low[1:]==("LJO","SPO") and high[1:]==("MLO","CGO")
        assert lmin>0 and lmin<t["total"]/2 and pa>t["total"]/2
        assert pa-t["total"]/2 < roundtol

if __name__=="__main__":
    main()
