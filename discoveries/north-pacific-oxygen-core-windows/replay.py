#!/usr/bin/env python3
"""Recompute the two eastern North Pacific oxygen series and window contrasts."""
import argparse
import bisect
import math
import posixpath
import statistics
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

CORE = ("MD02-2508", "MD02-2519")
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
EARLY = (8.2, 11.7)
GLACIAL = (19.0, 23.0)
BROAD = (19.0, 26.5)

def core_rows(p, core):
    """Read cached Excel columns, without loading or executing workbook code."""
    with ZipFile(p) as z:
        refs = {s.get("Id"): s.get("Target")
                for s in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        w = ET.fromstring(z.read("xl/workbook.xml"))
        target, = [refs[s.attrib[RID]] for s in w.findall(".//m:sheet", NS)
                   if s.get("name") == core]
        target = target.lstrip("/") if target.startswith("/") else posixpath.join("xl", target)
        sheet = ET.fromstring(z.read(target))
        for row in sheet.findall(".//m:row", NS):
            vals = {}
            for c in row:
                cell = c.get("r", "")
                key = cell.rstrip("0123456789")
                v = c.find("m:v", NS)
                if v is not None and c.get("t", "n") == "n":
                    vals[key] = float(v.text)
            if all(k in vals for k in "ABCDEHK"):
                yield tuple(vals[k] for k in "ABCDEHK")

def load_core(p, core):
    by_age = {}
    max_error = 0.0
    for a,b,c,d,e,report,t in core_rows(p,core):
        f = 100-a-b-c-d-e
        rebuilt = .3441*math.exp(-.01479*(2*a+b-d-2*e-1.5*f))
        max_error = max(max_error, abs(rebuilt-report))
        by_age.setdefault(t/1000, []).append(report)
    assert max_error < 1e-11
    return sorted((age,statistics.mean(os)) for age,os in by_age.items()), max_error

class Linear:
    def __init__(self, points):
        self.t,self.o = list(zip(*points))
        self.area = [0.0]
        for a,b,x,y in zip(self.t,self.t[1:],self.o,self.o[1:]):
            self.area.append(self.area[-1]+(x+y)*(b-a)/2)
    def value_area(self, x):
        assert self.t[0] <= x <= self.t[-1]
        i = min(bisect.bisect_right(self.t,x)-1,len(self.t)-2)
        u,v = self.t[i:i+2]
        a,b = self.o[i:i+2]
        y = a+(b-a)*(x-u)/(v-u)
        return y,self.area[i]+(x-u)*(a+y)/2
    def mean(self,a,b):
        return (self.value_area(b)[1]-self.value_area(a)[1])/(b-a)
    def deriv(self,a,b):
        return (self.value_area(b)[0]-self.value_area(a)[0])/(b-a)
    def extrema(self, terms, radius):
        """Find exact candidate extrema up to floating point for shifted windows."""
        breaks = {-radius,radius}
        for a,b,s in terms:
            breaks.update(t-x for t in self.t for x in (a,b) if -radius<t-x<radius)
        cuts = sorted(breaks)
        evals = list(cuts)
        def deriv(h):
            return sum(s*self.deriv(a+h,b+h) for a,b,s in terms)
        for a,b in zip(cuts,cuts[1:]):
            u,v = deriv(a),deriv(b)
            if u*v<0:
                evals.append(a+(b-a)*(-u)/(v-u))
        vals = [sum(s*self.mean(a+t,b+t) for a,b,s in terms) for t in evals]
        return min(vals),max(vals)

def f(x):
    return f"{x:.6f}"

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("workbook",type=Path)
    args=ap.parse_args()
    for core in CORE:
        pts,err=load_core(args.workbook,core)
        z=Linear(pts)
        print(core,len(pts),"sample ages; cached oxygen formula replays to <1e-11")
        for lab,w in (("19–23 ka",GLACIAL),("19–26.5 ka",BROAD),
                      ("early Holocene",EARLY),("15.5–17.5 ka", (15.5,17.5))):
            values=[o for t,o in pts if w[0]<=t<=w[1]]
            print(" ",lab,"n",len(values),"sample mean",f(statistics.mean(values)),
                  "max",f(max(values)),"time mean",f(z.mean(*w)))
        for w in (GLACIAL,BROAD):
            d=z.mean(*w)-z.mean(*EARLY)
            a,b=z.extrema([(*w,1)],1)
            c,e=z.extrema([(*EARLY,1)],1)
            g,h=z.extrema([(*w,1),(*EARLY,-1)],1)
            print(" ",w,"glacial minus early:",f(d),
                  "independent shifts +/-1 ka:",f(a-e),f(b-c),
                  "common shift:",f(g),f(h))
        if core.endswith("2508"):
            assert z.mean(*GLACIAL)>z.mean(*EARLY)
        else:
            assert z.mean(*GLACIAL)<z.mean(*EARLY)
        print()

if __name__=="__main__":
    main()
