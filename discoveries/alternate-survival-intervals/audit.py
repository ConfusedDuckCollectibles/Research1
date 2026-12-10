#!/usr/bin/env python3
"""Replay the ALTERNATE abstract's aggregate-only interval audit."""
from decimal import Decimal as D, getcontext
from html.parser import HTMLParser
from pathlib import Path
from statistics import NormalDist
import re
import sys

getcontext().prec = 45
class Tables(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tables, self.active = [], False
        self.cell = None
    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.tables.append([])
            self.active = True
        elif self.active and tag == "tr":
            self.tables[-1].append([])
        elif self.active and tag in ("td", "th"):
            self.cell = []
    def handle_data(self, text):
        if self.cell is not None:
            self.cell.append(text)
    def handle_endtag(self, tag):
        if self.active and self.cell is not None and self.tables[-1] and tag in ("td", "th"):
            self.tables[-1][-1].append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif tag == "table":
            self.active = False

pages = Tables()
pages.feed(Path(sys.argv[1]).read_text())
pattern = re.compile(r"([0-9.]+)%\s*\(([0-9.]+)\s*[-–−]\s*([0-9.]+)\)\s*n\s*=\s*(\d+)")
tables = [[tuple(D(s) for s in m.groups()) for row in t for c in row
           if (m:=pattern.search(c))] for t in pages.tables]
matches = [t for t in tables if (D("93.1"),D("87.9"),D("98.6"),D(96)) in t]
assert len(matches) == 1 and len(matches[0]) == 9
assert [int(s[3]) for s in matches[0]] == [96,98,89,130,110,156,116,92,66]

h = D(".05")
def center(method, l, u):
    l, u = l/100, u/100
    if method == "plain": return (l+u)*50
    if method == "log": return (l*u).sqrt()*100
    return (-(l.ln()*u.ln()).sqrt()).exp()*100

tested = 0
for row,(p,l,u,n) in enumerate(matches[0]):
    label = ("0","1–3","4–9")[row//3] + " " + ("ANA","FULV","ANA+FULV")[row%3]
    if u == 100:
        print(label, "excluded: upper bound may be clipped at 100%")
        continue
    methods = []
    for method in ("plain","log","log-log"):
        low, high = center(method,l-h,u-h), center(method,l+h,u+h)
        if low <= p+h and high >= p-h:
            methods.append(method)
    # Independent exact log-box test in integer/deci-percentage arithmetic.
    assert ("log" in methods) == ((l-h)*(u-h) <= (p+h)**2 and (l+h)*(u+h) >= (p-h)**2)
    assert methods == ["log"]
    print(label, f"estimate {p}%, CI {l}–{u}%, compatible: {', '.join(methods)}")
    tested += 1
assert tested == 7

z = D(str(NormalDist().inv_cdf(.95)))
def best_loglog(p,n):
    g=((1/p-1)/D(n)).sqrt()
    return (p.ln()*(z*g/(-p.ln())).exp()).exp()

# Best-case lower endpoint increases with p over [.9295,.9305].
# Bound it independently by separating the two decreasing positive factors.
a,b = D(".9295"),D(".9305")
abslog_min, abslog_max = -b.ln(),-a.ln()
g_min = ((1/b-1)/D(93)).sqrt()
strict_upper = (-abslog_min*(z*g_min/abslog_max).exp()).exp()
assert strict_upper < D(".8845")
print(f"Primary: upper bound over rounded range, using separated factors: {strict_upper*100:.4f}%")
print(f"Primary: best log-log lower limit at p=93.0%, n=93: {best_loglog(D('.93'),93)*100:.4f}%")
print(f"At p=93.0%, n=150: {best_loglog(D('.93'),150)*100:.4f}%")
