"""Replay the observer audit from the embedded figure in the arXiv article PDF."""
import json
import sys
import fitz
import numpy as np

pdf = fitz.open(sys.argv[1] if len(sys.argv) > 1 else "paper.pdf")
d = pdf[5].get_drawings(extended=True)
black = (0., 0., 0.)
ticks = sorted({q["rect"].y0 for q in d
                if q["type"] in ("s", "fs") and q["color"] == black
                and 63 < q["rect"].x0 < 64.5 and 65 < q["rect"].x1 < 66.5
                and q["rect"].height < .001}, reverse=True)
assert len(ticks) == 7
y0, step = ticks[0], np.mean(-np.diff(ticks))
assert np.ptp(-np.diff(ticks)) < .0002
vel = lambda yy: (y0-yy)*100/step
caps, centers = {}, {}
for q in d:
    if q["type"] not in ("f", "s", "fs"): continue
    r = q["rect"]
    if q["type"] not in ("f", "s", "fs") or not 65 < r.x0 < 210 or r.width >= 4 or r.height >= .001:
        continue
    x = round((r.x0+r.x1)/2, 3)
    if q["fill"] == (.5019607543945312, 0., .5019607543945312):
        caps.setdefault(x, []).append(r.y0)
    if q["color"] == (1., 1., 1.):
        centers[x] = r.y0
assert len(caps) == 9 and all(len(v)==2 for v in caps.values())
xs = sorted(caps)
y = np.array([vel(centers[x]) for x in xs])
s = np.array([abs(vel(caps[x][0])-vel(caps[x][1]))/6 for x in xs])
profiles, alpha = [], []
for q in d:
    if q["type"]!="s" or q["seqno"]>=1164 or len(q["items"])!=13 or not .9<q["width"]<.95:
        continue
    assert all(t[0]=="l" for t in q["items"])
    pts = {round(t[-1].x,3):t[-1].y for t in q["items"]}
    # Match by position rather than by path order; source PDF curves can be clipped.
    for x in xs:
        assert min(abs(z-x) for z in pts) < .003
    profiles.append([vel(pts[min(pts,key=lambda z:abs(z-x))]) for x in xs])
    alpha.append(q["stroke_opacity"])
X = np.array(profiles)
alpha = np.array(alpha)
assert X.shape==(1000,9)
chi = np.sum(((X-y)/s)**2,axis=1)
assert np.max(abs(10*1.4**(-chi/2)-alpha)) < 6e-6
order = np.argsort(chi)
w = np.exp(-(chi-chi.min())/2)
w /= w.sum()
r = dict(n=len(w),best_chi2=float(chi.min()),ess=float(1/(w@w)),
         top2_weight=float(w[order[:2]].sum()),top3_weight=float(w[order[:3]].sum()),
         top10_weight=float(w[order[:10]].sum()))
print(json.dumps(r,indent=2))
