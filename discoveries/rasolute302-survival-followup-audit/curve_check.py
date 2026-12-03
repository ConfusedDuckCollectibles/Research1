"""Trace public overall-survival curves and cross-check aggregate event counts."""
import fitz
from math import ceil, floor

doc = fitz.open("eu.pdf")
p = doc[11]
top, zero = 110.56219482421875, 246.67138671875
x0, month_width = 166.33486938476562, 17.451012
risks = [
    [248,240,237,228,215,207,193,181,164,149,129,100,76,49,32,16,11,5,4,0],
    [252,236,219,197,172,147,133,112,95,80,69,52,35,25,15,10,5,4,0],
]
expected = [{3:20,6:55,9:84,10:98,11:106,12:112},{3:47,6:109,9:149,10:157,11:166,12:169}]
colors = [d for d in p.get_drawings() if len(d["items"])>100 and d["rect"].y0<120]
s12 = []
for i, (curve, risk) in enumerate(zip(colors, risks, strict=True)):
    drops = [((b.x-x0)/month_width, (zero-a.y)/(zero-top), (zero-b.y)/(zero-top))
             for kind, a, b in curve["items"]
             if kind=="l" and abs(b.x-a.x)<.00015 and b.y-a.y>.0008]
    levels = {m: next(s for t, _, s in reversed(drops) if t<m) for m in (3,6,9,10,11,12)}
    s12.append(levels[12])
    # Each state carries only risk-set size and cumulative event count. Solve for
    # integer drops d at a risk set r such that (S_before-S_after) = d/r*S_before.
    # The displayed count at risk bounds r on both sides of each monthly landmark.
    # This does not reconstruct or export participant-level observations.
    for tol in (5e-6, 1e-5, 3e-5, 1e-4):
        states = {(risk[0],0)}
        events = {}
        last_month = 0
        for t, before, after in drops:
            month = floor(t)
            if month != last_month:
                for m in range(last_month+1, month+1):
                    events[m] = {e for r,e in states if r>=risk[m]}
                states = {(r,e) for r,e in states if r>=risk[month]}
            nxt = set()
            for r0,e in states:
                for r in range(risk[month+1]+1, min(r0,risk[month])+1):
                    lo = ceil((before-after-tol)*r/before)
                    hi = floor((before-after+tol)*r/before)
                    for d in range(max(1,lo),min(r-risk[month+1],hi)+1):
                        nxt.add((r-d,e+d))
            assert nxt
            states, last_month = nxt, month
        observed_total = (124,169)[i]
        assert {e for _,e in states} == {observed_total}
        for m,e in expected[i].items():
            assert events.get(m,{observed_total}) == {e}
    print(("daraxonrasib","chemotherapy")[i], {m:round(100*v,5) for m,v in levels.items()})
print(f"Updated one-year gap: {100*(s12[0]-s12[1]):.5f} percentage points")
