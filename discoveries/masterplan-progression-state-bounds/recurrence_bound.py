"""Independent aggregate replay for MASTERPLAN's 12-month locoregional endpoint.

Run with Python 3 and PyMuPDF. Pass a local publisher appendix PDF as an
optional argument; otherwise it is downloaded and checked by SHA-256.
No individual trajectories are inferred.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from sys import argv
from urllib.request import urlopen
import fitz

SOURCE = "https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-mmc1.pdf"
DIGEST = "dc1a7b603543e091bc0c0207a8c3a727e0c0fc4605b79f6bd27da10705f42e84"
raw = Path(argv[1]).read_bytes() if len(argv) > 1 else urlopen(SOURCE, timeout=45).read()
assert sha256(raw).hexdigest() == DIGEST
pdf = fitz.open(stream=raw, filetype="pdf")

# Appendix figures 1.1A and 1.2A: (N, at risk, censored to tick, CIF).
# CIF values are in thousandths (Appendix Table 4.1).
sub = {
    "potentially operable": [2, (31, 14, 4, 197), (17, 4, 0, 529)],
    "inoperable": [5, (18, 7, 5, 207), (8, 0, 1, 500)],
}

def eligible(n, censored, cif):
    """A-J weight per event lies in [1/N, 1/(N-censored)].
    CIF is rounded to the nearest thousandth. Strict edge handling isn't
    needed for these inputs (none of the tested fractions hits an edge).
    """
    lo, hi = Q(2 * cif - 1, 2000), Q(2 * cif + 1, 2000)
    return [k for k in range(n + 1) if Q(k, n) <= hi and Q(k, n-censored) >= lo]

def jumps(page):
    """Count selected endpoint jumps independently from PDF vector paths."""
    colors = [(0.635, 0.227, 0.180), (0.267, 0.337, 0.580)]  # SBRT, control
    counts = []
    for rgb in colors:
        path, = [p for p in page.get_drawings()
                 if p["color"] and max(abs(a-b) for a,b in zip(p["color"],rgb)) < .002
                 and p["rect"].width > 200]
        x0, x24 = path["rect"].x0, path["rect"].x1
        # A single endpoint step must exceed 1/N; detect vertical strokes,
        # then compare their heights to the (unrounded) all-patient unit.
        steps = [p.y-q.y for typ,p,q in path["items"] if typ == "l"
                 and abs(p.x-q.x) < .01 and p.y-q.y > .5
                 and p.x < (x0+x24)/2]
        counts.append(steps)
    return counts

def row(n, risk, censored, k):
    return (n, risk, censored, k, n-risk-censored-k)

all_rows = []
for name, (page, sb, ct) in sub.items():
    sizes = jumps(pdf[page])
    rows = []
    for (n,r,c,f), steps in zip((sb,ct), sizes):
        k, = eligible(n,c,f)
        assert k == len(steps)
        # Axis height is 241.04 pt. A tied two-event jump could not be smaller
        # than 2/N; check each matched jump is below that threshold.
        assert max(steps)/241.04 < Q(2,n) - Q(1,1000)
        rows.append(row(n,r,c,k))
    print(name, rows)
    all_rows.append(rows)

pooled = [tuple(map(sum,zip(*(r[i] for r in all_rows)))) for i in (0,1)]
assert pooled == [(49,21,9,9,10),(25,4,1,13,7)]
print("pooled appendix (N, at risk, censored, local first, competing first)", pooled)

# The publisher's main Figure 2 reports 8 and 1 censors at month 12.
# Control risk label 31 exceeds N=25; flanking valid risk counts are 6 and 3.
assert eligible(49,8,202) == [9]
assert eligible(25,1,520) == [13]
main_control_competing = [25-r-1-13 for r in range(3,7)]
assert all(Q(9,49)<Q(k,25) for k in main_control_competing)
print("main Figure 2 competing-first: 9/49 vs", min(main_control_competing),
      "to", max(main_control_competing), "/25, conditional on flanking risk counts")

truth = [Q(13+c,25)-Q(9+s,49) for c in range(2) for s in range(10)]
assert min(truth) == Q(13,25)-Q(18,49) > 0
print("control minus SBRT, all censor completions, pp:",
      *(round(float(b)*100,4) for b in (min(truth),max(truth))))

# Illustrative, maximally adverse completion for *any* local recurrence
# after a competing event. Death does not actually permit later recurrence;
# keeping every competing event eligible makes this bound conservative.
kmin = min(k for k in range(20) if Q(9+k,49)>=Q(13,25))
assert kmin == 17
print("minimum extra SBRT local events needed to overturn the crude gap:",kmin,
      "out of 19 censored or competing-first slots (assuming none added to control)")
