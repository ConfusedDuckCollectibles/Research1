"""Verify the Figure 13 samples against Jarvis et al., Zenodo v3 (19889980)."""
import bisect
import hashlib
import io
import sys
import zipfile
from pathlib import Path
import numpy as np
from astropy.io import fits

p = Path(sys.argv[1])
assert hashlib.md5(p.read_bytes()).hexdigest() == "29a2e81ba5423f56e5869b5661e9cb5a"
with zipfile.ZipFile(p) as source:
    def read(name):
        path = f"Jarvis_GD1_DESI_DR2_Zenodo/{name}.fits"
        with fits.open(io.BytesIO(source.read(path))) as hdus:
            return hdus[1].data.copy()
    left = read("Figure13_muphi1_stars")
    right = read("Figure13_muphi2_stars")
    track = read("Figure13_tracks")
    table = read("Table7")

def summarize(other, sample, track_component):
    ours = set(zip(sample["phi1"], sample["phi2"]))
    theirs = set(zip(other["phi1"], other["phi2"]))
    assert len(ours) == len(sample) and len(theirs) == len(other)
    share = np.array([(a, b) in theirs for a, b in zip(sample["phi1"], sample["phi2"])])
    dx = sample[track_component] - np.interp(sample["phi1"], track["phi1"], track[track_component])
    assert np.array_equal(share, abs(dx) <= 2)
    print(track_component, len(sample), int(sum(share)), int(sum(~share)),
          abs(dx[share]).max(), abs(dx[~share]).min(), sum(dx < -2), sum(dx > 2))
    return dx

d1 = summarize(right, left, "pm1")
d2 = summarize(left, right, "pm2")
box = ((-50 < left["phi1"]) & (left["phi1"] < 0) &
       (-10 < left["pm1"]) & (left["pm1"] < -7))
print("Paper's approximate longitude/PM1 rectangle:", sum(box), "of which below -2:", sum(box & (d1 < -2)))
assert (sum(box), sum(box & (d1 < -2))) == (154, 24)

# Independent join: sort by longitude and walk forward in both lists;
# replay track interpolation manually using binary search.
def rows(f):
    return sorted((float(p), float(q), i) for i,(p,q) in enumerate(zip(f["phi1"],f["phi2"])))
a,b = rows(left),rows(right)
i=j=0
L,R=set(),set()
while i<len(a) and j<len(b):
    if a[i][:2]<b[j][:2]:
        i+=1
    elif a[i][:2]>b[j][:2]:
        j+=1
    else:
        L.add(a[i][2]); R.add(b[j][2]); i+=1; j+=1
assert len(L)==len(R)==609
z = list(track["phi1"])
for dat,k,matched in [(left,"pm1",L),(right,"pm2",R)]:
    for i,(xx,mu) in enumerate(zip(dat["phi1"],dat[k])):
        j=bisect.bisect_right(z,xx)
        if j==0: y=track[k][0]
        elif j==len(z): y=track[k][-1]
        else:
            y=track[k][j-1]+(track[k][j]-track[k][j-1])*((xx-z[j-1])/(z[j]-z[j-1]))
        assert (abs(mu-y)<=2)==(i in matched)

# A column called phi2 in the figure tables is the spatial residual,
# not the absolute sky latitude. Confirm on exact common longitudes.
t = {float(phi): (float(delta), float(phi2)) for phi,delta,phi2 in
     zip(table["phi1"],table["DELTA_PHI2"],table["phi2"])}
for f in [left,right]:
    joined=[(float(q),*t[float(s)]) for s,q in zip(f["phi1"],f["phi2"]) if float(s) in t]
    assert len(joined)==588 and all(a==b and a!=c for a,b,c in joined)
print("588 table matches confirm the panel latitude is DELTA_PHI2.")
