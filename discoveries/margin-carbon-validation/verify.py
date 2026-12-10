"""Replay an independent sensitivity test using only publisher source data."""
import argparse
from fractions import Fraction
from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET
from zipfile import ZipFile
import numpy as np
from openpyxl import load_workbook
from scipy.spatial import cKDTree
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import f1_score
from sklearn.model_selection import GroupKFold
from sklearn.neighbors import BallTree

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("workbook", type=Path)
args = parser.parse_args()
path = args.workbook
expected = "249879ccf0d0464a5d6a795081f79931672cc01c9703c593afbcb447f23444fd"
assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, "Use the archived DOI version; see README."

# Independent Excel row count via OOXML and openpyxl.
with ZipFile(path) as z:
    root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
raw, use = 0, 0
for row in root.findall(".//a:row", ns):
    idx = int(row.attrib["r"])
    if idx < 4:
        continue
    def value(col):
        return row.find(f"a:c[@r='{col}{idx}']/a:v", ns)
    if value("C") is not None and value("D") is not None:
        raw += 1
        use += int(value("J") is not None)

b = load_workbook(path, read_only=True, data_only=True)
types = (int, float)
rows = [r for r in b["Fig2"].iter_rows(min_row=4, values_only=True)
        if isinstance(r[2], types) and isinstance(r[3], types)]
classified = [r for r in rows if isinstance(r[9], types)]
assert (len(rows), len(classified)) == (raw, use) == (13634, 13096)
print(f"129 / {raw} = {float(Fraction(12900,raw)):.6f}%; "
      f"129 / {use} = {float(Fraction(12900,use)):.6f}%", flush=True)

source = [r for r in b["Fig4"].iter_rows(min_row=4, values_only=True)
          if r[4] in ("OC-rich", "OC-neutral", "OC-poor")]
assert sorted((r[0], r[1], round(r[2],9), round(r[3],9), r[10]) for r in classified) == sorted(
    (r[0], r[1], round(r[2],9), round(r[3],9), r[4]) for r in source)
ll = np.asarray([r[2:4] for r in source], float)
lat, lon = np.radians(ll).T
rad = np.c_[lat, lon]
x = np.c_[np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]
R = 6371.
# Great-circle versus archived projected distance for a real non-seam pair.
i,j=(next(k for k,r in enumerate(source) if r[0]==key) for key in (11083,11084))
gc=2*R*np.arcsin(np.linalg.norm(x[i]-x[j])/2)
pr=R*np.hypot(lat[i]-lat[j], (lon[i]-lon[j])/2)
assert gc<140 and pr>407
print(f"Example pair: {gc:.3f} km great-circle, {pr:.3f} km projected", flush=True)
f = np.array([[float(v) if isinstance(v, types) else np.nan for v in r[5:11]] for r in source])
y = np.array([{"OC-rich":1,"OC-neutral":0,"OC-poor":-1}[r[4]] for r in source])
labels = np.array([-1, 0, 1])

def gap(train, test, minimum):
    if not minimum:
        return train
    a, _ = cKDTree(x[test]).query(x[train])
    aa, _ = BallTree(rad[test], metric="haversine").query(rad[train])
    aa = aa[:,0]
    assert np.max(np.abs(a-2*np.sin(aa/2))) < 1e-12
    keep = a >= 2*np.sin(minimum/(2*R))
    assert np.array_equal(keep, R*aa >= minimum)
    return train[keep]

def weighted_f1(p):
    conf = np.array([[np.count_nonzero((y == a) & (p == b)) for b in labels] for a in labels])
    support = conf.sum(1)
    f1 = 2*np.diag(conf)/(support+conf.sum(0))
    score = np.dot(f1, support)/len(y)
    assert abs(score - f1_score(y,p,average="weighted")) < 1e-12
    return score

for offset in (0., 200.):
    bands = np.floor((R*np.c_[lon/2, lat]+offset)/400).astype(int)
    _, groups = np.unique(bands, axis=0, return_inverse=True)
    folds = list(GroupKFold(6).split(x,y,groups))
    for distance in (0, 200, 400):
        predictions = np.full((3,len(y)),99)
        for train,test in folds:
            assert not set(groups[train]) & set(groups[test])
            train = gap(train,test,distance)
            assert len(train) > 0
            tree = cKDTree(x[train]); _, nearest = tree.query(x[test])
            predictions[0,test] = y[train][nearest]
            for j,F in enumerate((x,f),1):
                z = F.copy()
                med = np.nanmedian(z[train],axis=0)
                ii,jj = np.where(~np.isfinite(z)); z[ii,jj] = med[jj]
                model = RandomForestClassifier(n_estimators=48, min_samples_leaf=5,
                    max_features=.8, random_state=77442, n_jobs=4)
                predictions[j,test] = model.fit(z[train],y[train]).predict(z[test])
        assert (predictions != 99).all()
        print(f"{offset:3.0f} {distance:3d} " + " ".join(f"{weighted_f1(p):.4f}" for p in predictions), flush=True)
