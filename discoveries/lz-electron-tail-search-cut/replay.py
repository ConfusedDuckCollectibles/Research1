"""Audit LZ HEPData coordinates and run the published and cut-matched counts.

Requires: numpy, scipy, pyyaml. Optional first and second arguments are local
copies of the two public archives. Both archives are read without extracting
any package to disk. No calibration model is newly fitted.
"""
import argparse
import hashlib
import io
import json
import math
import re
import tarfile
import types
import sys
import zipfile
import urllib.request

import numpy as np
import yaml
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.optimize import brentq
from scipy.special import gammainc

DATA = "https://www.hepdata.net/download/submission/ins3199115/1/yaml"
ARCHIVE = "https://zenodo.org/api/records/23318901/files/triparno/LZ_ER-v0.0.1.zip/content"
ZHASH = "338143710a30550bb71e257e92987fd7ebc6685217e410331f7e3097b33c8462"

def open_bytes(url, path):
    if path:
        with open(path, "rb") as f:
            return f.read()
    with urllib.request.urlopen(url, timeout=30) as f:
        return f.read()

def events(text):
    p = yaml.safe_load(text)
    dat = {b["header"]["name"]: [r["value"] for r in b["values"]]
           for b in p["independent_variables"] + p["dependent_variables"]}
    A = list(zip(dat["S1c [phd]"], dat["log(S2c [phd])"]))
    # The same values read independently from the archived file's simple YAML layout.
    i = text.index("independent_variables:")
    to_values = lambda s: list(map(float, re.findall(r"\{value: ([-+.Ee0-9]+)\}", s)))
    B = list(zip(to_values(text[i:]), to_values(text[:i])))
    assert A == B
    return np.array(A)

def direct(R, k, lo, hi):
    # Independent continuous generalized-normal CDF and quadrature. The
    # paper's gap.py instead creates the base CDF with a finite cumulative sum.
    z = np.linspace(-40, 40, 300001)
    r = abs(z)**k / k
    g = np.exp(-r)
    def density(a):
        ac = a*z
        c = .5 + .5*np.sign(ac)*gammainc(1/k,abs(ac)**k/k)
        f = c*g
        f /= trapezoid(f,z)
        mean = trapezoid(z*f,z)
        sigma = np.sqrt(trapezoid((z-mean)**2*f,z))
        sk = trapezoid((z-mean)**3*f,z)/sigma**3
        return f, mean, sigma, sk
    a = brentq(lambda a:density(a)[3]-R.SK,0.,60.)
    f, m, spread, _ = density(a)
    cdf = cumulative_trapezoid(f,z,initial=0.)
    E = np.linspace(45.,170.,20001)
    nq = E/R.W
    ni = nq/(1.+R.RATIO)
    mu = R.Qy(E)*E
    recomb = 1-mu/ni
    sig = np.sqrt(np.maximum(recomb*(1-recomb),1e-9)*ni+(np.vectorize(R.omega)(nq)*ni)**2)
    scale = sig/spread
    shift = mu-m*scale
    low = np.maximum(lo,nq-600./R.g1)
    high = np.minimum(hi,nq-500./R.g1)
    mass = np.interp((high-shift)/scale,z,cdf)-np.interp((low-shift)/scale,z,cdf)
    return float(R.DNDE*R.K*trapezoid(np.where(high>low,mass,0.),E))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("hepdata",nargs="?")
    parser.add_argument("zenodo",nargs="?")
    a = parser.parse_args()
    data = open_bytes(DATA,a.hepdata)
    z = open_bytes(ARCHIVE,a.zenodo)
    assert hashlib.sha256(z).hexdigest() == ZHASH
    names = ["Science","PromptVeto","DelayedVeto"]
    with tarfile.open(fileobj=io.BytesIO(data)) as t:
        blobs = {}
        for name in names:
            key, = (k for k in t.getnames() if k.endswith("/"+name+".yaml"))
            blobs[name] = t.extractfile(key).read()
    allrows = {n:events(blobs[n].decode()) for n in names}
    science = allrows["Science"]
    cand, = science[(science[:,0]>500)&(science[:,0]<600)]
    log_event = float(cand[1])
    assert abs(10**log_event-9268)<1.0
    assert all((s[:,1]<4.15).all() for s in allrows.values())
    assert [len(allrows[n]) for n in names] == [1710,66,55]
    assert not np.any((science[:,0]>500)&(science[:,0]<600)&(science[:,1]>log_event))
    with zipfile.ZipFile(io.BytesIO(z)) as A:
        def src(name):
            key, = (k for k in A.namelist() if k.endswith("/analysis/"+name+".py"))
            return A.read(key).decode()
        R = types.ModuleType("response")
        exec(compile(src("response"),"archived response.py","exec"),R.__dict__)
        sys.modules["response"] = R
        G = types.ModuleType("gap")
        baseline = src("gap").split("KS = ",1)[0]  # definitions only
        exec(compile(baseline,"archived gap.py","exec"),G.__dict__)
    lo,cut,wide = 10**log_event/G.g2,10**4.15/G.g2,10**4.30/G.g2
    rows = []
    for k in [2.0,1.8,1.7,1.6,1.5,1.4]:
        W,T = G.counts(k,lo,wide), G.counts(k,lo,cut)
        V,U = direct(R,k,lo,wide), direct(R,k,lo,cut)
        assert abs(W/V-1)<.003 and abs(T/U-1)<.003
        rows.append(dict(kappa=k,figure_gap_expected=W,accepted_gap_expected=T,
                         independent_figure=V,independent_accepted=U,
                         P0_at_4x_accepted=math.exp(-4*T),
                         exposure_multiplier_for_P0_05=-math.log(.05)/T))
    print(json.dumps(dict(data_file_hashes={n:hashlib.sha256(blobs[n]).hexdigest() for n in names},
                     samples={n:dict(count=len(allrows[n]),maximum_log_S2c=float(allrows[n][:,1].max())) for n in names},
                     candidate=dict(S1c=float(cand[0]),log10_S2c=log_event,S2c=10**log_event),
                     strict_intermediate_rows=0,rows=rows),indent=2))

if __name__=="__main__":
    main()
