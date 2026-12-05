#!/usr/bin/env python3
"""Replay the public GW231123 background cutoff and tail checks."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import tempfile
import urllib.request
import zipfile

import numpy as np
from scipy.optimize import minimize
from scipy.special import erfcinv
from scipy.stats import beta, genpareto, norm

ARCHIVE_URL = ("https://zenodo.org/api/records/21787807/files/"
               "zenodo_background_scripts.zip/content")
ARCHIVE_SHA = "f8135d9ba95215f4779c23e18382bc5ae1a222d9add1cf4a7189b7441db36901"
RESULTS = "data/results/results_450evs.json"
INJECTIONS = "data/bkg_population/sample_set_8/injection_parameters.json"
FILTER = "generate_bkg_from_pop/create_snr_filtered_subset_of_the_total_population.py"

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def get_zip(path):
    if not path.exists():
        if path.name != "zenodo_background_scripts.zip":
            raise FileNotFoundError(path)
        print("Downloading the 299 MB public source archive...", flush=True)
        tmp = path.with_suffix(".download")
        with urllib.request.urlopen(ARCHIVE_URL, timeout=120) as src, tmp.open("wb") as dst:
            while block := src.read(1 << 20):
                dst.write(block)
        if sha(tmp) != ARCHIVE_SHA:
            raise ValueError("Unexpected archive SHA256")
        tmp.rename(path)
    if sha(path) != ARCHIVE_SHA:
        raise ValueError("Unexpected archive SHA256")
    return zipfile.ZipFile(path)

def audited_filter(src, p):
    # Check the published if-test structurally without executing any archive code.
    tree = ast.parse(src)
    cond = next(n.test for n in ast.walk(tree)
                if isinstance(n, ast.If) and "higher_treshold" in ast.unparse(n.test)
                and "network_threshold is not None and net_snr" in ast.unparse(n.test))
    assert {n.id for n in ast.walk(cond) if isinstance(n, ast.Name)} == {
        "network_threshold", "net_snr", "higher_treshold"
    }
    expected = ast.parse("network_threshold is not None and "
                         "net_snr <= network_threshold and net_snr < higher_treshold",
                         mode="eval").body
    assert ast.dump(cond) == ast.dump(expected)
    # The released branch only rejects if both inequalities hold.
    return p <= 8 and p < 100

def tail_fit(y, fraction, target):
    sort = np.sort(y)
    threshold = sort[-int(np.ceil(len(sort)*fraction))]
    excess = sort[sort>threshold] - threshold
    shape, _, scale = genpareto.fit(excess, floc=0)
    tail_p = len(excess)/len(y)*genpareto.sf(target-threshold, shape, scale=scale)
    # Independent numerical implementation of the generalized Pareto density.
    def nll(params):
        sh, ls = params
        sc = np.exp(ls)
        if np.any(1+sh*excess/sc <= 0):
            return 1e20
        if abs(sh)<1e-7:
            return len(excess)*ls+np.sum(excess/sc)
        return len(excess)*ls+(1/sh+1)*np.log1p(sh*excess/sc).sum()
    result = min((minimize(nll,[x,np.log(excess.mean())],method="Nelder-Mead")
                  for x in (-.3,.01,.4,.8)), key=lambda a:a.fun)
    alt = len(excess)/len(y)*genpareto.sf(target-threshold,result.x[0],
                                          scale=np.exp(result.x[1]))
    assert np.isclose(alt,tail_p,rtol=.006)
    return len(excess), shape, tail_p, np.sqrt(2)*erfcinv(min(1,84*tail_p))

def replay(path):
    with get_zip(path) as z:
        e = json.loads(z.read(RESULTS))
        ii = json.loads(z.read(INJECTIONS))
        src = z.read(FILTER).decode()
        code = {f:z.read(f"result_scripts/{f}").decode() for f in
                ("BB_extrapolate.py","gpd_fit.py","plot_bootstrap.py")}
    v = np.array([x["log_10_bayes_factor"] for x in e.values()])
    assert len(v) == 450 and set(e) <= set(ii)
    np.testing.assert_allclose(v,np.array([x["log_bayes_factor"] for x in e.values()])/np.log(10),
                               atol=5e-11,rtol=0)
    snr = np.array([ii[k]["optimal_snr"]["network"] for k in e])
    over = snr >= 100
    largest = np.argsort(v)[::-1]
    assert over.sum() == 5 and over[largest[:9]].sum() == 4
    assert np.all(v < 2.84)
    assert all(not audited_filter(src, s) and len(ii[k]["ifo_list"])==2
               for k,s,o in zip(e,snr,over) if o)
    assert all("6.02" in c for c in code.values())
    print("Released scripts: Fig. 3, GPD and bootstrap all reference 6.02.")
    print("Max released log10 Bayes factor:",v.max())
    print("Five network SNR >= 100 cases pass the released rejection condition:")
    for i in np.flatnonzero(over):
        k = list(e)[i]
        rank = int(np.flatnonzero(largest == i)[0])+1
        print(f"  {k}: rank={rank:3d}, network SNR={snr[i]:.5f}, log10 BF={v[i]:.8f}")
    print("Matched sample counts (public input values, not inferred parameters):",
          f"source total mass >=190: {sum(ii[k]['total_mass_source']>=190 for k in e)};",
          f"also network SNR 18–23: {sum(ii[k]['total_mass_source']>=190 and 18<=s<=23 for k,s in zip(e,snr))}")
    n=len(v);actual=2*norm.sf(3.96)/84;upper=1-.05**(1/n)
    assert np.isclose(upper,beta.ppf(.95,1,n))
    print(f"No exceedances: empirical rank p={1/(n+1):.8f} under exchangeability, "
          f"one-sided 95% binomial bound={upper:.8f}; null p implied by 3.96 σ={actual:.8g} "
          f"(using their two-sided sigma and 84 multiplier), P(zero)={(1-actual)**n:.8f}.")
    for f in (.025,.05,.10,.20):
        for y in (v, v[~over]):
            k,shape,p,sigma=tail_fit(y,f,2.84)
            print(f"GPD top {100*f:4.1f}%, N={len(y):3d}, exceedances={k:2d}, "
                  f"shape={shape:+.4f}, p={p:.8g}, after-trials sigma={sigma:.4f}")

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--archive",type=Path,default=None,
                   help="Path to the unchanged Zenodo ZIP (downloads it if omitted)")
    args=a.parse_args()
    if args.archive is not None:
        replay(args.archive)
    else:
        with tempfile.TemporaryDirectory() as t:
            replay(Path(t)/"zenodo_background_scripts.zip")

if __name__=="__main__":
    main()
