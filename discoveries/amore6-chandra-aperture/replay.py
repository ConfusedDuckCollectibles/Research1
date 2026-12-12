"""Recheck the fixed-position CLUES results in measurements.json."""
from pathlib import Path
from math import exp, fsum, lgamma, log, log1p
from scipy.stats import binom, gamma
import json

data=json.loads(Path(__file__).with_name("measurements.json").read_text())
by_label={x["label"]:{r["id"]:r for r in x["results"]} for x in data["inputs"]}
def line(key, id, band):
    return next(b for b in by_label[key][id]["bands"] if b["band"]==band)

def direct_tail(n,m,alpha):
    """Compute the binomial source-count tail independently of SciPy."""
    N=n+m
    p=alpha/(1+alpha)
    L=lgamma(N+1)
    return fsum(exp(L-lgamma(k+1)-lgamma(N-k+1)+k*log(p)+(N-k)*log1p(-p))
                for k in range(n,N+1))

def tail(row, a):
    n,m=row["source_counts"],row["background_counts"]
    x=direct_tail(n,m,a)
    assert abs(x-binom.sf(n-1,n+m,a/(1+a))) < 1e-10
    return x

def upper(n,b):
    """Upper endpoint for the HPD interval when it begins at zero."""
    u=gamma.isf(.1*gamma.sf(b,n+1),n+1)-b
    if b:
        assert n*log((b+u)/b)-u <= 0
    elif n:
        raise ValueError("HPD does not touch zero")
    return u

print("Dataset:",data["dataset_id"],"service:",data["tool_version"])
for pos in ("A","B","B-original"):
    for band in ("full","soft","hard"):
        d=line("q1",pos,band)
        n,m=d["source_counts"],d["background_counts"]
        assert abs(tail(d,d["alpha"])-d["pb"])<1e-10
        assert d["status"]=="upper_limit"
        u=upper(n,d["background_in_source"])
        quot=[u/d["psf_fraction_source"]/d["response_gamma"+g] for g in ("14","20")]
        expected=[d["flux_gamma"+g][0] for g in ("14","20")]
        assert max(abs(e-q)/e for e,q in zip(expected,quot))<1e-7
        print("Default",pos,band,f"N={n}",f"B={d['background_in_source']:.3f}",
              f"PB={d['pb']:.6f}","UL",*(f"{q*1e16:.3f}" for q in quot))
for band in ("full","soft","hard"):
    a,b=[line("sweep"+r+"-1.7-5","B",band) for r in ("1.1","1.2")]
    for k in ("source_pixels","source_exposure_sum","background_exposure_sum",
              "alpha","background_counts","psf_fraction_source"):
        assert a[k]==b[k],k
    assert abs(tail(b,b["alpha"])-b["pb"])<1e-10
    ratio=(1.2/1.1)**2
    print("B nested",band,"pixels",a["source_pixels"],"counts",a["source_counts"],b["source_counts"],
          f"PB {a['pb']:.6f} to {b['pb']:.6f}",
          f"PB with area sensitivity {tail(b,b['alpha']*ratio):.6f}")
for band in ("full","soft"):
    d=line("sweep0.5-1.7-5","B",band)
    b=line("q1","B",band)["background_in_source"]/4
    val=upper(d["source_counts"],b)/d["psf_fraction_source"]/d["response_gamma20"]
    print("B half-radius",band,f"app gamma2 UL {d['flux_gamma20'][0]*1e16:.3f}",
          f"area-scaled gamma2 UL {val*1e16:.3f}")
print("Overlapping offset apertures flagged in full band:",
      sum(r["bands"][0]["status"]=="detected" for r in by_label["offsets"].values()),
      "/",len(by_label["offsets"]))
