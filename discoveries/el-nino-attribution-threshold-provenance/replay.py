"""Compare public El Niño attribution artifacts and move the threshold on the same fitted tails."""
from dataclasses import dataclass,replace
from hashlib import sha256
from math import expm1,log,log1p,exp,isclose
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import csv
import sys

def pinned(path, h):
    buf=Path(path).read_bytes()
    assert sha256(buf).hexdigest()==h
    return buf

def forecasts(buf):
    hits=[r for r in csv.DictReader(buf.decode().splitlines()) if "fcst" in r["event"]]
    assert len(hits)==1
    keys=("threshold (degC)", "return period, PI (yr)", "return period, current (yr)", "probability ratio")
    return tuple(float(hits[0][k]) for k in keys)

@dataclass(frozen=True)
class Tail:
    shape: float
    scale: float
    threshold: float
    fraction: float
    def return_period(self,x):
        assert x>self.threshold
        return exp(log1p(self.shape*(x-self.threshold)/self.scale)/self.shape)/self.fraction
    def inverse(self,r):
        return self.threshold + self.scale/self.shape*expm1(self.shape*log(r*self.fraction))

def anchored(x,r,shape,scale,z):
    t=Tail(shape,scale,0,z)
    t=replace(t,threshold=x-t.inverse(r))
    assert isclose(t.return_period(x),r,rel_tol=1e-12)
    return t

def main(zfile,repo_csv):
    b=pinned(zfile,"b61fd0170f11ae6ef888e31487e5088bef50900b7ce537ec1b6946d4e67de45d")
    live=pinned(repo_csv,"2b905a06ab80a222f68b68de299e2b4bd2895aafe6f0c0c6e144137f28470700")
    with ZipFile(BytesIO(b)) as z:
        p="adisen99-extreme_el_nino_2026-2a88b47/"
        roots=forecasts(z.read(p+"EDT1_attribution.csv"))
        nested=forecasts(z.read(p+"data/EDT1_attribution.csv"))
    live=forecasts(live)
    assert roots==(3.23,1884,289,6.5)
    assert nested==(3.16,1497,242,6.2)
    assert live==(3.41,3476,460,7.6)
    print("artifact,forecast_peak,preindustrial_return_years,current_return_years,published_ratio")
    for label,row in (("Zenodo root",roots),("Zenodo nested data",nested),("GitHub pinned nested data",live)):
        print(label,*row,sep=",")
    x,r0,r1,_=roots
    pi=anchored(x,r0,-.087,.493,1182/7875)
    cur=anchored(x,r1,-.087,.547,133/885)
    print(f"reconstructed POT thresholds: PI {pi.threshold:.6f}; current {cur.threshold:.6f}")
    print("peak,fitted_PI_years,fitted_current_years,fitted_ratio,PI_expected_in_7875,current_expected_in_885")
    for v in (2.55,2.66,3.16,x,3.41,3.73):
        a,b=pi.return_period(v),cur.return_period(v)
        # Independent evaluation via anchored survival ratios, not inverted thresholds.
        direct=lambda r,s,z: r*(1+pi.shape*(v-x)/(s*exp(pi.shape*log(r*z))))**(1/pi.shape)
        assert isclose(a,direct(r0,pi.scale,pi.fraction),rel_tol=1e-12)
        assert isclose(b,direct(r1,cur.scale,cur.fraction),rel_tol=1e-12)
        print(f"{v:.2f},{a:.3f},{b:.3f},{a/b:.4f},{7875/a:.4f},{885/b:.4f}")
    for v,a,b,_ in (nested,live):
        assert abs(pi.return_period(v)/a-1)<.01 and abs(cur.return_period(v)/b-1)<.01
    # Isolate location/scale using the paper's common exceedance-rate convention.
    z=.15
    pi0,cur0=replace(pi,fraction=z),replace(cur,fraction=z)
    base=pi0.return_period(x)
    loc=base/replace(pi0,threshold=cur0.threshold).return_period(x)
    scale=base/replace(pi0,scale=cur0.scale).return_period(x)
    total=base/cur0.return_period(x)
    share=((loc-1)+(total-scale))/(2*(total-1))
    print(f"3.23 location-only {loc:.4f}; scale-only {scale:.4f}; joint {total:.4f}")
    print(f"3.23 equal-order location share of additive excess relative risk: {100*share:.3f}%")
if __name__=="__main__":
    main(*sys.argv[1:])
