"""Aggregate-only composition and missing-outcome checks; Python stdlib."""
import json
from fractions import Fraction as F
from itertools import product
from math import comb, hypot, sqrt
from pathlib import Path

def main():
    data = json.loads(Path(__file__).with_name("inputs.json").read_text(), parse_float=F)
    t, c = data["randomized"]
    nt, nc = data["analysis"]
    mt, mc = t-nt, c-nc
    end = data["endpoints"]

    def quad(x, y):
        return [float(z) for z in (x,y)]

    def disp(x, y):
        return f"[{float(x):+.3f}, {float(y):+.3f}]"

    def point(k):
        return end[k]["adjusted"][0]

    def means(k):
        return end[k]["means"]

    def hm(k):
        return (end[k]["adjusted"][2]-end[k]["adjusted"][1])/2

    for lo in [63,70]:
        assert point(f"in{lo}_140")+point(f"under{lo}")+point("over140")==0
    band = [a-b for a,b in zip(means("under70"), means("under63"))]
    d = point("under70")-point("under63")
    assert d==point("in63_140")-point("in70_140")
    print("Observed 63 to <70 fractions (%)", *[f"{float(x):.2f}" for x in band])
    print(f"Adjusted 63 to <70 point contrast: {float(d):+.2f} pp")

    # Treat printed CI half-widths as a common critical value times SE.
    # For U=under63,M=under70,V=over140 we know Var(U+V) and Var(M+V).
    h_u,h_m,h_v = map(hm, ["under63","under70","over140"])
    h_uv,h_mv = map(hm, ["in63_140","in70_140"])
    cov_uv=(h_uv**2-h_u**2-h_v**2)/2
    cov_mv=(h_mv**2-h_m**2-h_v**2)/2
    a,b=quad(cov_uv/h_v,cov_mv/h_v)
    u=sqrt(float(h_u**2)-a*a)
    m=sqrt(float(h_m**2)-b*b)
    h_min,h_max=hypot(b-a,m-u),hypot(b-a,m+u)
    print(f"Compatible scaled band SE (95% half-width): [{h_min:.3f}, {h_max:.3f}] pp")
    print("Narrow and wide compatible 95% intervals:",
          disp(float(d)-h_min,float(d)+h_min), disp(float(d)-h_max,float(d)+h_max))
    assert h_min<abs(d)<h_max

    # Off-diagonal covariance ranges are achieved at parallel/antiparallel
    # residuals. Independently reconstruct the marginal widths at rho=-.99,+.99
    # from 3D vectors (nonsingular examples of both inference signs).
    for rho in [-.99,.99]:
        U=(a,u,0); M=(b,rho*m,m*sqrt(1-rho*rho)); V=(float(h_v),0,0)
        add=lambda x,y: tuple(i+j for i,j in zip(x,y))
        vecnorm=lambda w: sqrt(sum(x*x for x in w))
        for vv,w in zip([U,M,V,add(U,V),add(M,V)],[h_u,h_m,h_v,h_uv,h_mv]):
            assert abs(vecnorm(vv)-float(w))<1e-9
        width=vecnorm(tuple(i-j for i,j in zip(U,M)))
        assert (float(d)+width>0)==(rho<0)

    for endpt in ("in63_140","in70_140"):
        x,y=means(endpt)
        gap=lambda xx,yy:(nt*x+mt*xx)/t-(nc*y+mc*yy)/c
        print(f"{endpt} observed point bounds with hypothetical missing endpoints:",
              disp(gap(0,100),gap(100,0)))
        err=F(1,20)*(F(nt,t)+F(nc,c)) # one decimal printing
        print("  Including observed-mean rounding:", disp(gap(0,100)-err,gap(100,0)+err))
        if endpt=="in63_140":
            best_c=(F(c)*(x-data["planning_difference"])-nc*y)/mc
            print(f"  Planning-scale +4.2 pp requires missing controls average <= {float(best_c):.2f}% if missing treatment equals observed treatment.")
            print("  If omitted participants in both arms average >=80%:", disp(gap(80,100),gap(100,80)))

    # All binomial event completions; Fisher exact is conditional on margins.
    def fisher(x,y):
        denom=comb(t+c,x+y)
        numer=lambda z: comb(t,z)*comb(c,x+y-z)
        mass=numer(x)
        return F(sum(numer(z) for z in range(max(0,x+y-c),min(t,x+y)+1)
                     if numer(z)<=mass),denom)
    xa,ya=data["small_for_gestational_age"]
    diffs=[]; p=[]
    for xx,yy in product(range(mt+1),range(mc+1)):
        x,y=xa+xx,ya+yy
        diffs.append(100*(F(x,t)-F(y,c)))
        p.append(fisher(x,y))
    print("Small-for-gestational-age completed risk difference (pp):",disp(min(diffs),max(diffs)))
    print(f"Small-for-gestational-age completed Fisher p: [{float(min(p)):.4f}, {float(max(p)):.4f}]")
    assert max(diffs)<0 and min(p)<F(5,100)<max(p)

if __name__=="__main__":
    main()
