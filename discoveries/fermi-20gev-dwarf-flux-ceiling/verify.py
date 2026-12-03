from pathlib import Path
import sys, json
import numpy as np
from scipy.interpolate import RegularGridInterpolator

root=Path(sys.argv[1])
data=root/"data"
bins=json.loads((root/"robustness/envelope/DM_BIN_SIGNS.json").read_text())["members"]
fits=json.loads((root/"robustness/envelope/DM_FITS.json").read_text())["members"]
E=np.array([bins["fig6/ours"]["bins"][f"k{i:02}"]["E_GeV"] for i in (4,5,6)])
names=(data/"AtProduction_gammas.dat").open().readline().split()
tab=np.loadtxt(data/"AtProduction_gammas.dat",skiprows=1)
order=np.lexsort((tab[:,1],tab[:,0]))
tm,tx=(np.unique(tab[:,i]) for i in (0,1))
J=8.93e14*(1.98841e30*5.60959e26)**2/(3.0857e21)**5
fac=1000*J/(8*np.pi*np.log(10))
def best_for(c, suffix, lo, hi):
    Y=RegularGridInterpolator((np.log10(tm),tx),tab[order,names.index(c)].reshape(len(tm),len(tx)),
                              bounds_error=False,fill_value=0)
    u=np.loadtxt(data/f"oneD_frequentist_limits_{suffix}_channel.txt")
    t0,t1=max(np.log10(lo),np.log10(u[0,0])), min(np.log10(hi), np.log10(u[-1,0]))
    xu,yu=np.log10(u).T
    edges=np.unique(np.concatenate([np.log10(tm),xu,(np.log10(E[:,None])-tx).ravel(),[t0,t1]]))
    edges=edges[(t0<=edges)&(edges<=t1)]
    def amp(t):
        t=np.atleast_1d(t)
        raw=np.sum(Y((np.broadcast_to(t[:,None],(len(t),3)),np.log10(E)[None,:]-t[:,None]))*E,axis=1)
        return fac*raw*10**(np.interp(t,xu,yu)-2*t)
    maxima=[(float(amp(t0)[0]),t0),(float(amp(t1)[0]),t1)]
    # Use outward endpoint limits for [0,1]; interpolation is continuous
    # except at any PPPC tabulation endpoint with nonzero ordinate.
    def raw(t):
        return np.sum(Y((np.full(3,t),np.log10(E)-t))*E)
    for a,b in zip(edges[:-1],edges[1:]):
        w=b-a
        if w<1e-12: continue
        y0,y1,y2=[raw(a+w*x) for x in (.25,.50,.75)]
        q2=8*(y0-2*y1+y2)
        q1=2*(y2-y0)-q2
        q0=y1-.5*q1-.25*q2
        # Fit Q(s)*exp(k*s), s=(t-a)/(b-a)
        l0,l1=np.interp([a,b],xu,yu)
        k=np.log(10)*(l1-l0-2*w)
        der=[k*q2,2*q2+k*q1,q1+k*q0]
        roots=np.roots(np.trim_zeros(der,'f')) if any(der) else []
        for s in [0.,1.,*[float(v.real) for v in roots if abs(v.imag)<1e-9 and 0<v.real<1]]:
            value=fac*(q0+q1*s+q2*s*s)*10**(l0-2*a)*np.exp(k*s)
            maxima.append((value,a+w*s))
    val,t=max(maxima)
    dense=np.geomspace(10**t0,10**t1,150000)
    z=np.max(amp(np.log10(dense)))
    assert abs(val-z)<max(abs(val),1e-25)*2e-5, (c,val,z)
    return val,10**t,10**t0,10**t1

selected=[o["id"] for o in fits if o["in_ranges"] and not o["inadmissible"]]
for dom in [(20,2000),(20,10000)]:
 for c,suffix,low in [("b","bb",20),("W","ww",80.4),(r"\[Tau]","tautau",20)]:
    val, m,lo,hi=best_for(c,suffix,max(low,dom[0]),dom[1])
    fractions={}
    for name in [*selected,"giem/cholis_44c35636"]:
        band=bins[name]["bins"]
        arr=[band[f"k{k:02}"] for k in (4,5,6)];den=sum(i["phi"] for i in arr)
        fractions[name]=val/den
    largest=max((v,k) for k,v in fractions.items() if k in selected)
    print(dom,c, "photon sum",val,"mass",m,"valid interval",lo,hi,
          "baseline",fractions["fig6/ours"],"CHZ",fractions["fig6/cholis_44c35636"],
          "max admissible",largest,"GIEM+CHZ",fractions["giem/cholis_44c35636"])
