import sys
from copy import deepcopy
import numpy as np
from independent_inputs import WU2026,GALAXY_ORDER
from independent_inputs import build_initial_conditions
from independent_inputs import nfw_halo_properties,g_nfw

base=deepcopy(WU2026)
base["M31"].update(pmra=(36.57,2.15),pmdec=(-24.93,2.29))
base["M33"].update(pmra=(54.39,2.36),pmdec=(10.19,2.31))
def conf(**kw):
    d=deepcopy(base)
    for g,a in kw.items(): d[g].update(a)
    return d
scenarios={"gaia":base,"previous":WU2026,
     "gaia_m33_only":conf(M33={"pmra":(58.41,2.51),"pmdec":(10.34,2.39)}),
     "nfw_total_03":conf(M31={"m":(112.,10.5),"c":(10**1.22,2.5)}),
     "nfw_total_05":conf(M31={"m":(125.,12.),"c":(10**1.21,2.5)}),
     "nfw_total_07":conf(M31={"m":(147.,15.5),"c":(10**1.19,2.5)}),
     "nfw_dark_03":conf(M31={"m":(100.,11.5),"c":(10**1.22,2.5)}),
     "ein_mass_07":conf(M31={"m":(86.,18.5),"c":(10**1.11,2.0)}),
     "ein_mass_05":conf(M31={"m":(58.,12.),"c":(10**1.14,2.1)}),
     "ein_mass_03":conf(M31={"m":(41.,7.5),"c":(10**1.17,2.1)}),
     "low_MW":conf(MW={"m":(80.,15.)}),
     "low_pair":conf(MW={"m":(80.,15.)},M31={"m":(86.,18.5),"c":(10**1.11,2.0)}),
}
alternate={
    "gaia_table4_M31": conf(M31={"pmra":(19.,1.),"pmdec":(-68.,1.)}),
    "gaia_table4_both":conf(M31={"pmra":(19.,1.),"pmdec":(-68.,1.)},
                           M33={"pmra":(67.,1.),"pmdec":(9.,1.)}),
    "gaia_table4_blue_central":conf(M31={"pmra":(34.,2.15),"pmdec":(-25.,2.29)}),
    "gaia_table4_red_central":conf(M31={"pmra":(34.,2.15),"pmdec":(-56.,2.29)}),
    "swap_ra_only":conf(M31={"pmra":(19.,2.15)}),
    "swap_dec_only":conf(M31={"pmdec":(-68.,2.29)}),
    "swap_both":conf(M31={"pmra":(19.,2.15),"pmdec":(-68.,2.29)}),
    "swap_m33_only":conf(M33={"pmra":(67.,2.36),"pmdec":(9.,2.31)}),
}
n=int(sys.argv[1])
if len(sys.argv)>2:
    scenarios=alternate

for k, v in scenarios.items():
    ic=build_initial_conditions(v,GALAXY_ORDER,n)
    widths={"M31":((np.hypot(7,2),np.hypot(2,1)),(np.hypot(17,4),np.hypot(2,5))),
            "M33":((4.,np.hypot(4,1)),(np.hypot(6,1),np.hypot(3,1)))}
    if k in {"gaia_table4_M31","gaia_table4_both"}:
        from independent_inputs import to_galactocentric
        for g in (["M31"] if k.endswith("M31") else ["M31","M33"]):
            o=ic["observables"]
            for j,x in enumerate(["pmra","pmdec"]):
                z=o[g,x]-v[g][x][0]
                o[g,x]=v[g][x][0]+np.where(z<0,widths[g][j][0],widths[g][j][1])*z
            i=GALAXY_ORDER.index(g)
            ic["positions"][:,i],ic["velocities"][:,i]=to_galactocentric(g,*(o[g,x] for x in ("dmod","pmra","pmdec","vr")))
    masses,conc=ic["masses"],ic["concentrations"]
    rs,r200,vmax=nfw_halo_properties(masses,conc)
    eps=np.where(rs>8.,2.2*rs-14.,.45*rs)
    out=np.concatenate((ic["positions"],ic["velocities"],
                        np.stack((masses,rs,r200,vmax,g_nfw(conc),eps),axis=-1)),axis=-1)
    with open(f"{k}.bin","wb") as f:
        np.array([n],dtype="<i8").tofile(f)
        out.astype("<f8").tofile(f)
