import math
from statistics import median
from decimal import Decimal
D=1.064e-9
R=8.314462618
T=274.75
rho=1027.
p0=101325.
fr=.21
depth={268:4285,273:4306,276:4306,279:4280,282:4245,286:4127,316:4285,328:4243,329:4289,334:4278,336:4271}
thin=[12,14,11,14,8,9,11,14,8,11,12,11,15,11,14]
thick=[1226,1411,1068,1442,768,854,1053,1407,780,1080,1182,1122,1463,1061,1372]
channels=[(268,3),(273,3),(276,3),(279,3),(282,3),(286,3),(316,1),(316,3),(328,2),(328,3),(329,1),(329,2),(334,2),(334,3),(336,3)]
def solubility_molm3(temperature_c, salinity):
    # Garcia–Gordon (1992) fit in micromoles/kg, with a fixed reference density.
    x=math.log((298.15-temperature_c)/(273.15+temperature_c))
    a=(5.80871,3.20291,4.17887,5.10006,-.09886643,3.80369)
    b=(-.00701577,-.00770028,-.0113864,-.00951519)
    return rho*1e-6*math.exp(sum(c*x**i for i,c in enumerate(a))+
                               salinity*sum(c*x**i for i,c in enumerate(b))-2.75915e-7*salinity**2)

def radius_bounds(r,g,release=.9):
    # Bounds for the idealized Epstein–Plesset shape at fixed composition
    # and fixed liquid-side driving concentration. Units seconds.
    U=(1-release)**(2/3)
    a=(1-U)/(2*g)
    b=1/math.sqrt(math.pi)
    scale=r*r/D
    return ((math.sqrt(b*b+a)-b)**2*scale,a*scale)

def row(deployment,ch,V,C0,Cmax,t1,t2):
    n=(Cmax-C0)*1e-6*V
    P=p0+rho*9.80665*depth[deployment]
    v=n*R*T/(fr*P)
    r=(3*v/(4*math.pi))**(1/3)
    A=4*math.pi*r*r
    cg=fr*P/(R*T)
    cw=C0*1e-3
    g=n/(A*D*(cg-cw))
    cs_simple=solubility_molm3(1.6,35)*P/p0
    # Bittig et al. (2015), Eq. 7 using 31.7 mL/mol for aqueous oxygen.
    # Atmospheric water vapor and deep air fugacity are not modeled here.
    cs=cs_simple*math.exp(-31.7e-6*(P-p0)/(R*T))
    water=n/(A*D*(cs-cw))
    lo,hi=radius_bounds(r,(cs-cw)/cg)
    return dict(label=f'{deployment}-{ch}',rise_umol_l=Cmax-C0,n_mmol=n*1000,r_mm=r*1000,Rprinted=t2/t1,
       len_thin_nm=(t1/1000/g)*1e9,len_thick_nm=(t2/1000/g)*1e9,
       t_gas_10nm_s=g*1e-8,t_gas_10um_s=g*1e-5,
       equilibrium_contrast_ratio=(cg-cw)/(cs-cw),
       t_water_10um_s=water*1e-5,
       t_water_1mm_h=water*1e-3/3600,
       t_water_ideal90_lo_h=lo/3600,t_water_ideal90_hi_h=hi/3600,
       t_water_Sherwood20_ideal90_h=hi/3600/10)
if __name__=='__main__':
 import sys,json
 from openpyxl import load_workbook
 path=sys.argv[1]
 for a,b in zip(thin,thick):
    assert b*2-1>=1000*(a*2+1) or b*2+1<1000*(a*2-1)
    assert Decimal(b/100).quantize(Decimal('1'))==Decimal(a)
 # Read publisher optical source directly; do not reuse model author's extraction/cache.
 observations={}
 for w in load_workbook(path,read_only=True,data_only=True):
    it=iter(w.values);next(it);names=list(next(it));wanted={k:name.strip() for k,name in enumerate(names) if isinstance(name,str) and name.strip().startswith('AKS')}
    a={name:[] for name in wanted.values()}
    for record in it:
        for k,c in wanted.items():
            x=record[k]
            if isinstance(x,(int,float)) and math.isfinite(x):a[c].append(x)
    for c,vals in a.items():observations[c]=(vals[0],max(vals))
 vol=[3.812,4.598,3.933,4.659,4.598,6.050,2.118,2.420,3.691,3.812,3.872,3.872,4.175,5.143,4.477]
 # The caption lists the supplied seawater volume independently of this algebra.
 rows=[row(z,k,v,*observations[f'AKS{z}-Ch.{k}'],a,b) for (z,k),v,a,b in zip(channels,vol,thin,thick)]
 print(json.dumps(rows,indent=2))
 print({k:(min(z[k] for z in rows),median(z[k] for z in rows),max(z[k] for z in rows)) for k in rows[0] if k!='label'},file=sys.stderr)
