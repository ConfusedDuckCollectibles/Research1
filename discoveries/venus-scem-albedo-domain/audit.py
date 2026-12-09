"""Audit pinned public inputs without importing or executing the model."""
import ast
import hashlib
import math
import re
import sys
import struct
import warnings
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator

root=Path(sys.argv[1])
main=root/"model/run_Venus_evolution.py"
tab=root/"model/input_data/albedo_Yang_matrix.npy"
digest=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(main)=="0bcf700cb70f70ebd97455b1b959be65373f74192705a822f9fbfad0ca439653"
assert digest(tab)=="aebec582bb9963a799ec62e2407a9d70a0a05167303d0ef21e26ade569442cfd"
assert digest(tab)==digest(root/"model/albedo_Yang_matrix.npy")
with warnings.catch_warnings():
    warnings.simplefilter("ignore", SyntaxWarning)
    nodes=ast.parse(main.read_text()).body
assign={n.targets[0].id:n.value for n in nodes
        if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name)}
flux=np.array(ast.literal_eval(assign["all_solar_constants"].args[0]))
period=np.array(ast.literal_eval(assign["rotation_periods"].args[0]))[::-1]
assert ast.unparse(assign["a"])=="0.723 * AU"
a_au=assign["a"].left.value
au=ast.literal_eval(assign["AU"])
lum=ast.literal_eval(assign["L_sun"])
to=ast.literal_eval(assign["to"])
resurface=ast.literal_eval(assign["t_resurface"])
seconds=86400
ang=2*math.pi/seconds
freq=ang*(1/period-1/365)
matrix=np.load(tab,allow_pickle=False)
assert matrix.shape==(len(freq),len(flux)) and np.all(np.isfinite(matrix))
b=tab.read_bytes()
assert b[:8]==b"\x93NUMPY\x01\x00"
header_end=10+int.from_bytes(b[8:10],"little")
header=ast.literal_eval(b[10:header_end].decode())
assert header=={"descr":"<f8","fortran_order":False,"shape":(6,14)}
assert tuple(matrix.flat)==struct.unpack("<84d",b[header_end:])
bad=np.argwhere((matrix<0)|(matrix>1))
assert bad.shape==(1,2)
i,j=map(int,bad[0])
assert (i,j)==(5,11)
print(f"Input shape {matrix.shape}; {len(bad)} out-of-range value: matrix[{i},{j}]={matrix[i,j]:.10f}")
print(f"Coordinates: Yang rotation {period[i]} d; stellar flux {flux[j]:.6f} W/m2")
print(f"Flux support of this value: ({flux[j-1]:.6f}, {flux[j+1]:.6f}) W/m2")
assert not np.any(matrix[i,:j]>1) and not np.any(matrix[i,j+1:]>1)
smax=lum/(4*math.pi*(a_au*au)**2)
def solar(t):
    return smax/(1+.4*(1-t/to))
for t in (0,resurface,4.599e9,to):
    print(f"Model year {t/1e9:.3f} Gyr: incident flux {solar(t):.6f} W/m2")
assert max(solar(0),solar(to))<flux[j-1]
print(f"Baseline margin below support: {flux[j-1]-smax:.6f} W/m2")
print(f"At present adopted solar luminosity, support starts just inside {a_au*math.sqrt(smax/flux[j-1]):.6f} model AU")

# A simple counterfactual for attribution, not a claimed recovery of original data.
fixed=matrix.copy()
fixed[i,j]=0.5*(matrix[i,j-1]+matrix[i,j+1])
def scipy_grid(a):
    return RegularGridInterpolator((freq,flux),a,bounds_error=False,fill_value=0)
def blend(a,w,s):
    if not freq[0]<=w<=freq[-1] or not flux[0]<=s<=flux[-1]: return 0.0
    k=min(np.searchsorted(freq,w,side="right")-1,len(freq)-2)
    l=min(np.searchsorted(flux,s,side="right")-1,len(flux)-2)
    x=(w-freq[k])/(freq[k+1]-freq[k]); y=(s-flux[l])/(flux[l+1]-flux[l])
    return (1-x)*((1-y)*a[k,l]+y*a[k,l+1])+x*((1-y)*a[k+1,l]+y*a[k+1,l+1])
raw=scipy_grid(matrix); repaired=scipy_grid(fixed)
for p,s in [(1/(1/period[i]-1/365),flux[j]),(8,2800),(4,2800),(8,3000),(16,3000)]:
    w=min(ang/p,freq[-1]) if p<1.01 else ang/p
    r=blend(matrix,w,s); c=blend(fixed,w,s)
    assert abs(r-raw([[w,s]])[0])<1e-12 and abs(c-repaired([[w,s]])[0])<1e-12
    print(f"Solar day {p:.6f} d, S={s:.6f}: albedo {r:.6f} vs illustrative {c:.6f}; absorbed {s*(1-r)/4:.3f} vs {s*(1-c)/4:.3f} W/m2")
w=ang/8
assert blend(matrix,w,3000)>1 and blend(fixed,w,3000)<1
assert all(blend(matrix,w,solar(t))==blend(fixed,w,solar(t))
           for w in np.linspace(0,freq[-1],80) for t in np.linspace(0,to,111))
low=matrix.copy(); high=matrix.copy()
low[i,j],high[i,j]=0,1
r=blend(matrix,ang/8,2800)
minimum=2800*(1-blend(high,ang/8,2800))/4
maximum=2800*(1-blend(low,ang/8,2800))/4
assert 2800*(1-r)/4<0<300<minimum<=maximum
print(f"At S=2800 and 8 d, any replacement within [0,1] gives {minimum:.3f} to {maximum:.3f} W/m2")
print("Independent bilinear and SciPy calculations agree; baseline domain unchanged by single-cell replacement")

# Interpretation of the repository's published summary, not a trajectory replay.
names=("TL","Not Eq.","Prograde Venus","Venus")
source=(root/"baseline/concatenate_all.out").read_text()
rows=[re.search(r"^"+re.escape(k)+r":\s*([\d.]+)\s*%\s*(?:\(([\d.]+)\s*%\))?",source,re.MULTILINE).groups() for k in names]
ever=float(re.search(r"Venus ever hab\?:\s*([\d.]+)",source)[1])
rows[-1]=(rows[-1][0],str(ever))
tot=50000
groups=[round(tot*float(first)/100) for first,_ in rows]
ever_groups=[round(n*float(second)/100) for n,(_,second) in zip(groups,rows)]
assert sum(groups)==tot and (groups[-1],ever_groups[-1])==(5475,1099)
print("Final-state/ever-habitable counts:", dict(zip(names,zip(groups,ever_groups))))
print(f"Baseline runs both modern-spin class and ever habitable: {ever_groups[-1]}/{tot} ({100*ever_groups[-1]/tot:.3f}%)")
mean=float(re.search(r"Avg\. t_hab Venus:\s*([\d.]+)",source)[1])
highest=float(re.search(r"Max\. t_hab Venus:\s*([\d.]+)",source)[1])
assert abs(mean-.1347961783439491)<1e-12 and abs(highest-.286)<1e-12
print(f"Released baseline-subset summary reports mean {mean*1000:.3f}, maximum {highest*1000:.3f} Myr")
p_slow=(1/4-1/400)/(1-1/400)
print(f"Initial period above four days has {100*p_slow:.3f}% proposal probability (uniform rate, not uniform period)")
