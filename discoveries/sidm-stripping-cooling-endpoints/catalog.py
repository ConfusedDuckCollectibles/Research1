from collections import deque
import sys, json, inspect, warnings, hashlib
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import integrate, optimize, special
from scipy.optimize import root_scalar
from scipy.integrate import quad, cumulative_trapezoid, odeint
from scipy.interpolate import interp1d, interp2d, RegularGridInterpolator
from numpy.polynomial.hermite import hermgauss
warnings.filterwarnings('ignore', category=RuntimeWarning)
tqdm=SimpleNamespace(tqdm=lambda itr,**kw:itr)
def evaluate(expression):
    loc = inspect.currentframe().f_back.f_locals
    t=loc['tt']; bound=loc['tt_th']
    if expression.startswith("where(tt <= tt_th, (0.1777"):
        return np.where(t<=bound,(0.1777-13.197*t*t+66.64*t*t*t-94.35*t*t*t*t+63.539*t*t*t*t*t*t-21.924*t*t*t*t*t*t*t*t)*loc['Vmax_CDM'],0)
    if expression.startswith("where(tt <= tt_th, (0.007623"):
        return np.where(t<=bound,(0.007623-1.44*t+1.0128*t*t-0.55*t*t*t)*loc['rmax_CDM'],0)
    raise ValueError("unexpected expression")
ne=SimpleNamespace(evaluate=evaluate)
b=Path('dissipative_sashimi_analysis.ipynb').read_bytes()
assert hashlib.sha256(b).hexdigest()=='6ef29e19c787daef8815960fd2588e8ed159e649c8262f5e18e0557886c03b07'
p=json.loads(b)
exec(compile(''.join(p['cells'][4]['source']), 'author-class-cell-4', 'exec'))
sh=subhalo_properties(sigma0_m=5.,w=100.)
h, n, dz = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
o=sh.subhalo_properties_calc(1.e12*sh.Msun,redshift=0.,M0_at_redshift=True,dz=dz,N_herm=h,zmax=5.,logmamin=6,N_ma=n)
valid=(o[24]>0) & np.isfinite(o[24]) & (o[10]>0) & (o[20]>0) & np.isfinite(o[22])
scale=sh.km/sh.s
print(len(o[23]),valid.sum())
np.savez_compressed(sys.argv[4],vacc=o[10][valid]/scale,vnow=o[20][valid]/scale, M=o[11][valid]/sh.Msun,
    wt=o[24][valid], clock=o[22][valid], cdma=o[5][valid]/scale,cdm0=o[15][valid]/scale,z=o[1][valid])
