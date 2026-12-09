"""Independent least-squares replay and historical holdouts (NumPy + SciPy)."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

p = Path(sys.argv[1] if len(sys.argv)>1 else "datafile5.txt")
rows = [(x[5:25].strip(),float(x[56:65]),float(x[66:82])/86400,float(x[83:91]))
        for x in p.read_text().splitlines() if len(x)>100 and x.startswith("6 ")]
name, lon, t, y = map(np.array,zip(*rows))
date = np.array([n[-10:] for n in name])
year = np.array([int(d[:4]) for d in date])
earth = ~np.char.startswith(name,"VGR2")
t -= t.mean()
reference = 1232.1527190100278

def design(w):
    phase = np.deg2rad(17*(lon-w*t))
    return np.column_stack([np.ones(len(y)),np.cos(phase),np.sin(phase)])

def fit(w,train):
    x=design(w)
    b=np.linalg.lstsq(x[train],y[train],rcond=None)[0]
    pred=x@b
    return np.sum((pred[train]-y[train])**2),b,pred

def scan(train,half):
    grid=np.arange(-half,half+.00005,.0001)
    f=lambda delta: fit(delta+reference,train)[0]
    k=np.argmin([f(d) for d in grid])
    if k==0 or k==len(grid)-1:
        d=grid[k]
    else:
        d=minimize_scalar(f,bounds=(grid[k-1],grid[k+1]),method="bounded",
                          options={"xatol":1e-12}).x
    return d+reference

def report(label,train,test,half=.5):
    w=scan(train,half)
    e,b,pred=fit(w,train)
    sd=np.sqrt(e/train.sum())
    a=np.linalg.norm(b[1:])
    msg=f"{label:>17}: {train.sum():2} fit rows; {w:.7f} deg/day, fit RMS {sd:.4f} km, amp {a:.4f} km"
    if test.any():
        v=np.sqrt(np.mean((y[test]-pred[test])**2))
        z=np.sqrt(np.mean((y[test]-y[train].mean())**2))
        msg+=f"; {test.sum():2} test rows, {len(np.unique(date[test])):2} dates, RMS {v:.4f} vs {z:.4f} km, MSE reduction {100*(1-(v/z)**2):+.2f}%"
    print(msg)
    return w

assert len(y)==65 and earth.sum()==62 and len(np.unique(date))==25
w=report("all rows",year>0,year<0)
assert abs(w-1232.0416)<.0001
# At the annotated Fig. 3 grid point, verify the close agreement in RMS and amplitude.
en, b, p = fit(1232.04169,year>0)
print(f"At Fig. 3 annotated speed: RMS={np.sqrt(en/len(y)):.5f}, amplitude={np.linalg.norm(b[1:]):.5f} km")
assert abs(np.linalg.norm(b[1:])-.31150)<.0001
assert abs(np.sqrt(en/len(y))-.24569)<.0003
report("Earth -> Voyager",earth,~earth)
for cut in (1990,1993,1995,1996,1997,2025):
    report(f"Earth {cut} cut",earth&(year<cut),earth&(year>=cut))
report("1995 wider scan",earth&(year<1995),earth&(year>=1995),half=1)

# Independent ordinary least squares reading of the grouped robustness checks.
for wn in (1232.041624,1232.0417190100277,1231.893219010028):
    xx=design(wn)[:,1:]
    yy=y.copy()
    for d in np.unique(date):
        j=date==d
        xx[j]-=xx[j].mean(axis=0)
        yy[j]-=yy[j].mean()
    cc=np.linalg.lstsq(xx,yy,rcond=None)[0]
    r2=1-np.sum((yy-xx@cc)**2)/np.sum(yy**2)
    print(f"Within-date {wn:.7f}: R2={r2:.6f}, amp={np.linalg.norm(cc):.4f} km")
    if abs(wn-1231.893219010028)<1e-8:
        assert abs(r2-.3271183371543884)<1e-5
e,b,p = fit(1232.0417190100277,year>0)
r2=1-e/np.sum((y-y.mean())**2)
print(f"Global-intercept exact LS check of scan projection: R2={r2:.6f}")
assert abs(r2-.405301570892334)<1e-5

# Look at each held-out date separately so multiple observatories on one
# occultation are not mistaken for independent predictive confirmations.
train=earth&(year<1995)
test=earth&(year>=1995)
_,_,yp=fit(scan(train,.5),train)
baseline=y[train].mean()
rows=[]
for d in np.unique(date[test]):
    j=test&(date==d)
    ep=np.mean((y[j]-yp[j])**2)
    eb=np.mean((y[j]-baseline)**2)
    rows.append((ep,eb))
    print(f"Held-out date {d}: {j.sum()} rows, RMS {np.sqrt(ep):.4f} vs {np.sqrt(eb):.4f} km")
ep,eb=np.mean(rows,axis=0)
print(f"1995+ equal-date-weight test MSE reduction {100*(1-ep/eb):+.2f}%")

_,_,pred=fit(w,year>0)
centered=pred-pred.mean()
within=pred.copy()
for d in np.unique(date):
    j=date==d
    within[j]-=within[j].mean()
print(f"Within-date demeaning retains {100*np.sum(within**2)/np.sum(centered**2):.1f}% of the global fit's predicted squared variation")
