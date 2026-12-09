"""Independent sector 92 check using public QLP DET_FLUX and a fixed trapezoid."""
from pathlib import Path
from hashlib import sha256
import numpy as np

f=Path('qlp-mast.fits')
p=f.read_bytes()
assert sha256(p).hexdigest()=='8fe82dce4861cea5fbe8b1287f4126a833ff850d4c17ce96924199a40f59604d'

def header(offset):
    out={}
    while True:
        s=p[offset:offset+80].decode('ascii')
        offset+=80
        if s[:8].strip()=='END': return out, (offset+2879)//2880*2880
        if s[8:10]=='= ':
            out[s[:8].strip()]=s[10:].split('/')[0].strip().strip("'").strip()
h,i=header(0)
assert (h['TICID'],h['SECTOR'],h['NAXIS'])==('9066956','92','0')
h,i=header(i)
assert (h['XTENSION'],h['TIMESYS'],h['BJDREFI'])==('BINTABLE','TDB','2457000')
types={'D':'>f8','E':'>f4','J':'>i4'}
dt=np.dtype([(h['TTYPE'+str(k)],types[h['TFORM'+str(k)]]) for k in range(1,int(h['TFIELDS'])+1)])
assert dt.itemsize==int(h['NAXIS1'])
d=np.frombuffer(p,dtype=dt,count=int(h['NAXIS2']),offset=i)
valid=(d['QUALITY']==0)&np.isfinite(d['DET_FLUX'])&np.isfinite(d['DET_FLUX_ERR'])&(d['DET_FLUX_ERR']>0)
t=d['TIME'][valid];y=d['DET_FLUX'][valid];e=d['DET_FLUX_ERR'][valid]
P,T0=0.71344772,2829.667388
T14,T23=0.726/24,0.570/24
E=np.rint((t-T0)/P).astype(int)
delta=t-T0-P*E
exp=float(h['TIMEDEL'])
def template(t):
    offsets=((np.arange(15)+.5)/15-.5)*exp
    t=t[:,None]+offsets
    return np.mean(np.clip((T14/2-abs(t))/((T14-T23)/2),0,1),axis=1)

def get_windows(y):
    out=[]
    for n in sorted(set(E)):
        ok=(E==n)&(abs(delta)<3.5*T14)
        x,yy,err=delta[ok],y[ok].astype(float),e[ok].astype(float)
        if sum(abs(x)<T14/2)<6 or sum(x<-T14)<5 or sum(x>T14)<5:continue
        Z=np.column_stack([np.ones(len(x)),x]) / err[:,None]
        Q,_=np.linalg.qr(Z)
        proj=lambda v,Q=Q:v-Q@(Q.T@v)
        out.append((n,x,yy,err,proj,proj(yy/err)))
    return out

def sums(windows,shift):
    numerator=information=0
    for n,x,yy,err,proj,res in windows:
        z=proj(-template(x-shift)/err)
        numerator+=z@res
        information+=z@z
    return numerator,information

for name in ('DET_FLUX','DET_FLUX_SML','DET_FLUX_LAG'):
    y=d[name][valid]
    ok=np.isfinite(y)
    if not np.all(ok): continue
    window=get_windows(y)
    shifts=np.linspace(-.009,.009,217)
    grid=np.array([sums(window,x) for x in shifts])
    idx=np.argmax(grid[:,0]**2/grid[:,1]*(grid[:,0]>0))
    num,info=grid[idx]
    nominal,ni=sums(window,0)
    rawchi=sum(w[-1]@w[-1] for w in window) - num*num/info
    dof=sum(len(w[1])-2 for w in window)-2
    scale=np.sqrt(rawchi/dof)
    print(f"{name}: {len(window)} full windows; depth {num/info*1e6:.1f} ppm; shift {shifts[idx]*1440:+.3f} min; diagonal-data S/N {num/np.sqrt(info):.2f}; residual-rescaled S/N {num/np.sqrt(info)/scale:.2f}; fixed-epoch depth {nominal/ni*1e6:.1f} ppm")
    if name=='DET_FLUX':
        candidates=[]
        terms = [sums([w],0) for w in window]
        n0,i0 = sum(a for a,b in terms),sum(b for a,b in terms)
        loo=[(n0-a)/(i0-b)*1e6 for a,b in terms]
        print(f"Fixed-epoch leave-one-window-out depths: {min(loo):.1f} to {max(loo):.1f} ppm")
        for w in window:
            n,I=sums([w],0)
            candidates.append((float(n/np.sqrt(I)),int(w[0])))
        print("Largest nominal fixed-epoch single-event scores:",sorted(candidates,reverse=True)[:4])
