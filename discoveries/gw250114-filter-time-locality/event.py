"""Replay the fixed published three-QNM filter on the released H1 NRSur display waveform."""
import h5py
from time_domain import *
from scipy.optimize import differential_evolution
def fit(t,y,sta,end):
 k=(t>=sta)&(t<=end)
 u=t[k]-sta; z=y[k]
 def err(ab):
  a,b=ab
  e=np.exp(-b*u)
  X=np.array([e*np.cos(a*u),e*np.sin(a*u)]).T
  d=z-X@np.linalg.lstsq(X,z,rcond=None)[0]
  return np.linalg.norm(d)/np.linalg.norm(z)
 r=differential_evolution(err,[(.2,.72),(.02,.33)],tol=1e-10,seed=71)
 return tuple(round(float(v), 10) for v in (*r.x,r.fun))
def main():
 with h5py.File('posterior.h5') as f:
  d=f['bilby-NRSur7dq4_prod-reweighted']['posterior_samples']
  i=np.argmax(d['log_likelihood']+d['log_prior'])
  Mf,a=d['final_mass'][i],d['final_spin'][i]
 mu=Mf*4.925490947641267e-6
 raw=np.loadtxt('NRSur_original_colored.txt')
 trace=np.loadtxt('NRSur_filtered_colored.txt')
 t=raw[0]/mu; y=raw[1]
 exact_shift=np.median(trace[0]-raw[0])/mu
 p=np.asarray([qnm.modes_cache(s=-2,l=2,m=2,n=n)(a=a)[0] for n in range(3)])
 w=np.r_[p,-p.conjugate()]
 pred=tau(0,w)
 print('mass spin mu predicted_shift trace_shift',Mf,a,mu,pred,exact_shift,flush=True)
 for name,h in [('fourfold-interpolated', (t[1]-t[0])/4),('eightfold-interpolated',(t[1]-t[0])/8)]:
  g=np.arange(t[0],t[-1],h)
  yy=CubicSpline(t,y)(g)
  tC=trace[0]/mu
  # Select cropped interval around defined strain peak, not align on the residual.
  mon=(tC>=-12)&(tC<=28)
  f,Y,_=filt(g,yy,w,4)
  fr=CubicSpline(g+pred,ifft(Y)[:len(g)].real)(tC)
  tr=CubicSpline(g+pred,tfilt(g,yy,w).real)(tC)
  vv=trace[1]
  nr=lambda r:np.linalg.norm(r[mon])/np.linalg.norm(vv[mon])
  print(name,'peak replay error FFT, TD, between',nr(fr-vv),nr(tr-vv),nr(fr-tr),flush=True)
  W=(tC>=-7.5)&(tC<=7.5)
  r0=np.linalg.norm(tr[W])
  for cut in [0,5,10,20,30]:
   for half in [1,2,4]:
    s=np.clip((g-cut+half)/(2*half),0,1)
    yz=yy*s*s*(3-2*s)
    ff,YY,_=filt(g,yz,w,4)
    later=CubicSpline(g+pred,ifft(YY)[:len(g)].real)(tC)
    late=CubicSpline(g+pred,tfilt(g,yz,w).real)(tC)
    fail=np.linalg.norm((later-late)[W])/r0
    removal=np.linalg.norm(late[W])/r0
    print(name,cut,half,f'rel_L2_change={removal:.6f} between={fail:.6f}',flush=True)
    if cut in [5,10,20] and half==2:
     for scale in [-1.,0.,.1]:
      print('fit',cut,scale,fit(tC,tr+scale*late,-7,40),flush=True)
if __name__=='__main__':main()
