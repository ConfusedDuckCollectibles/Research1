from scipy.optimize import least_squares, minimize_scalar
import numpy as np
# Chakraborty et al. Table 1. Positive and negative errors as printed.
rows=np.array([
[-2,60690.63,.10,.10],[0,60709.36,.10,.10],[1,60719.23,.10,.10],[2,60729.32,.10,.10],[3,60739.35,.10,.10],
[4,60749.94,.10,.10],[5,60760.46,.10,.10],[6,60770.71,.10,.10],[7,60781,.10,.10],[8,60791.46,.10,.10],
[9,60802.32,.10,.10],[10,60813.09,.10,.10],[11,60824.27,.10,.10],[12,60835.38,.11,.11],[13,60846.83,.17,.24],
[14,60857.78,.14,.12],[15,60869.51,.10,.10],[16,60881.64,.10,.10],[17,60894.43,.11,.11],[18,60906.71,.12,.13],
[27,61024.83,1.08,.10],[28,61038.33,.14,.13],[30,61067.48,.22,.19]])
x,y,lo,hi=rows.T;y=y-60709
def nmod(x,theta,exact):
 t,P,d=theta[:3]
 v=t+P*(np.expm1(d*x)/d if exact else x+d*x**2/2)
 if len(theta)>3:
  h=2*np.pi*x/theta[5]
  v=v+theta[3]*np.sin(h)+theta[4]*np.cos(h)
 return v
def opt(xx,yy,lo,hi,exact,extra,mode):
 def err(p):
  z=nmod(xx,p,exact)-yy
  u=np.where(z>=0,hi,lo) if mode=='asym' else (hi+lo)/2 if mode=='avg' else np.ones_like(z)
  return z/u
 params=[[1.,9.5,.0167]] if not extra else [[1.,9.5,.0167,0.,0.,a] for a in np.linspace(9,28,25)]
 lower=([-20,5,.00001]+([-4,-4,8] if extra else []))
 upper=([20,15,.045]+([4,4,32] if extra else []))
 return min((least_squares(err,a,bounds=(lower,upper),xtol=1e-12,ftol=1e-12,gtol=1e-12) for a in params),key=lambda r:r.cost)

def profile(d, exact, mode):
 # Independent semilinear fit: for fixed derivative, solve epoch and baseline
 # period by linear least squares. Asymmetric weights are reselected by sign.
 k=x if not exact else np.expm1(x*d)/d
 if not exact:k=x+d*x*x/2
 X=np.stack((np.ones_like(x),k),axis=1)
 w=(lo+hi)/2 if mode in ('asym','avg') else np.ones_like(x)
 p=np.zeros(2)
 for i in range(50):
  q=np.linalg.lstsq(X/w[:,None],y/w,rcond=None)[0]
  err=X@q-y
  if max(abs(q-p))<1e-12:break
  p=q
  if mode=='asym':w=np.where(err>=0,hi,lo)
 return sum((err/w)**2),(q[0],q[1],d)
diff=[]
for mode in ('asym','avg','equal'):
 for extra in (False,True):
  M=[]
  for exact in (False,True):
   f=opt(x,y,lo,hi,exact,extra,mode)
   z=nmod(x,f.x,exact)-y
   if not extra:
    g=np.linspace(.005,.025,401)
    k=int(np.argmin([profile(d,exact,mode)[0] for d in g]))
    t=minimize_scalar(lambda q:profile(q,exact,mode)[0],method='bounded',
                      bounds=(g[k-1],g[k+1]),options={'xatol':1e-13})
    assert abs(t.x-f.x[2])<5e-7 and abs(t.fun-2*f.cost)<.0001
   print(mode, 'with-sine' if extra else 'no-sine', 'exact' if exact else 'quadratic',
         "P0 %.6f"%f.x[1],"slope %.7f"%f.x[2],"weighted loss %.4f"%(2*f.cost),
         "RMS %.4f d"%np.sqrt(np.mean(z*z)))
   M.append(f.x)
  assert M[1][2]<M[0][2] and M[1][2]>0
  gap=[]
  for e in (30,40,50,100):
   v=np.array([e])
   gap.append(float(nmod(v,M[1],True)[0]-nmod(v,M[0],False)[0]))
  print('refit exact minus quadratic, cycle 30/40/50/100 in d:',np.round(gap,4))
  diff.append(gap[2])
assert 16.7 < min(diff) < 17.1 and 18.6 < max(diff) < 18.8
same=[1.02,9.5,.0167]
v=np.array([18,27,30,50,100])
literal=nmod(v,same,True)-nmod(v,same,False)
print('same parameters, cycle 18/27/30/50/100 in d:',np.round(literal,5))
assert abs(literal[2]-13.5789226204)<1e-7
