exec(open(__import__("pathlib").Path(__file__).with_name("scan.py")).read().split('z=j.zHD_d.to_numpy()')[0])
from scipy.integrate import cumulative_simpson
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
LS=1
zz=np.arange(0,2.450001,0.0001)
def dd(p,z,zh):
 om,w0,wa=p
 E=lambda q:(om*(1+q)**3 + (1-om)*(1+q)**(3*(1+w0+wa))*np.exp(-3*wa*q/(1+q)))**.5
 I=CubicSpline(zz,cumulative_simpson(1/E(zz),x=zz,initial=0))
 dm=I(bzs);dh=1/E(bzs)
 assert bzs.max()<=zz[-1]+1e-12
 db=np.array([dm[i] if v=='DM' else dh[i] if v=='DH' else (dm[i]*dm[i]*dh[i]*bzs[i])**(1/3) for i,v in enumerate(btype)])
 return 5*np.log10((1+zh)*I(z)),db
zb=j.zHD_d.to_numpy();h=j.zHEL_d.to_numpy();lo=j.IDSURVEY.to_numpy()!=10;ya=j.MU_o.to_numpy();yb=j.MU_d.to_numpy()
X=np.column_stack([np.ones(len(j)),lo])
for c in [0,1]:
 L=np.linalg.cholesky(Cs[c]); R=np.linalg.cholesky(cb)
 def fit(y,no,step=False):
  def fun(x):
   ps=[x[0],-1,0] if no else x[:3]
   nu=x[1:] if no else x[3:]
   delta,ba=dd(ps,zb,h)
   return np.concatenate([solve_triangular(L,y-delta-X[:,:2 if step else 1]@nu[1:],lower=True,check_finite=False),solve_triangular(R,bv-nu[0]*ba,lower=True,check_finite=False)])
  low=[.16] if no else [.16,-2.5,-5]; high=[.52] if no else [.52,.2,3]
  init=([.31] if no else [.31,-1,0])+[30,43]+([0] if step else [])
  low=low+[0,-100]+([-2] if step else []);high=high+[100,100]+([2] if step else [])
  re=least_squares(fun,init,bounds=(low,high),ftol=1e-11,gtol=1e-10,xtol=1e-11)
  assert re.success
  return 2*re.cost,re.x
 for a,b in product(range(2),repeat=2):
  y=np.where(lo,yb if a else ya,yb if b else ya)
  z,w=fit(y,True),fit(y,False)
  print('check',a,b,c,z[0]-w[0],z[0],w[0],z[1],w[1],flush=True)
  if a==b==c:
   z,w=fit(y,True,True),fit(y,False,True)
   print('check step',c,z[0]-w[0],z[1],w[1],flush=True)
