import argparse,json
from pathlib import Path
import numpy as np
import rebound
GM=np.array([132712440041.279419,22031.868551,324858.592,403503.235502,42828.375816,126712764.100000,37940584.841800,5794556.400000,6836527.100580])
ids=['10','1','2','3','4','5','6','7','8']
factor=86400**2/149597870.7**3
AUYD=365.25
data=json.loads(Path(__file__).with_name('initial.json').read_text())
assert data['epoch_tdb_jd']==2456341.5
def vector(s):
 return np.array(data['states'][s])
def sim_make(kind,n,step):
 st=np.stack([vector(s) for s in ids]); gm=GM.copy()
 if kind in ('giants','ias15'):
  st[0]=np.average(st[:5],weights=gm[:5],axis=0);gm[0]=gm[:5].sum()
  use=[0,5,6,7,8]
 else:use=list(range(9))
 q=rebound.Simulation();q.G=GM[0]*factor
 for i in use:
  x,y,z,vx,vy,vz=st[i]
  q.add(m=gm[i]/GM[0],x=x,y=y,z=z,vx=vx,vy=vy,vz=vz)
 C=np.array(data['sbdb_covariance'],dtype=float);mean=np.array(data['sbdb_mean'])
 assert data['sbdb_labels']==['e','q','tp','node','peri','i']
 if n>=0:
  rng=np.random.default_rng(8170434); E=np.concatenate([mean[None,:],rng.multivariate_normal(mean,C,n)],axis=0)
 else:
  L=np.linalg.cholesky(C); base=q.particles[0]
  def bar_a(v):
   e,qp,tp,node,peri,inc=v;a=qp/(1-e);ma=(2456341.5-tp)*np.sqrt(q.G/a**3)
   p=rebound.Particle(simulation=q,m=0,primary=base,a=a,e=e,inc=np.deg2rad(inc),Omega=np.deg2rad(node),omega=np.deg2rad(peri),M=ma)
   delta=vector('10')-st[0]; z=np.array([p.x,p.y,p.z,p.vx,p.vy,p.vz])+delta
   z-=np.average(st[use],axis=0,weights=gm[use])
   return 1/(2/np.linalg.norm(z[:3])-np.dot(z[3:],z[3:])/(q.G*gm[use].sum()/GM[0]))
  h=.001; g=np.array([(bar_a(mean+h*v)-bar_a(mean-h*v))/(2*h) for v in L.T])
  off=L@(3*g/np.linalg.norm(g))
  E=np.array([mean,mean-off,mean+off])
  print('covariance extremal initial barycentric a',list(map(bar_a,E)),flush=True)
  if n==-2:
   v=mean.copy();v[1]+=2.5*(1-v[0]);E=np.r_[E,v[None,:]]
 for e,qp,tp,node,peri,inc in E:
  a=qp/(1-e); ma=(2456341.5-tp)*np.sqrt(q.G/a**3)
  # SBDB osculating covariance is heliocentric. For giant-only, shift
  # from the synthetic central particle to the original Sun vector.
  q.add(m=0,primary=q.particles[0],a=a,e=e,inc=np.deg2rad(inc),Omega=np.deg2rad(node),omega=np.deg2rad(peri),M=ma)
  if len(use)==5:
   p=q.particles[-1];delta=vector('10')-st[0]
   for nm,v in zip(('x','y','z','vx','vy','vz'),delta):setattr(p,nm,getattr(p,nm)+v)
 q.N_active=len(use);q.testparticle_type=0
 q.move_to_com()
 q.integrator='ias15' if kind=='ias15' else 'whfast'
 if kind!='ias15':q.dt=step*AUYD
 return q,len(use)
def main():
 p=argparse.ArgumentParser()
 p.add_argument('name');p.add_argument('kind',choices=['giants','all','ias15']);p.add_argument('step',type=float);p.add_argument('yr',type=int);p.add_argument('draws',type=int);p.add_argument('--sample',type=int,default=100)
 p.add_argument('--sign',type=int,default=1)
 a=p.parse_args(); s,act=sim_make(a.kind,a.draws,a.step);s.dt*=a.sign
 n=s.N-act; years=np.arange(0,a.yr+1,a.sample)*a.sign
 log=np.empty((len(years),n,6),dtype=np.float64);E=s.energy()
 for j,y in enumerate(years):
  s.integrate(y*AUYD,exact_finish_time=1)
  ps=s.particles;center=s.com()
  ne=ps[act-1].orbit(primary=center)
  for i in range(n):
   ob=ps[act+i].orbit(primary=center)
   varpi=ob.Omega+ob.omega
   varpi_n=ne.Omega+ne.omega
   g=3*ob.l-ne.l
   log[j,i]=[ob.a,ob.e,ne.a,g-2*varpi,g-2*ob.Omega,g-varpi-varpi_n]
  if j%1000==0:print(a.name,y,flush=True)
 np.savez_compressed(a.name+'.npz',years=years,log=log)
 phi=(log[:,:,3]+np.pi)%(2*np.pi)-np.pi; ua=np.unwrap(phi,axis=0)
 print('name energy fractional error',a.name,(s.energy()-E)/E,flush=True)
 for i in range(n):
  p=np.rad2deg(ua[:,i]); phi_i=np.sort(np.rad2deg(phi[:,i])%360)
  gap=np.max(np.diff(np.r_[phi_i,phi_i[0]+360])); width=360-gap
  circ=(p.max()-p.min())/360
  print(i,'initial a',round(log[0,i,0],5),'range a',np.round([log[:,i,0].min(),log[:,i,0].max()],4),'width',round(width,3),'turn range',round(circ,4),'center',round(float(np.angle(np.exp(1j*phi[:,i]).mean(),deg=True)),3),flush=True)
if __name__=='__main__':main()
