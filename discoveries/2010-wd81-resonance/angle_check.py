import numpy as np
from resonance import sim_make,data,vector,ids,GM
def osc(p,c,g):
 r=np.array([p.x-c.x,p.y-c.y,p.z-c.z]);v=np.array([p.vx-c.vx,p.vy-c.vy,p.vz-c.vz])
 h=np.cross(r,v);n=np.cross([0,0,1],h);rv=r@v
 d=np.linalg.norm(r); mu=g*(p.m+c.m)
 a=1/(2/d-v@v/mu); ev=((v@v-mu/d)*r-rv*v)/mu;e=np.linalg.norm(ev)
 om=np.arctan2(n[1],n[0]); ap=np.arctan2(np.cross(n,ev)@h/np.linalg.norm(h),n@ev)
 E=np.arctan2(rv/(e*np.sqrt(mu*a)),(1-d/a)/e);ma=E-e*np.sin(E)
 return ma+ap+om,ap+om,a
def phi(x,y):return (x-y+np.pi)%(2*np.pi)-np.pi
# Compare the independently obtained Horizons state after the same COM shift.
s,n=sim_make('all',0,.015)
p=s.particles[n]
calc=np.array([p.x,p.y,p.z,p.vx,p.vy,p.vz])
horizons=np.array(data['object_check_state'])-np.average(np.stack([vector(i) for i in ids]),axis=0,weights=GM)
err=np.linalg.norm(calc[:3]-horizons[:3])*149597870700
print('initial Cartesian position agreement (metres)',err)
assert err<1.0
for kind,dt,horiz in [('ias15',.25,50000),('all',.015,25000)]:
 s,n=sim_make(kind,0,dt)
 q=[]; eps=0
 for y in range(0,horiz+1,75):
  s.integrate(y*365.25,exact_finish_time=1)
  p=s.particles;c=s.com()
  k,va,aa=osc(p[n],c,s.G);ne,_,_=osc(p[n-1],c,s.G)
  z=phi(3*k-ne-2*va,0)
  t=p[n].orbit(primary=c);m=p[n-1].orbit(primary=c)
  eps=max(eps,abs(phi(z,3*t.l-m.l-2*(t.Omega+t.omega))))
  q.append(float(np.rad2deg(z)))
 print(kind,'years',horiz,'range deg',min(q),max(q),'wrapped angle disagreement rad',eps)
 assert eps<5e-11 and np.ptp(q)<130 and min(q)>0 and max(q)<180
