"""Reproduce vector and forward-evolution checks, Python 3 + NumPy + SciPy."""
import numpy as np
from math import *
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
import galaxy as g
G=1.3271244e11; c=299792.458; m1=1.414; m2=1.4; mu=G*(m1+m2)
P0=79.08406184; e0=.99238692
a0=(mu*(P0*86400/(2*pi))**2)**(1/3)
si=(.33966*(m1+m2)**2/m2**3)**(1/3)
ci=sqrt(1-si*si); cosi=ci
B=(64/5)*G**3*m1*m2*(m1+m2)/c**5*365.25*86400*1e9
def rhs(_t,y):
 a,e,phi=y; j=1-e*e
 return [B/a**3/j**3.5*(1+73/24*e**2+37/96*e**4),19/12*B/a**4/j**2.5*e*(1+121/304*e**2),
         3*mu**1.5/(c*c*a**2.5*j)*365.25*86400*1e9]
a,e,phase=solve_ivp(rhs,[0,1],[a0,e0,0.],rtol=2e-13,atol=2e-13,method='DOP853').y[:,-1]
def aa(ee):
 return a0*(ee/e0)**(12/19)*(1-e0*e0)/(1-ee*ee)*((1+121/304*ee*ee)/(1+121/304*e0*e0))**(870/2299)
def integ(ee,idx):
 return quad(lambda q:(1 if idx==1 else rhs(0,(aa(q),q,0))[idx])/rhs(0,(aa(q),q,0))[1],e0,ee,epsabs=1e-10,epsrel=1e-12)[0]
ee=brentq(lambda q:integ(q,1)-1,e0,.9998,xtol=1e-15)
assert abs(ee-e)<1e-12 and abs(aa(ee)/a-1)<1e-11 and abs(integ(ee,2)-phase)<1e-5
cases=[
 ('tight',.2,-118.,.048688598586247314,1.9749064617884966,-.18365334590862956,-1),
 ('large kick',.2,259.,.059720931541951724,1.8999944542879788,.4152539664174767,1),
 ('wide',.2,-226.,2.4467734850907066,1.8242798718873656,-3.0991668657635323,-1),
 ('large kick',1.3,-201.,.06379772971662785,1.9500125217665305,.316330199147391,-1),
 ('wide',1.3,-143.,1.449859731781508,1.8250189217567316,.25023617338746285,-1)]
for name,d,vr,pp,Mhe,psi,sign in cases:
 pre=G*(m1+Mhe); r=(pre*(pp*86400/(2*pi))**2)**(1/3); l=a*(1-e*e)
 f=sign*acos((l/r-1)/e); theta=remainder(radians(44.018)+pi-phase,2*pi)+f
 line=np.array([si*sin(theta),si*cos(theta),ci])
 v_old=sqrt(pre/r)*np.array([0.,cos(psi),sin(psi)])
 v_new=sqrt(mu/l)*np.array([e*sin(f),1+e*cos(f),0.])
 kick=v_new-v_old
 old1=-Mhe/(m1+Mhe)*v_old
 new2=m1/(m1+Mhe)*v_old+kick
 recoil=(m1*old1+m2*new2)/(m1+m2)
 pos,vel=g.precise(d,vr); pec=vel-g.vcirc(pos)
 # Independent leapfrog comparison; no optimizer call in the verifier.
 xp,vp=g.grid(d,vr,step=.125)
 assert np.linalg.norm(xp-pos)<.008 and np.linalg.norm(vp-vel)<.19
 assert abs(pos[2])<.1 and 4<np.linalg.norm(pos[:2])<15
 # Equal speed and radial component suffice because the node is unmeasured.
 assert abs(np.linalg.norm(pec)-np.linalg.norm(recoil))<.0001
 assert abs(g.n@pec-line@recoil)<.0001
 # Recover initial orbit from energy/angular momentum and run it forward.
 rel=new2-old1; rr=np.array([r,0.,0.]); h=np.cross(rr,rel)
 ab=-mu/(rel@rel-2*mu/r); eb=np.linalg.norm(np.cross(rel,h)/mu-rr/r)
 cf=solve_ivp(lambda t,x:-np.array(rhs(t,x)),[0,1],[ab,eb,0.],method='DOP853',rtol=2e-13,atol=2e-13).y[:,-1]
 period=2*pi*sqrt(cf[0]**3/mu)/86400
 assert abs(period-P0)<1e-6 and abs(cf[1]-e0)<1e-10
 kn=np.linalg.norm(kick)
 assert ({'tight':pp<.1 and 220<kn<350,'large kick':pp<.1 and kn>500,'wide':pp>.2 and kn<500}[name])
 print(f'{name:10s} d={d:.1f} vr={vr:+.0f} km/s, birth z={1000*pos[2]:+.1f} pc, R={hypot(*pos[:2]):.3f} kpc, kick={kn:.2f} km/s, residual radial={abs(g.n@pec-line@recoil):.2g} km/s')
