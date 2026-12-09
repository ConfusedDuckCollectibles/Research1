"""Independent integrations using the SBDB covariance epoch and DE440 states."""
import argparse,json
from pathlib import Path
import numpy as np
import rebound
from scipy.optimize import brentq

GM_SUN=1.32712440041279419e11
AU=149597870.700
DAY=86400.
YEAR=365.25
SOLAR=GM_SUN*DAY**2/AU**3
MASSES=np.array([GM_SUN,22031.868551,324858.592000,398600.435507+4902.800118,
                 42828.375816,126712764.1,37940584.8418,5794556.4,6836527.100580])/GM_SUN
OB=np.deg2rad(84381.448/3600)
RE=np.array([[1,0,0],[0,np.cos(OB),np.sin(OB)],[0,-np.sin(OB),np.cos(OB)]])
def read_input(path):
    data=json.loads(Path(path).read_text())['orbit']
    cov=data['covariance']
    names=['e','q','tp','node','peri','i']
    assert cov['labels']==names
    ea=float(cov['epoch'])
    # No mixing the standard-epoch elements with a different covariance epoch.
    assert cov.get('elements') or float(data['epoch'])==ea
    m={x['label']:float(x['value']) for x in cov.get('elements',data['elements'])}
    return ea,np.array([m[x] for x in names]),np.array(cov['data'],dtype=float)
def states(epoch):
    from jplephem.spk import SPK
    with SPK.open("de440s.bsp") as k:
        assert k[0, 10].start_jd<epoch<k[0,10].end_jd
        st=[]
        for key in [10,*range(1,9)]:
            p,v=k[0,key].compute_and_differentiate(epoch)
            st.append(np.r_[RE@p,RE@v]/AU)
    return np.stack(st)
def solve_kepler(M,e):
    M=(M+np.pi)%(2*np.pi)-np.pi
    return brentq(lambda x:x-e*np.sin(x)-M,-np.pi,np.pi)
def heliocentric(elements,epoch):
    e,q,tp,nn,pp,ii=elements
    a=q/(1-e)
    M=(epoch-tp)*np.sqrt(SOLAR/a**3)
    E=solve_kepler(M,e)
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    o,w,i=np.deg2rad([nn,pp,ii])
    u=np.array([np.cos(o)*np.cos(w)-np.sin(o)*np.sin(w)*np.cos(i),
                np.sin(o)*np.cos(w)+np.cos(o)*np.sin(w)*np.cos(i),np.sin(w)*np.sin(i)])
    v=np.array([-np.cos(o)*np.sin(w)-np.sin(o)*np.cos(w)*np.cos(i),
                -np.sin(o)*np.sin(w)+np.cos(o)*np.cos(w)*np.cos(i),np.cos(w)*np.sin(i)])
    rr=(a*(1-e*e)/(1+e*np.cos(f)))*(np.cos(f)*u+np.sin(f)*v)
    vv=np.sqrt(SOLAR/(a*(1-e*e)))*(-np.sin(f)*u+(e+np.cos(f))*v)
    return np.r_[rr,vv]
def setup(init,els,ep):
    sim=rebound.Simulation();sim.G=SOLAR
    for m,(x,y,z,vx,vy,vz) in zip(MASSES,init):
        sim.add(m=m,x=x,y=y,z=z,vx=vx,vy=vy,vz=vz)
    sim.N_active=9;sim.testparticle_type=0
    for el in els:
        x,y,z,vx,vy,vz=init[0]+heliocentric(el,ep)
        sim.add(m=0,x=x,y=y,z=z,vx=vx,vy=vy,vz=vz)
    sim.move_to_com()
    return sim
def draw(mean,cov,k,seed):
    v=np.sqrt(np.diag(cov))
    c=np.linalg.cholesky(cov/np.outer(v,v))
    return np.vstack([mean,mean+(np.random.default_rng(seed).standard_normal((k,6))@c.T)*v])
def run(init,els,ep,mode,dt,times):
    s=setup(init,els,ep)
    s.integrator=mode
    s.dt=(1 if times[-1]>=0 else -1)*dt
    e0=s.energy()
    rs=[]
    for ti in times:
        s.integrate(ti*YEAR,exact_finish_time=1)
        o=s.orbits(primary=s.particles[0])
        v=o[1]; mercury=o[0]; earth=o[2]
        assert max(mercury.e,earth.e)<1
        rs.append([[(p.l-v.l+np.pi)%(2*np.pi)-np.pi,p.a,p.e,
                    p.a*(1-p.e)-mercury.a*(1+mercury.e),earth.a*(1-earth.e)-p.a*(1+p.e)]
                   for p in o[8:]])
    return np.asarray(rs),abs(s.energy()/e0-1)
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--clones",type=int,default=40)
    ap.add_argument("--years",type=float,default=1000.)
    ap.add_argument("--cadence",type=float,default=.5)
    ap.add_argument("--dt",type=float,default=4.)
    ap.add_argument("--mode",default="mercurius")
    ap.add_argument("--seed",type=int,default=72090)
    ap.add_argument("--direction",type=int,choices=[-1,1],default=1)
    ap.add_argument("--output",required=True)
    a=ap.parse_args()
    e,m,c=read_input(a.name+".json")
    ss=states(e)
    choices=draw(m,c,a.clones,a.seed)
    ts=a.direction*np.linspace(0,a.years,round(a.years/a.cadence)+1)
    r,de=run(ss,choices,e,a.mode,a.dt,ts)
    np.savez_compressed(a.output,time=ts,rows=r,epoch=e,absolute_energy_change=de)
    phase=np.rad2deg(np.unwrap(r[:,:,0],axis=0))
    scope=np.ptp(phase,axis=0)
    print(a.name,a.mode,a.dt,a.direction,a.years,'span nominal/min max',scope[0],float(np.min(scope)),float(np.max(scope)),
          'strict no complete turn',int(np.sum(scope[1:]<360)),a.clones,'energy change',de,flush=True)
