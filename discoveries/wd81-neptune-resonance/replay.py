import json,sys,math
import numpy as np
import rebound
d=json.load(open("fit.json"))["orbit"]["covariance"]
st=json.load(open("states.json"))
gms={10:132712440041.279419,1:22031.868551,2:324858.592000,3:403503.235625,4:42828.375816,5:126712764.100000,6:37940584.841800,7:5794556.400000,8:6836527.100580}
s=rebound.Simulation()
s.G=86400**2/149597870.7**3 # units: AU, day, GM in km^3 s^-2
giants=sys.argv[1].startswith("giants")
for j in ([10,5,6,7,8] if giants else [10,1,2,3,4,5,6,7,8]):
    vec=st[str(j)]
    s.add(m=gms[j],x=vec[0],y=vec[1],z=vec[2],vx=vec[3],vy=vec[4],vz=vec[5])
nplanet=s.N
assert d["labels"]==["e","q","tp","node","peri","i"]
mu=np.array([float(e["value"]) for e in d["elements"]])
C=np.array(d["data"],dtype=float)
z=np.random.default_rng(121212).standard_normal((int(sys.argv[4]),6))
samples=np.vstack([mu,mu+z@np.linalg.cholesky(C).T])
if int(sys.argv[4])==0 and "ext" in sys.argv[1]:
    e,q=mu[:2]
    g=np.array([q/(1-e)**2,1/(1-e),0,0,0,0])
    u=C@g/np.sqrt(g@C@g)
    samples=np.vstack([mu,mu+3*u,mu-3*u])
print("initial a",samples[:,1]/(1-samples[:,0]),flush=True)
for e,q,tp,node,peri,i in samples:
    a=q/(1-e)
    M=(float(d["epoch"])-tp)*math.sqrt(s.G*gms[10]/a**3)
    s.add(m=0,primary=s.particles[0],a=a,e=e,inc=np.deg2rad(i),Omega=np.deg2rad(node),omega=np.deg2rad(peri),M=M)
if '54689012' in st:
    true=np.array(st['54689012'])
    test=s.particles[nplanet]
    check=np.r_[np.array(test.xyz)-true[:3],np.array(test.vxyz)-true[3:]]
    print('epoch direct vector errors AU, AU/d',np.linalg.norm(check[:3]),np.linalg.norm(check[3:]),flush=True)
s.move_to_com()
s.N_active=nplanet
s.integrator='ias15' if "ias" in sys.argv[1] else 'whfast'
s.dt=float(sys.argv[2])*365.25
initial=s.energy()
N=int(sys.argv[3])
rows=[]
for t in np.arange(0,N+1,500 if N>1000000 else 100)*365.25:
    s.integrate(t,exact_finish_time=0)
    p=s.particles
    ne=p[nplanet-1].orbit(primary=p[0])
    a=[]
    for b in range(nplanet,s.N):
        o=p[b].orbit(primary=p[0])
        a.append((o.a,o.e,3*o.l-ne.l-2*o.pomega,3*o.l-ne.l-2*o.Omega,o.omega,o.inc,o.a*(1-o.e)))
    rows.append(a)
rows=np.array(rows)
def min_arc(phi):
    p=np.sort(np.mod(phi,2*np.pi),axis=0)
    end=np.concatenate((p,p[:1]+2*np.pi))
    return np.rad2deg(2*np.pi-np.max(np.diff(end,axis=0),axis=0))
# angular winding, range and minimum occupied circle arc across entire history
for k in (2,3,4):
    ph=rows[:,:,k]
    u=np.unwrap(ph,axis=0)
    w=np.ptp(u,axis=0)/(2*np.pi)
    arc=min_arc(ph)
    print(k,"nominal winding-range, arc",w[0],arc[0],"clone ranges",w.min(),w.max(),arc.min(),arc.max(),flush=True)
    print("all winding ranges:",np.round(w,2))
print("apsidal net drift, degrees",np.rad2deg(np.unwrap(rows[:,:,4],axis=0)[-1]-np.unwrap(rows[:,:,4],axis=0)[0]))
print("semimajor medians",np.median(rows[:,:,0],axis=0))
print("relative endpoint energy error",abs(1-s.energy()/initial))
np.save(f"series-{sys.argv[1]}-{sys.argv[2]}-{N}.npy",rows)

