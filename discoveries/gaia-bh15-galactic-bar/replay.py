"""Integrate BH15 in the publicly supplied Sormani and Hunter Galactic potentials."""
import os
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks
from coords import coords, K
import agama
MODEL_DIR=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path('agama-src/py').resolve()
sys.path.insert(0,str(MODEL_DIR))
from example_mw_bar_potential import makePotentialModel
agama.setUnits(length=1,mass=1,velocity=1)
np.seterr(over='ignore')
def load_sormani():
    p=Path('sormani.ini')
    if not p.exists():
        makePotentialModel().export(str(p))
    return (agama.Potential(str(p)),None)
def load_hunter():
    if not Path('MWPotentialHunter24_full.ini').exists():
        # Run only the author functions and constants, not the demo plotting/fitting.
        f=MODEL_DIR/'example_mw_potential_hunter24.py'
        src=f.read_text()
        end=src.index("    # spiral arms go into a separate CylSpline")
        run=src[:end]+(
            "    agama.Potential(pot_mul, pot_cyl_full).export(filename_full)\n"
            "    agama.Potential(pot_mul, pot_cyl_axi).export(filename_axi)\n"
        )
        scope={'__name__':'hunter_model_builder'}
        exec(compile(run,str(f),'exec'),scope)
        scope['makePotentialModel']()
    return (agama.Potential('MWPotentialHunter24_full.ini'),agama.Potential('MWPotentialHunter24_axi.ini'))
def summarize(T,Y,phi,omega):
    X=Y[:,:,:3]; V=Y[:,:,3:]
    L=X[:,:,0]*V[:,:,1]-X[:,:,1]*V[:,:,0]
    J=(V**2).sum(axis=2)*.5+phi-omega*L
    E=np.max(abs((J-J[:,0,None])/J[:,0,None]),axis=1)
    if not np.isfinite(E).all() or np.max(E)>1e-5:
        raise RuntimeError(('Jacobi',np.quantile(E,[.5,.9,1.])))
    r=np.linalg.norm(X,axis=2)
    apo=np.array([np.mean(z[find_peaks(z)[0]]) for z in r])
    peri=np.array([np.mean(z[find_peaks(-z)[0]]) for z in r])
    ecc=(apo-peri)/(apo+peri)
    flip=np.mean(L*L[:,0,None]<0,axis=1)
    d={'apo':apo,'peri':peri,'ecc':ecc,'rmax':r.max(axis=1),'Lzmin':L.min(axis=1),'Lzmax':L.max(axis=1),'flip':flip}
    q=lambda z: ','.join(f'{h:.5g}' for h in np.nanquantile(z[1:],[.16,.5,.84]))
    print(' '.join(f'{k}={v[0]:.5g}[{q(v)}]' for k,v in d.items()),
           'N',len(apo)-1,'fracCross',np.mean(flip[1:]>0),'fracFlip10',np.mean(flip[1:]>.1),
           'apo>6.5',np.mean(apo[1:]>6.5),'maxR>6.5',np.mean(r[1:].max(axis=1)>6.5),
           'maxJac',max(E),flush=True)
    return d
def main(load,name):
    p,axis=load()
    th=np.linspace(0, np.pi,256,endpoint=False)
    R=3.5
    f=p.force(np.column_stack((R*np.cos(th),R*np.sin(th),th*0)))
    print(name,'Q_T(3.5kpc)',np.max(abs(-f[:,0]*np.sin(th)+f[:,1]*np.cos(th)))/abs(np.mean(f[:,0]*np.cos(th)+f[:,1]*np.sin(th))),flush=True)
    x,v=coords(n=385)
    ic=np.concatenate((x,v/K)).T
    for label,omega,angle,model in [('bar',-37.5,-25, p),('bar',-35.,-29.5,p),
                                     ('bar',-39.,-29.5,p),('bar',-42.5,-29.5,p),
                                     *([('axis',0.,0.,axis)] if axis is not None else [])]:
        phi0=np.deg2rad(angle)
        rot=agama.Potential(potential=model,rotation=[[0,phi0],[1,phi0+omega]])
        Ta,Ya=agama.orbit(potential=rot, ic=ic,time=-1000*K,trajsize=2001,accuracy=2e-11,separateTime=True)
        T=np.asarray(Ta[0]);Y=np.stack(Ya)
        assert Y.shape==(385,2001,6)
        ph=np.array([rot.potential(Y[:,j,:3],t=t) for j,t in enumerate(T)]).T
        print(name,label,omega,angle,flush=True)
        summarize(T,Y,ph,omega)
        # Cross-check trajectory 0 at high tolerance using an independently assembled rotating force
        # of the static potential. Close central passages can be chaotic over long times.
        def f(t,y):
            ang=phi0+omega*t
            sn,cs=np.sin(ang),np.cos(ang)
            rotm=np.array([[cs,-sn,0],[sn,cs,0],[0,0,1.]])
            return np.r_[y[3:],rotm@model.force(rotm.T@y[:3])]
        out=solve_ivp(f,(0,T[-1]),ic[0],method='DOP853',rtol=2e-11,atol=2e-11,max_step=.0015,t_eval=T)
        assert out.success
        delta=np.linalg.norm(out.y[:3].T-Y[0,:,:3],axis=1)
        print('independent DOP853 central trajectory positional error kpc:',
              'first 200 Myr',delta[:401].max(),'full',delta.max(),flush=True)
if __name__=='__main__':
    name=sys.argv[2] if len(sys.argv)>2 else 'sormani'
    main(load_sormani if name=='sormani' else load_hunter,name)
