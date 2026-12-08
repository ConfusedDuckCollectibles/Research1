"""Optional fixed-amplitude Khalil et al. bar-only stress test (no spirals)."""
import numpy as np
from scipy.integrate import solve_ivp
from replay import agama, MODEL_DIR, coords, K, summarize

def main():
    f=MODEL_DIR/'example_mw_potential_khalil25.py'
    src=f.read_text().split('# Create the main (axisymmetric) component')[0]
    d={'__name__':'altbar'}
    exec(compile(src,str(f),'exec'),d)
    a=agama.Potential(*(d[n] for n in ('stellar_disk_params','gas_disk_params','bulge_params','DM_halo_params')))
    omega=-d['Omegab']
    angle=-d['phi_bar']
    scale=np.array([[0,1,1,0,0],[1,1,1,0,0]])
    ab=d['get_bar_potential'](a,scale,d['mpars'],d['R_max'],angle,omega,d['modes'],d['ksi'])
    pot=agama.Potential(a,ab)
    x,v=coords(n=385)
    ic=np.concatenate((x,v/K)).T
    th=np.linspace(0,np.pi,256,endpoint=False)
    R=3.5
    force0=pot.force(np.column_stack((R*np.cos(th),R*np.sin(th),th*0)),t=0)
    qt=np.max(abs(-force0[:,0]*np.sin(th)+force0[:,1]*np.cos(th)))/abs(np.mean(force0[:,0]*np.cos(th)+force0[:,1]*np.sin(th)))
    print('Khalil/Thomas shape, fixed amplitude without spirals:',omega,np.rad2deg(angle),'Q_T',qt,flush=True)
    for model,w in [(pot,omega),(a,0)]:
        Ta,Ya=agama.orbit(potential=model,ic=ic,time=-1000*K,trajsize=2001,accuracy=2e-11,separateTime=True)
        T=np.asarray(Ta[0]);Y=np.stack(Ya)
        ph=np.array([model.potential(Y[:,j,:3],t=t) for j,t in enumerate(T)]).T
        summarize(T,Y,ph,w)
        out=solve_ivp(lambda t,z:np.r_[z[3:],model.force(z[:3],t=t)],(0,T[-1]),ic[0],method='DOP853',rtol=2e-11,atol=2e-11,max_step=.0015,t_eval=T)
        assert out.success
        delta=np.linalg.norm(out.y[:3].T-Y[0,:,:3],axis=1)
        print('independent DOP853 position error first 200 Myr, full:',delta[:401].max(),delta.max(),flush=True)

if __name__=='__main__':
    main()
