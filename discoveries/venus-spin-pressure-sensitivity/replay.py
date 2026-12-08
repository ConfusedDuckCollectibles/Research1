"""Replay two fixed post-steam Venus trajectories with alternate shortwave depth."""
from pathlib import Path
import os,sys,ast,math,warnings,csv
from hashlib import sha256
from tempfile import TemporaryDirectory
os.environ['OPENBLAS_NUM_THREADS']='1'
source=Path(sys.argv[1]).resolve()
root="ded764d32ee12936e36af0c422cd8e3d3c2cf63e"
manifest={
    'model/run_Venus_evolution.py':'0bcf700cb70f70ebd97455b1b959be65373f74192705a822f9fbfad0ca439653',
    'model/venus_run_input':'47245948b9ec2358935602b51b55f290b0d66da5a2cb563600549b1be28fb595',
    'model/input_data/Q_withIT_330.npy':'0332aee7a85dd94f99dbd5a8382f972fca7555744bcee3ac0a6518906e83ea6e',
    'model/input_data/albedo_Yang_matrix.npy':'aebec582bb9963a799ec62e2407a9d70a0a05167303d0ef21e26ade569442cfd',
    'model/input_data/sig_330_Green.npy':'24691385bbe8ebf14b8cbb9de81bfc65ef25be86f6740c1ab3fb679b8f0ad760',
    'sensitivity_tests/ps_0.5bar/venus_run_input':'0a649e7fec31bea33cf05fa169b97f9cfeb6576187c30d34a9d9d5fb842fdc10',
    'sensitivity_tests/ps_4bar/venus_run_input':'a63b533d4e5309d3c50630af1543c91c9d9a068a916085dd87d698951095b89a',
}
for rel,digest in manifest.items():
    if sha256((source/rel).read_bytes()).hexdigest()!=digest:
        raise SystemExit(f"Unexpected release input: {rel}. Use {root}.")
tmp=TemporaryDirectory(prefix='venus-pressure-')
model=source/'model'
staging=Path(tmp.name)
input_data=staging/'input_data'
input_data.mkdir()
for rel in manifest:
    if rel.startswith('model/input_data/'):
        p=Path(rel)
        (input_data/p.name).write_bytes((source/p).read_bytes())
w=staging/'run'
w.mkdir()
os.chdir(w)
rows=(model/'venus_run_input').read_text().split()
def num(s):
    a=ast.parse(s,mode='eval')
    assert all(isinstance(n,(ast.Expression,ast.BinOp,ast.Constant,ast.Mult)) for n in ast.walk(a))
    return str(eval(compile(a,'<parameter>','eval'),{'__builtins__':{}},{}))
sys.argv=['run','0']+[num(y) if '*' in y else y for y in rows]
text=(model/'run_Venus_evolution.py').read_text()
assert text.count('sph_harm')==1  # unused import removed by recent SciPy
prefix=text.split('all_solutions = pd.DataFrame',1)[0].replace('from scipy.special import sph_harm\n','')
g={'__name__':'model','__file__':str(model/'run_Venus_evolution.py')}
with warnings.catch_warnings():
    warnings.filterwarnings('ignore',category=DeprecationWarning)
    exec(compile(prefix,'<published ODE code>','exec'),g)
    from scipy.integrate import solve_ivp
    import numpy as np
    G=g.get
    C=g['C']; tu=g['tau_sw_Venus']; tl=g['tau_lw_Venus']; t_eval=g['t_eval']
    def exact(t0,L,e,tw,ts,p,vis, tol=None, method="BDF"):
        from numpy import radians
        opt={} if tol is None else dict(rtol=tol,atol=tol*1e-3)
        steam=solve_ivp(G('spin_evolution_steam'),(0,t0),[L,e],method=method,max_step=1e8,args=(G('rheo_model'),10),**opt)
        assert steam.success
        start=steam.y[:,-1]
        args=(G('rheo_model'),tw,ts,p,t0,10,10.1)
        onset=G('spinout')(t0,start,*args)
        if onset>=0:
            end=t0
        else:
            hab=solve_ivp(G('spin_evolution_hab'),(t0,4e9),start,method=method,max_step=1e8,args=args,events=G('spinout'),**opt)
            assert hab.success
            end=hab.t[-1]; start=hab.y[:,-1]
        ven=solve_ivp(G('spin_evolution_Venus'),(end,4.6e9),start,method=method,max_step=1e8,args=(G('rheo_model'),p,end,10,10.1,10,vis),**opt)
        assert ven.success
        period=2*np.pi/(ven.y[0,-1]/C*86400)
        return (end-t0)/1e6,period,np.degrees(ven.y[1,-1]),onset
    def original(t0,L,e,tw,ts,p,vis):
        omega,ob,hab,pres=G('run_Venus_evolution')(t0,L,e,tw,ts,p,10,10.1,10,tl,tu,10,vis)
        assert len(omega)==len(t_eval)
        hab_t=t_eval[hab>.1]
        return (np.ptp(hab_t)/1e6 if len(hab_t) else 0),2*np.pi/(omega[-1]*86400),ob[-1]


    w=csv.writer(sys.stdout,delimiter='\t')
    w.writerow('pressure onset day tilt depth method rtol Myr period tilt_final'.split())
    for pbar,t,period,tilt in [(.5,.00137,55,150),(4.,.00137,55,85)]:
        L=C*2*math.pi/(86400*period); p=pbar*1e5; lw=p*G('kappa_lw')/G('g')
        file=source/f"sensitivity_tests/ps_{pbar:g}bar/venus_run_input"
        args=file.read_text().split()
        kappa=float(args[15])
        assert float(args[3])==float(args[4])==pbar
        for k in [p*kappa/G('g'), 2e5*G('kappa_sw')/G('g')]:
            x=(t*1e9,L,math.radians(tilt),lw,k,p,.001)
            try:w.writerow([pbar,t,period,tilt,k,'published-entry','default',*original(*x)])
            except (ValueError,TypeError) as exc:
                raise RuntimeError('Published entry failed') from exc
            for method in ('BDF','Radau'):
                for tol in (1e-5,1e-7):
                    try:w.writerow([pbar,t,period,tilt,k,method,tol,*exact(*x,tol=tol,method=method)[:3]])
                    except (ValueError,TypeError,AssertionError) as exc:
                        raise RuntimeError(f'{method} at {tol} failed') from exc
                    sys.stdout.flush()
