# Checked against the authors' public repository at commit ded764d32ee12936e36af0c422cd8e3d3c2cf63e.
import argparse, ast, hashlib, itertools, os, pathlib, re, sys, tempfile
import numpy as np

parser=argparse.ArgumentParser()
parser.add_argument("repository",type=pathlib.Path)
args=parser.parse_args()
root=args.repository.resolve()
path=root/"model/run_Venus_evolution.py"
raw=path.read_text()
assert hashlib.sha256(path.read_bytes()).hexdigest()=="0bcf700cb70f70ebd97455b1b959be65373f74192705a822f9fbfad0ca439653"
base=(root/"model/venus_run_input").read_text().split()
assert len(base)==21
taus=[]
for name in ("qsteam_500","qsteam_4000"):
    folder=root/"sensitivity_tests"/name
    assert sorted(p.name for p in folder.iterdir())==["venus_run_input"]
    cfg=(folder/"venus_run_input").read_text().split()
    assert len(cfg)==len(base)
    assert [i+1 for i,(a,b) in enumerate(zip(base,cfg)) if a!=b]==[14,15]
    assert cfg[13]==cfg[14]
    taus.append(float(cfg[13]))

tree=ast.parse(raw)
steam=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="spin_evolution_steam")
assert any(a.arg=="tau_sw_steam" for a in steam.args.args)
assert not any(isinstance(n,ast.Name) and isinstance(n.ctx,ast.Load) and n.id=="tau_sw_steam" for n in ast.walk(steam))
# Confirm all uses of the sampled value in the top-level model are either
# forwarding it to the unused RHS argument or recording it in a row.
loads=[n.lineno for n in ast.walk(tree) if isinstance(n,ast.Name) and isinstance(n.ctx,ast.Load) and n.id=="tau_sw_steam"]
assert len(loads)==4, loads
assert all(any(k in raw.splitlines()[i-1] for k in ("args =", "run_Venus_evolution(", "new_row", "tau^")) for i in loads),loads
assert [float(base[13]),*taus]==[10,1.8,.95]
print("Only differing configuration fields: steam shortwave optical depth min/max.")
print("Field values (baseline, qsteam_500, qsteam_4000):",float(base[13]),*taus)
print("Steam RHS uses that argument zero times.")

# Execute the public functions, not the batch launchers. Adapt only scalar
# extraction to NumPy 2.x; it does not change their equations.
src=raw.split("all_solutions = pd.DataFrame(")[0]
src=src.replace("from scipy.special import sph_harm\n","").replace("import matplotlib.pyplot as plt\n","")
src=src.replace("float(fsolve(modern_Venus_tuning, [0.5], args = ('Andrade', np.nan, np.nan)))",
                "float(fsolve(modern_Venus_tuning, [0.5], args = ('Andrade', np.nan, np.nan))[0])")
src=src.replace("float(interp_albedo([sig_albedo, S]))","float(interp_albedo([sig_albedo, S])[0])")
sys.argv=[str(path),"0"]+[str(eval(x,{"__builtins__":{}})) if re.fullmatch(r"\d+(?:\*\d+)+",x) else x for x in base]
with tempfile.TemporaryDirectory() as tmp:
    wd=pathlib.Path(tmp)
    (wd/"input_data").symlink_to(root/"model/input_data",target_is_directory=True)
    (wd/"run").mkdir(); os.chdir(wd/"run")
    g={}; exec(compile(src,str(path),"exec"),g)
    m=0
    for d,obl,steam_gyr in itertools.product((10,100,250), (30,140), (.1,1.4)):
        ps=2e5;C=g["C"];omega=2*np.pi/(d*86400);L=C*omega;eps=np.radians(obl); t=steam_gyr*1e9
        kw=(t,L,eps,ps*g["kappa_lw"]/g["g"],ps*g["kappa_sw"]/g["g"],ps,100,100.1,100,g["tau_lw_Venus"],g["tau_sw_Venus"])
        results=[g["run_Venus_evolution"](*kw,a,.001) for a in (10,*taus)]
        if any(len(v)!=4600 or not np.isfinite(v).all() for v in results[0]):
            raise RuntimeError(("not a complete trial",d,obl,steam_gyr))
        for comparison in results[1:]:
            for l,r in zip(results[0],comparison):
                assert l.dtype==r.dtype and l.shape==r.shape and l.tobytes()==r.tobytes()
        m+=1
        print("Exact equality, complete trajectory:",d,obl,steam_gyr)
print("Confirmed bit-for-bit (array values):",m,"matched sets of three runs.")
