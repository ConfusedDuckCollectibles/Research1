"""Replay the Arctic March sea-ice like-for-like interval and exact-clone checks."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess as sp
import tempfile
import numpy as np
import pandas as pd

P=ArgumentParser()
P.add_argument("weighting",type=Path)
P.add_argument("proxy_posteriors",type=Path)
P.add_argument("--steps",type=int,default=1600000)
args=P.parse_args()
src,prox=args.weighting,args.proxy_posteriors
phi=[np.loadtxt(next(prox.glob("server_"+k+"_spavar*.txt")))[:,2].mean()*.2
     for k in ("dino","bras")]
def input_data(mode):
    y=pd.read_csv(src/f"proxies_{mode}.csv")
    a,b=[pd.read_excel(src/f"models_{mode}.xlsx",sheet_name=k) for k in ("dino","bras")]
    assert a.model.equals(b.model)
    assert list(a.columns[1:])==list(b.columns[1:])==list(y.Core)
    assert y.lnPbIP.notna().all()
    mask=y.lnPdIP.notna()
    obs=np.r_[y.lnPdIP[mask],y.lnPbIP]
    X=np.r_[a[y.Core[mask]].to_numpy().T,b[y.Core].to_numpy().T]
    variances=np.where(np.arange(len(obs))<mask.sum(),phi[0],phi[1])
    return np.c_[obs,variances,X],a.model.to_list()
hist,models=input_data("historical_1950-1999")
mid,other=input_data("MH")
assert len(models)==len(other)==27
assert [(i,k,v) for i,(k,v) in enumerate(zip(models,other)) if k!=v]==[
    (1,"AWI-ESM-1-REcoM","AWI-ESM-1-1-LR"),(14,"CESM1-CAM5","iCESM1.2"),(20,"MPI-ESM-LR","MPI-ESM-P")]
proj=pd.read_excel(src/"MarchSIE_historical_future.xlsx",sheet_name=None)
keys=("historical","ssp1","ssp2","ssp5")
Y=np.column_stack([proj[k].loc[proj[k].Year.between(*period),models].mean()/1e6
    for k,period in zip(keys,[(1950,1999)]+[(2090,2099)]*3)])
I=np.isfinite(Y)
Z=np.where(I,Y,0.)
X=lambda W:(W@Z)/(W@I)
def width(x,axis=0):
    return np.diff(np.quantile(x,[.025,.975],axis=axis),axis=0)[0]
def summary(p):
    return dict(mean=p.mean(0).tolist(),width=width(p).tolist())
def mixture(W):
    # Integrate member-selection probabilities after dropping the missing member in each scenario.
    weights=W[:,:,None]*I
    weights=(weights/weights.sum(axis=1,keepdims=True)).mean(axis=0)
    out=[]
    for j in range(4):
        s=np.argsort(Y[I[:,j],j]); vals=Y[I[:,j],j][s]; mass=weights[I[:,j],j][s]
        q=vals[np.searchsorted(mass.cumsum(),[.025,.975])]
        out.append(float(q[1]-q[0]))
    return out

with tempfile.TemporaryDirectory(prefix="arctic-ice-") as files:
    exe=Path(files)/"s"
    sp.run(["g++","-std=c++17","-O3",str(Path(__file__).with_name("sampler.cpp")),"-o",str(exe)],check=True)
    def sample(M,alpha=None):
        n=M.shape[1]-2
        srcpath=Path(files)/"inputs"
        with srcpath.open("w") as f:
            print(n,len(M),file=f)
            np.savetxt(f,M)
            if alpha is not None: np.savetxt(f,np.asarray(alpha)[None,:])
        def run(seed):
            cmd=[str(exe),str(seed),str(args.steps)]+(["alpha"] if alpha is not None else [])
            with srcpath.open("rb") as f:
                result=sp.run(cmd,stdin=f,stdout=sp.PIPE,stderr=sp.PIPE,check=True)
            W=np.fromstring(result.stdout.decode(),sep=" ").reshape(-1,n)
            assert max(abs(W.sum(axis=1)-1))<1e-8
            return W
        with ThreadPoolExecutor(max_workers=4) as pool:
            return np.stack(list(pool.map(run,(109,197,357,487))))
    H=sample(hist)
    Hflat=H.reshape(-1,27)
    u,v=Hflat.mean(axis=0),Hflat.var(axis=0)
    alpha=u*np.sum(u*u*(1-u)/v-u)
    assert np.all(alpha>0)
    S=sample(mid,alpha)
    Sf=S.reshape(-1,27)
    j=models.index("IPSL-CM6A-LR")
    C=sample(np.column_stack((hist,hist[:,j+2])))
    Cfold=C[:,:,:27].copy()
    Cfold[:,:,j]+=C[:,:,27]

R=np.random.default_rng(6501)
U=R.dirichlet(np.ones(27),200000)
uniform_discrete=mixture(np.ones((1,27))/27)
per_model_width=np.diff(np.nanquantile(Y,[.025,.975],axis=0),axis=0)[0]
widths=[per_model_width,width(X(U)),width(X(Sf))]
assert np.all(np.abs(X(U).var(0)-np.nanvar(Y,0)/(I.sum(0)+1))<.003)
clone_expected=(Hflat[:,j]@X(Hflat))/Hflat[:,j].sum()
out=dict(scenarios=keys,
    reported_model_members=np.sum(I,axis=0).tolist(),
    member_interpolated_quantile_width=per_model_width.tolist(),
    member_discrete_quantile_width=uniform_discrete,
    unweighted_member_mean=np.nanmean(Y,axis=0).tolist(),
    prior_wmmm=summary(X(U)),
    historical_only_wmmm=summary(X(Hflat)),
    sequential_wmmm=summary(X(Sf)),
    sequential_member_mixture_width=mixture(Sf),
    sequential_chains_means=X(S).mean(axis=1).tolist(),
    clone_name=models[j], clone_reweighted_mean=clone_expected.tolist(),
    clone_direct_mean=X(Cfold).mean(axis=(0,1)).tolist(),
    clone_baseline_mean=X(Hflat).mean(axis=0).tolist(),
    matching_estimand_width_reduction_percent=(100*(1-widths[2]/widths[1])).tolist(),
    raw_to_posterior_width_reduction_percent=(100*(1-widths[2]/widths[0])).tolist())
print(json.dumps(out,indent=2,allow_nan=False))
