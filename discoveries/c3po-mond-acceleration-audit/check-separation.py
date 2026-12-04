"""Replay only the data-prep functions of the pinned public repository.
No inference packages and no sampling."""
import ast, hashlib, pathlib, sys, numpy as np, pandas as pd
PIN="https://raw.githubusercontent.com/seratsaad/wb3d-mond/677a87b522ea9ff2319b1ee195c74625bcc3dd90"
CODE_HASH="e29194160db2f1efbd1b90142a92fac29c9443a48c9d2cca77378b2e52702db8"
DATA_HASH="a8e11e16ef33f01b90bd95bc6f323c03d57334d092d809811be3b10b8d46c64c"
def audit(code,table):
    assert hashlib.sha256(pathlib.Path(code).read_bytes()).hexdigest()==CODE_HASH
    assert hashlib.sha256(pathlib.Path(table).read_bytes()).hexdigest()==DATA_HASH
    tree=ast.parse(pathlib.Path(code).read_text())
    nms={"AU","PC_TO_M","G","M_sun","K_PM"}
    safe=[n for n in tree.body if (isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id in nms and isinstance(n.value,ast.Constant)) or (isinstance(n,ast.FunctionDef) and n.name in {"compute_vtilde","prepare_data"})]
    exec(compile(ast.Module(body=safe,type_ignores=[]),"<pinned audit>",'exec'),env:={"np":np,"pd":pd})
    prep=env["prepare_data"](table)
    raw=pd.read_csv(table); good=env["compute_vtilde"](raw.dropna(subset=["mass_flame_a","mass_flame_b"]))
    rad=np.pi/180.
    ar,br=good["ra_a"].to_numpy()*rad,good["ra_b"].to_numpy()*rad
    ad,bd=good["dec_a"].to_numpy()*rad,good["dec_b"].to_numpy()*rad
    # Independent exact angle via tangent triad, not author's tangent-plane approximation.
    basis=lambda r,d: np.array([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]).T
    a,b=basis(ar,ad),basis(br,bd)
    th=np.arctan2(np.linalg.norm(np.cross(a,b),axis=1),np.einsum('ij,ij->i',a,b))
    pa,pb=good.parallax_a.to_numpy(),good.parallax_b.to_numpy()
    da,db=1000./pa,1000./pb
    d=(da+db)/2
    s=th*d*env["PC_TO_M"]
    aerr,berr=1000*good.parallax_error_a.to_numpy()/pa**2,1000*good.parallax_error_b.to_numpy()/pb**2
    exactprop=th*np.hypot(aerr,berr)/2*env["PC_TO_M"]
    # Triangle-inequality upper on first-order standard deviation; conservative absolute sum handles unknown covariance.
    # Gaia RA errors are alpha* (=cos decl. scaled). Latitude + longitude directional perturbations summed.
    asig=good[["ra_error_a","dec_error_a","ra_error_b","dec_error_b"]].to_numpy().sum(axis=1)*rad/3.6e6
    anycov_upper=(th*(aerr+berr)/2+d*asig)*env["PC_TO_M"]
    corr=np.maximum(.05*s,exactprop)
    rr=prep.r_err.to_numpy()/prep.r_obs.to_numpy()
    multiplier=prep.r_err.to_numpy()/corr
    print("cut rows",len(prep),"published sep approximation max relative error",np.max(np.abs(s/prep.r_obs.to_numpy()-1)))
    print("median, min, max sigma published/r_obs",np.median(rr),rr.min(),rr.max())
    print("median, min, max published sigma / corrected sigma",np.median(multiplier),multiplier.min(),multiplier.max())
    print("max corrected propagation/s",np.max(exactprop/s),"max conservative first-order /s",np.max(anycov_upper/s))
    print("doubling separation: negative-log-likelihood loss (max, median, min)",*(np.array([min(rr),np.median(rr),max(rr)])**-2/2))
    print("likelihood loss corrected",.5/.05**2)
    assert len(prep)==57 and np.allclose(prep.r_err.to_numpy(),np.hypot(aerr,berr)/2*env["PC_TO_M"])
    assert (anycov_upper<.05*s).all() and (rr>1).all()
    # Separate inexact fixed scaling: compare effective distance sigma relative to correct parallax-only propagation.
    print("omitted factor inverse theta range",np.min(1/th),np.max(1/th))
if __name__=="__main__":audit(*sys.argv[1:])
