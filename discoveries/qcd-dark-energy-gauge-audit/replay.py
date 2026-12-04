#!/usr/bin/env python3
"""Rebuild the pinned, unmodified CLASS fork and compare its gauge choices.

Usage: python3 replay.py [work-directory]. Requires Git, Make and a C/C++
compiler. Downloads public source only. Outputs text tables and summary.json.
"""
import json
import math
import os
from pathlib import Path
import subprocess
import sys

REPO = "https://github.com/dlehdgk/class_qcd.git"
PIN = "c572138a665530bf0f8d8871f66a51354f3303ce"
BASE = """H0 = 67.74
omega_b = 0.022423
omega_cdm = 0.11957
N_ncdm = 1
m_ncdm = 0.06
N_ur = 2.0328
ln10^{10}A_s = 3.049
n_s = 0.9710
tau_reio = 0.0552
output = tCl,pCl,lCl,mPk,mTk
z_pk = 0, 0.5, 1
write background = yes
overwrite_root = yes
"""
QCD = """Omega_Lambda = 0
Omega_fld = 0
Omega_scf = 0
Omega_qcd = -1
z_qcd = 0.68
Dz_qcd = 0.82
switch_function_qcd = EXP
"""
CPL = """Omega_Lambda = 0
Omega_scf = 0
w0_fld = -0.95
wa_fld = -0.6
use_ppf = yes
"""
NORMAL = """l_max_scalars = 1400
lensing = yes
P_k_max_h/Mpc = 0.30
"""
TIGHT = """l_max_scalars = 250
lensing = no
P_k_max_h/Mpc = 0.15
"""
PRECISION = """tol_perturbations_integration = 5.e-7
perturbations_sampling_stepsize = 0.035
k_step_super = 0.001
"""

def numbers(path):
    return [[float(x) for x in l.split()] for l in path.read_text().splitlines()
            if l.strip() and not l.lstrip().startswith("#")]

def interp(rows, x, value, logarithmic=True):
    vals = [r[0] for r in rows]
    if not (vals[0] <= x <= vals[-1]):
        raise ValueError((x, vals[0], vals[-1]))
    for r, s in zip(rows, rows[1:]):
        if r[0] <= x <= s[0]:
            fn = math.log if logarithmic else float
            t = (fn(x) - fn(r[0])) / (fn(s[0])-fn(r[0]))
            return value(r)*(1-t) + value(s)*t
    return value(rows[-1])

def summarize(folder, model):
    def tables(name):
        return [numbers(folder/f"{model}_{g}__{name}.dat")
                for g in ("synchronous", "newtonian")]
    cl1, cl2 = (dict((int(x[0]),x) for x in rows) for rows in tables("cl"))
    out = {name: {str(l): cl2[l][i]/cl1[l][i]-1 for l in (2,5,10,20,30,50,100,200)}
           for name,i in (("TT",1),("EE",2),("PP",5))}
    for slot,z in enumerate((0,0.5,1),1):
        for name,f in (("pk",lambda r:r[1]),("tk",lambda r:(r[8]+r[9])/2)):
            first, second = tables(f"z{slot}_{name}")
            assert [r[0] for r in first] == [r[0] for r in second]
            ratios = [[r[0],f(s)/f(r)-1] for r,s in zip(first,second)]
            out[f"{name}_z{z}"] = {str(k):interp(ratios,k,lambda r:r[1]) for k in
                (0.0001,0.0003,0.001,0.003,0.01,0.03,0.10)}
    x,y=tables("background")
    out["background_identical"] = x==y
    return out

def main():
    work = Path(sys.argv[1] if len(sys.argv)>1 else "qcd-audit-build").resolve()
    work.mkdir(parents=True,exist_ok=True)
    source = work/"source"
    if not source.exists():
        subprocess.run(["git","clone","--depth","1",REPO,str(source)],check=True)
        subprocess.run(["git","fetch","--depth","1","origin",PIN],cwd=source,check=True)
        subprocess.run(["git","checkout","--detach",PIN],cwd=source,check=True)
    sha=subprocess.check_output(["git","rev-parse","HEAD"],cwd=source,text=True).strip()
    if sha!=PIN:
        raise RuntimeError(f"Expected {PIN}, found {sha}")
    subprocess.run(["make","-j2","class"],cwd=source,check=True)
    exe=source/"class"
    env=dict(os.environ,OMP_NUM_THREADS="2")
    pre=work/"tighter.pre"; pre.write_text(PRECISION)
    result={}
    for mode,modes,param in [("standard",("qcd","lcdm"),NORMAL),
                              ("tight",("qcd","lcdm","cpl"),TIGHT)]:
        folder=work/mode; folder.mkdir(exist_ok=True)
        result[mode]={}
        for model in modes:
            for gauge in ("synchronous","newtonian"):
                name=f"{model}_{gauge}"
                ini=folder/f"{name}.ini"
                ini.write_text(BASE+param+{"qcd":QCD,"cpl":CPL}.get(model,"")+
                               f"gauge = {gauge}\nroot = {folder/name}_\n")
                with (folder/f"{name}.log").open("w") as log:
                    subprocess.run([str(exe),str(ini)]+([str(pre)] if mode=="tight" else []),
                                    check=True,cwd=source,env=env,stdout=log,stderr=subprocess.STDOUT)
            result[mode][model]=summarize(folder,model)
    (work/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    for mode,d in result.items():
        for m,x in d.items():
            print(mode,m,"background identical",x["background_identical"],
                  "TT ell=5",x["TT"]["5"],"lensing ell=50",x["PP"]["50"],
                  "matter k=.01, z=0",x["pk_z0"]["0.01"])
    assert all(x["background_identical"] for d in result.values() for x in d.values())
    assert all(abs(d["qcd"]["TT"]["5"])>0.04 for d in result.values())
    assert all(abs(d["qcd"]["pk_z0"]["0.01"])>0.018 for d in result.values())
    assert all(abs(d["lcdm"]["TT"]["5"])<0.002 for d in result.values())

if __name__=="__main__":
    main()
