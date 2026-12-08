import argparse
import numpy as np
from scipy.stats import truncnorm
from act_dr6_spt_lenslike.act_dr6_spt_lenslike import load_data,generic_lnlike
from scipy.linalg import cholesky
names={2:"global k<10",3:"global k<30",4:"global k<100",5:"z>=6",6:"6<=z<=20",7:"6<=z<=20;k>=0.1",8:"global linear",9:"z<6",10:"z>=20"}
parser=argparse.ArgumentParser()
parser.add_argument("theory",choices=["theoryhi4200.npz","theoryweyl.npz"])
args=parser.parse_args()
if args.theory=="theoryweyl.npz": del names[8]
t=np.load(args.theory); cl=np.pad(t["clkk"],(0,1)); ell=np.arange(len(cl)); t=np.pad(t["r"],((0,0),(0,1)))
root="spt_act_likelihood-1.0/act_dr6_spt_lenslike/data/v1.2"
for var in ("act_baseline","act_extended","actplanck_extended","actspt3g_extended","actplanckspt3g_extended"):
    d=load_data(var,ddir=root,lens_only=True,like_corrections=False)
    y=d['data_binned_clkk']; Q=d['cinv']
    W=np.vstack([np.pad(d[k],((0,0),(0,len(cl)-d[k].shape[1]))) for k in ("binmat_act","binmat_planck","binmat_spt") if k in d])
    assert not W[:,-1].any(), "padding is only allowed outside bin-window support"
    a=W@cl
    def chi(s):return (y-s)@Q@(y-s)
    def profile(s):
        ah=(s@Q@y)/(s@Q@s)
        return chi(ah*s),ah
    c0=chi(a); ca,aa=profile(a)
    chk=-2*generic_lnlike(d,ell,cl,ell,*([cl*0]*4))
    assert abs(chk-c0)<1e-7, (chk,c0)
    print(var,"bins",len(a),"base",round(c0,3),"profiled",round(ca,3),"A",round(aa,4),flush=True)
    for i,name in names.items():
        signal=cl*t[i]; v=W@signal; s=a+v
        off=-2*generic_lnlike(d,ell,cl+signal,ell,*([cl*0]*4))
        assert abs(off-chi(s))<1e-7,(off,chi(s))
        curv=v@Q@v
        if curv==0:
            print(name,"identically zero response",flush=True); continue
        bhat=1.15*(v@Q@(y-a))/curv
        bsd=1.15/np.sqrt(curv)
        q=truncnorm.ppf(.95,-bhat/bsd,(10-bhat)/bsd,loc=bhat,scale=bsd)
        pc,pa=profile(s)
        white=cholesky(Q,lower=False)
        assert abs(np.sum((white@(y-s))**2)-off)<1e-7
        print(f"{name:23} dchi {chi(s)-c0:8.3f} profile {pc-ca:8.3f} A {pa:7.4f} bhat {bhat:7.3f} b95 {q:6.3f} SNR {np.sqrt(curv):6.3f} max-response {100*np.max(v/a):6.2f}%",flush=True)
