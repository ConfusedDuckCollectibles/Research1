import os
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from classy import Class
H0=67.32
TCMB=2.7255
OBH=.022383
OCH=.12011
OM=.3158
OR=9.23e-5
OL=1-OM-OR
YHE=.2454
AS0=np.exp(3.0448)*1e-10
ys=YHE/4/(1-YHE)
BASE=dict(h=H0/100,omega_b=OBH,omega_cdm=OCH,A_s=AS0,n_s=.96605,N_ncdm=1,m_ncdm=.06,N_ur=2.0328,YHe=YHE,output='tCl,pCl',l_max_scalars=70)
TBL=np.loadtxt('prob_table.txt')
assert TBL.shape==(3000,28),TBL.shape
def tauquad(z,xe):
    # c*sigmaT*nH0/H0 (H0 in 1/s)
    nH=3*(100000/3.085677581491367e22)**2/(8*np.pi*6.67430e-11)*OBH*(1-YHE)/1.6735575e-27
    a=299792458*6.6524587321e-29*nH/(H0*1000/3.085677581491367e22)
    return np.trapezoid(a*xe*(1+z)**2/np.sqrt(OM*(1+z)**3+OR*(1+z)**4+OL),z)
def cmb(par):
    c=Class()
    c.set(par)
    c.compute()
    tau=c.get_current_derived_parameters(['tau_reio'])['tau_reio']
    cl=c.raw_cl(50)
    c.struct_cleanup()
    c.empty()
    dl=cl['ee']*cl['ell']*(cl['ell']+1)*1e12*TCMB**2/(2*np.pi)
    return tau,dl
def sims(dl):
    idx=np.floor(dl[2:30]/.0001).astype(int)
    if np.any(idx<0) or np.any(idx>=3000):
        return None
    a=TBL[idx,np.arange(28)]
    return [float(a[:5].sum()),float(a[5:17].sum()),float(a[17:].sum()),float(a.sum())]
