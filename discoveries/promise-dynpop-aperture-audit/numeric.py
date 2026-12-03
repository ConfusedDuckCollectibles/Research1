"""Independent spherical mass integration to check matched.py."""
import numpy as np,pandas as pd
from scipy.integrate import quad
from scipy.special import gammainc
from zipfile import ZipFile
from io import BytesIO
from fitsmini import read

R=5.0
A=pd.read_csv('matched.csv')
A=A[(A.r=='5')&(A.logM>10.5)&(A.qual>=2)&(A.r_ifu>=5)]
J=read('SDSSDR17_MaNGA_JAM.fits')
G=J[1][1]
ids={s.strip():i for i,s in enumerate(G['plateifu'].astype('U'))}
Z=ZipFile('SDSSDR17_MaNGA_MGE.zip')
blackholes={}
for line in open('SDSSDR17_MaNGA_gNFW_cyl_Vcirc_ApJS.txt',encoding='latin1').readlines()[33:]:
 try: blackholes[line[:11].strip()]=10**float(line[100:106])
 except ValueError: pass
def radius_mass(s,q,r):
 def f(mu):
  shape=1+mu*mu*(q**-2-1)
  return gammainc(1.5,(r/s)**2*shape/2)/shape**1.5/q
 return quad(f,0,1,epsabs=1e-10,epsrel=1e-10)[0]
err=[]
for row in A.itertuples():
 i=ids[row.id]; m=J[row.model][1][i]; g=G[i]
 mg=np.loadtxt(BytesIO(Z.read(f'SDSSDR17_MaNGA_MGE/MGE/{row.id}.dat')),skiprows=3)
 star=0.
 for L,s,qobs in mg:
  s*=float(g['DA'])*np.pi/.648/1e3
  co=np.cos(np.pi*float(m['inc_deg'])/180)
  q=np.clip(np.sqrt(max(0,qobs*qobs-co*co)/(1-co*co)),.02,1.)
  star+=2*np.pi*L*(1+float(g['z']))**3*10**float(m['log_ML_stellar'])*(s*1e3)**2*qobs*radius_mass(s,q,R)
 gam=float(m['gamma_gNFW']) if row.model>=8 else -1.
 dens=10**float(m['log_rho_s']) / (4 if row.model in (4,5) else 1)
 rs=float(m['rs'])
 halo=4*np.pi*quad(lambda r:r*r*dens*(r/rs)**gam*(.5+.5*r/rs)**(-gam-3),0,R,epsrel=1e-9)[0]
 total=halo+star+blackholes[row.id]
 err.append((abs(halo/total-row.f_j),abs(np.log10(total)-row.logMtot_j)))
err=np.asarray(err)
print(len(err),'independent quadratures; max |fraction error| and |total dex error|',err.max(axis=0))
assert len(err)==72 and err.max()<2e-6
