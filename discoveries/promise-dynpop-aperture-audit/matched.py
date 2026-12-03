import numpy as np, pandas as pd
from scipy.special import erf, hyp2f1
from scipy.stats import wilcoxon, spearmanr, binomtest
from zipfile import ZipFile
from fitsmini import read
from io import BytesIO
T=pd.read_csv('3.txt',comment='#',sep=r'\s+')
def split(x):return tuple(map(float,x.replace('[',',').strip(']').split(',')))
J=read('SDSSDR17_MaNGA_JAM.fits')
ids=np.char.strip(J[1][1]['plateifu'].astype('U')); ix={k:i for i,k in enumerate(ids)}
para={}
for r in open('SDSSDR17_MaNGA_gNFW_cyl_Vcirc_ApJS.txt',encoding='latin1').readlines()[33:]:
 try: para[r[:11].strip()]=10**float(r[100:106])
 except ValueError: pass
def mhalo(r,ds,rs,g):
 x=np.asarray(r)/rs
 return 4*np.pi*ds*rs**3*2**(g+3)*x**(3+g)/(3+g)*hyp2f1(g+3,g+3,g+4,-x)
def mst(r,mg,inc,da,z,ml):
 y,s,q=mg.T; s=s*da*np.pi/.648
 c=np.cos(np.deg2rad(inc)); sn=np.sin(np.deg2rad(inc)); q0=np.clip(np.sqrt(np.maximum(0,q*q-c*c))/sn,.02,1)
 e=np.sqrt(1-q0*q0)
 h=np.asarray(r)[:,None]*1e3/(np.sqrt(2)*s*q0)
 corr=np.where(e>1e-6, erf(h*e)/np.clip(e,1e-12,None), 2*h/np.sqrt(np.pi))
 return (2*np.pi*y*(1+z)**3*ml*s*s*q*(erf(h)-np.exp(-(h*q0)**2)*corr)).sum(axis=1)
z=ZipFile('SDSSDR17_MaNGA_MGE.zip')
base='SDSSDR17_MaNGA_MGE/MGE/'
out=[]
for _,p in T.iterrows():
 if p['name'] not in ix or p['name'] not in para: continue
 i=ix[p['name']]; x=J[1][1][i]
 if x['Qual']<1: continue
 mg=np.loadtxt(BytesIO(z.read(base+p['name']+'.dat')),skiprows=3)
 r0=float(x['Re_arcsec_MGE']*x['DA']*np.pi/.648/1000)
 rr=[2,5,10,20,r0]
 for hdu in [4,5,8,9]:
  g=J[hdu][1][i]
  if float(g['rs'])<=0: continue
  ds=10**float(g['log_rho_s']); gm=float(g['gamma_gNFW']) if hdu>=8 else -1.
  if hdu<8: ds/=4
  md=mhalo(rr,ds,float(g['rs']),gm)
  ms=mst(rr,mg,g['inc_deg'],x['DA'],x['z'],10**float(g['log_ML_stellar']))
  mt=ms+md+para[p['name']]
  for ii,k in enumerate([2,5,10,20,'Re']):
   pl,plo,phi=split(p[f'logMDM_{k}kpc' if ii<4 else 'logMDM_Re']); pt,ptlo,pthi=split(p[f'logMtot_{k}kpc' if ii<4 else 'logMtot_Re'])
   out.append(dict(id=p['name'],model=hdu,r=k,logM=split(p.logMstar_dyn_30kpc)[0],qual=int(x['Qual']),distance=x['DA'], Re_j=r0,Re_p=p.Re_kpc,r_ifu=x['DA']*np.pi/.648/1000*x['rmax_arcsec'], f_j=md[ii]/mt[ii], f_p=10**(pl-pt), logMdm_j=np.log10(md[ii]),logMdm_p=pl, logMtot_j=np.log10(mt[ii]),logMtot_p=pt, jam_pubdm=float(g['log_Md_Re']), jam_pubst=float(g['log_Ms_Re']),logMst_j=np.log10(ms[ii])))
A=pd.DataFrame(out); A.to_csv('matched.csv',index=False)
b=A[(A.r=='Re')&(A.model==8)]; print('Re checks max and quantiles:', np.quantile(b.logMdm_j-b.jam_pubdm,[0,0.1,.5,.9,1]),np.quantile(b.logMst_j-b.jam_pubst,[0,0.1,.5,.9,1]));print('sizes', A.id.nunique(), b.id.nunique(),sum(abs(b.Re_p/b.Re_j-1)<0.1))
rng=np.random.default_rng(350)
for m in [4,5,8,9]:
 for q in [1,2]:
  for r in [2,5,10,20,'Re']:
   a=A[(A.model==m)&(A.qual>=q)&(A.r==r)&(A.logM>10.5)]
   if r=='Re':a=a[abs(a.Re_p/a.Re_j-1)<.1]
   if len(a)==0:continue
   d=(a.f_p-a.f_j).to_numpy(); boot=np.median(rng.choice(d,(2000,len(d))),axis=1)
   print(m,q,r,len(a),'PROM-JAM med',round(float(np.median(d)),4),np.round(np.quantile(boot,[.025,.975]),3),'delta log totals',round(float(np.median(a.logMtot_p-a.logMtot_j)),3),'positive',sum(d>0),'IFU',sum(a.r_ifu>=float(r) if type(r)==int else a.r_ifu>=a.Re_p))
