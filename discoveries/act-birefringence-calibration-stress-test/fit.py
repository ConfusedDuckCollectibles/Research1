import os, pathlib, re
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import cho_factor,cho_solve,solve_triangular
from astropy.io import fits
from pathlib import Path
deg=np.pi/180.
base=Path('source/dr6_data')
h=fits.open(base/'sacc_files/v1.0/dr6_data.fits',memmap=True)
cov=h['covariance'].data
assert cov.shape==(6840,6840)
names=['pa4_f220','pa5_f090','pa5_f150','pa6_f090','pa6_f150']
mins=np.array([1000,1000,800,1000,600])
v={}; row={}
idx=0
mapping={'cl_00':'TT','cl_0e':'TE','cl_0b':'TB','cl_ee':'EE','cl_eb':'EB','cl_be':'BE','cl_bb':'BB'}
raw=np.concatenate([p.data['value'] for p in h if p.name.startswith('data:')])
for p in h:
 if not p.name.startswith('data:'): continue
 typ=mapping[p.name.split(':')[-1]]
 n=len(p.data)
 for k in range(0,n,57):
  r=p.data[k:k+57]; key=(typ,r[0]['tracer_0'][4:-3],r[0]['tracer_1'][4:-3])
  if typ in ['TE','TB'] and r[0]['tracer_0'].endswith('_s2'): key=(typ,key[2],key[1])
  v[key]=(r['ell'].copy(),r['value'].copy())
  row[key]=np.arange(idx+k,idx+k+57)
  if typ in ['TT','EE','BB'] or typ=='BE':
   alt=(typ if typ!='BE' else 'EB',key[2],key[1]);v[alt]=v[key];row[alt]=row[key]
 idx+=n
assert idx==len(cov)==len(raw)
import ast
source=ast.parse(open('source/binning.py').read())
spec=next(ast.literal_eval(k.value) for k in source.body if isinstance(k,ast.Assign) and any(isinstance(j,ast.Name) and j.id=='sacc_order' for j in k.targets))
for typ, pp in spec.items():
 for t,i0 in pp.items():
  _,a,_,_,b=t.split()
  assert row[typ,a,b][0]==57*i0,(typ,a,b,row[typ,a,b][0],57*i0)

bins=np.loadtxt(base/'binning/binning_50')
cmb=np.loadtxt(base/'best_fits/dr6_lcdm_best_fits/cmb.dat')
col=np.column_stack([cmb[:,6]-cmb[:,9],cmb[:,2]])
assert np.all(cmb[:,0]==np.arange(2,len(cmb)+2))
Y=[];E=[];B=[];pair=[];chan=[];ell=[];const=[]
bin_edges=[]
for s,t in enumerate(['EB','TB']):
 for i,a in enumerate(names):
  for j,b in enumerate(names):
   k=(t,a,b)
   e, d=v[k]; ii=(e>=max(mins[i],mins[j]))&(e<8000)
   for ec,r1,r2,ry in zip(e[ii],row['EE' if s==0 else 'TE',a,b][ii],row['BB',a,b][ii],row[k][ii]):
    lo,hi,_=bins[bins[:,2]==ec].astype(int)[0]
    E.append(r1);B.append(r2);Y.append(ry);ell.append(ec);pair.append([i,j]); chan.append(s); bin_edges.append([lo,hi])
    const.append(2*deg*np.mean(col[lo-2:hi-1,s]))
Y,E,B,pair,chan,ell,const,bin_edges=map(np.array,[Y,E,B,pair,chan,ell,const,bin_edges])
assert len(Y)==1990 and len(set(Y))==len(Y)
y=raw[Y]
X=np.zeros((len(y),5));I=np.arange(len(y)); X[I,pair[:,1]]=2*deg*raw[E];X[I,pair[:,0]]-=2*deg*raw[B]*(chan==0)
trueX=np.zeros_like(X)
for k,(lo,hi) in enumerate(bin_edges):
 i,j=pair[k]; cm=np.mean(cmb[lo-2:hi-1,:],axis=0)
 trueX[k,j]=2*deg*cm[6 if chan[k]==0 else 2]
 if chan[k]==0:trueX[k,i]-=2*deg*cm[9]
assert np.max(np.abs(trueX.sum(axis=1)-const))<1e-14
def covar(sel,angles):
 ys,es,bs=Y[sel],E[sel],B[sel];i,j=pair[sel].T;s=chan[sel]
 a,b=angles[i]*deg,angles[j]*deg
 w1=np.where(s==0,-np.sin(4*b)/(np.cos(4*a)+np.cos(4*b)),-np.tan(2*b))
 w2=np.where(s==0,np.sin(4*a)/(np.cos(4*a)+np.cos(4*b)),0)
 loc=[ys,es,bs];w=[np.ones_like(a),w1,w2]
 C=np.empty((len(ys),len(ys)),dtype=np.float64,order='F')
 for k in range(0,len(ys),192):
  r=slice(k,k+192);sub=np.zeros((len(ys[r]),len(ys)))
  for u in range(3):
   if np.any(w[u][r]):
    for v in range(3):
     if np.any(w[v]):
      sub+=cov[np.ix_(loc[u][r],loc[v])]*w[u][r,None]*w[v][None,:]
  C[r]=sub
 return C

optics=np.array([.09,.09,.09,.11,.11])
dataidx=np.ones(len(y),bool)
trunc=bin_edges[:,1]<=3500
assert np.all(bin_edges[trunc,0]>=500)
f=np.load('templates.npz')
def tpl(j):
 return np.array([np.mean(f['shapes'][j,s,max(lo-500,0):min(hi-499,3001)]) if lo>=500 and hi<=3500 else np.nan for s,(lo,hi) in zip(chan,bin_edges)])
# Verify the figure orientation, physical units, and multipole mapping by exact lowest-mass template.
baseFig=tpl(0)
print('fig-vs-constant measured spectral measure',np.corrcoef(baseFig[trunc],const[trunc])[0,1],
      'regression',np.dot(const[trunc],baseFig[trunc])/np.dot(const[trunc],const[trunc]),'N truncated',sum(trunc),flush=True)
assert np.corrcoef(baseFig[trunc],const[trunc])[0,1]>.9999

def model_fit(sel,design,scommon=0.,sopt=optics,exact=False,hold=None):
 Y0=y[sel];A=design[sel]; p=A.shape[1]; d0=np.zeros(5); prior=np.zeros((p,p))
 if sopt is not None:
  prior[:5,:5]=np.linalg.inv(np.diag(sopt*sopt)+scommon*scommon)
 for _ in range(8 if exact else 1):
  if hold is None: L=cho_factor(covar(sel,d0),lower=True,overwrite_a=True)
  else:L=hold
  az=cho_solve(L,A); yz=cho_solve(L,Y0)
  F=A.T@az+prior; q=A.T@yz
  V=np.linalg.pinv(F,hermitian=True,rcond=1e-12)
  p0=V@q
  # These nested objectives correspond to fixed covariance in each solve; no angle-dependent log determinant.
  r=Y0-A@p0; u=r@cho_solve(L,r); pen=p0@prior@p0
  if np.max(np.abs(p0[:5]-d0))<1e-6: break
  d0=p0[:5]
 return p0,V,u,pen

def res(j,t):
 a,v,s,pen=t; sig=np.sqrt(np.diag(v));print(j,'coeff',np.round(a,7),'sig',np.round(sig,7),'chi2',round(s,7),'prior',round(pen,7),flush=True)
if __name__=='__main__':
 ref=np.column_stack([X,const])
 res('constant/full: nuisance model published',model_fit(dataidx,ref,exact=True))
 for co in [0,.04,.08,.10,.15,.20]:
  res(('absolute full',co),model_fit(dataidx,np.column_stack([trueX,const]),scommon=co))
 for label,mask in [('3500',trunc),('full',dataidx)]:
  L=cho_factor(covar(mask,np.zeros(5)),lower=True,overwrite_a=True)
  models=[('exact constant',np.column_stack([X,const])),('only miscalibration',X)]
  if label=='3500': models += [(str(m),np.column_stack([X,tpl(j)])) for j,m in enumerate(f['log_mass'])]
  for name,d in models:
   for co in (0.,.05,.10,.20,None):
    res((label,name,co),model_fit(mask,d,scommon=co or 0,sopt=optics if co is not None else None,hold=L))
 for typ,nuis in [('pure CMB',trueX),('observed even templates',X)]:
  L=cho_factor(covar(dataidx,np.zeros(5)),lower=True,overwrite_a=True)
  for k in [1200,1800,2400]:
   z=np.column_stack([nuis,const*(ell>=k)])
   res(('shape only',typ,k),model_fit(dataidx,z,scommon=0,sopt=None,hold=L))
