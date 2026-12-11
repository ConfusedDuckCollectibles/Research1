import math
import re
import struct
import os
import numpy as np
from collections import Counter
from itertools import product
from sys import argv
P=argv[1] if len(argv)>1 else 'hetdex.fits'
centres=[(25.435,0),(170,52.5),(226,55)]
rad=math.pi/180
BANDS=[36.,40.,45.,48.,50.,96.8,100.,102.8,108.8,115.3]
W=(1.0,1.5,2.0)
with open(P,'rb') as f: h=f.read(20160)
def val(k):
 return next(x[10:].split('/')[0].strip().strip("'").strip() for i in range(2880,len(h),80) if (x:=h[i:i+80].decode('ascii'))[:8].strip()==k)
off=0; dtype={}
for i in range(1,int(val('TFIELDS'))+1):
 form=val(f'TFORM{i}'); n,t=re.fullmatch(r'(\d*)([AKE])',form).groups(); n=int(n or 1)
 fmt={'A':f'S{n}','K':'>i8','E':'>f4'}[t]
 dtype[val(f'TTYPE{i}')]=(fmt,off); off+=n*{'A':1,'K':8,'E':4}[t]
row=int(val('NAXIS1')); n=int(val('NAXIS2')); assert row==off==203
# Independent implementation below uses hard-coded FITS v1.5 offsets.
assert [dtype[k][1] for k in ('source_id','RA','DEC','z_hetdex','source_type')]==[26,45,49,69,85]
offset=next(i for i in range(2880,len(h),80) if h[i:i+8]==b'END     ')
offset=(offset//2880+1)*2880
assert offset==20160 and os.path.getsize(P)==224896320
xs=np.memmap(P,dtype=np.dtype({'names':list(dtype),'formats':[a[0] for a in dtype.values()],'offsets':[a[1] for a in dtype.values()],'itemsize':row}),mode='r',offset=offset,shape=(n,))
ids=xs['source_id']; ra=xs['RA'].astype(float); dec=xs['DEC'].astype(float); z=xs['z_hetdex'].astype(float)
types=np.char.strip(xs['source_type'])
assert len(np.unique(ids))==n
a=Counter(); b=Counter()
for f,(ra0,d0) in enumerate(centres):
 x=(ra-ra0)*math.cos(d0*rad); y=dec-d0
 for w,t in product(W,(b'oii',b'lae')):
  zmin,zmax=(0,.5) if t==b'oii' else (2.4,3.4)
  k=(abs(x)<=w)&(abs(y)<=w)&(types==t)&(z>=zmin)&(z<=zmax)
  a[f,w,t,0.]=int(k.sum())
  for nu in BANDS:
   a[f,w,t,nu]=int((k&(nu>=26*(1+z))&(nu<=34*(1+z))).sum())
with open(P,'rb') as f:
 f.seek(20160)
 for i in range(n):
  rowdata=f.read(203)
  r,d=struct.unpack_from('>ff',rowdata,45)
  use=[(j,(r-ra0)*math.cos(d0*rad),d-d0) for j,(ra0,d0) in enumerate(centres) if abs(d-d0)<=2.0]
  if not use: continue
  t=rowdata[85:95].strip(b' \x00')
  if t not in (b'oii',b'lae'): continue
  u,=struct.unpack_from('>f',rowdata,69)
  zn,zx=(0,.5) if t==b'oii' else (2.4,3.4)
  if not zn<=u<=zx: continue
  nuids=[0.]+[nu for nu in BANDS if 26+26*u<=nu<=34+34*u]
  for j,x,y in use:
   for w in W:
    if abs(x)<=w and abs(y)<=w:
     for nu in nuids:b[j,w,t,nu]+=1
assert a==b,(a-b,b-a)
print(n,'all source IDs unique; independent parsers agree')
for w in W:
 for t in (b'oii',b'lae'):
  tt={nu:sum(a[j,w,t,nu] for j in range(3)) for nu in [0.]+BANDS}
  print(w,t.decode(),[a[j,w,t,0.] for j in range(3)],tt)
for zh in [2.4,2.6,2.81,3.4]:
 for zl in [0.,.3,.5,1.,1.6]:
  r=(1+zl)/(1+zh)
  # per-tracer response at fixed observed frequency and identical map/column.
  print('forecast', zh,zl,'unit coupling gain',math.sqrt(r),'N for fourfold',256/r**2)

# Fixed angular aperture, comoving column, bandwidth and per-entry flux noise.
# Compare optimal independent-object Fisher signal, not total measured map sensitivity.
from fractions import Fraction
import csv
mass_unit=2*6.62607015e-34*1e9/(1.602176634e-19)*1e3
assert abs(float(Fraction(662607015,1602176634)/50)-mass_unit)<1e-15
print('MAX REST/MASS',[(zmax,34*(1+zmax),34*(1+zmax)*mass_unit) for zmax in (.5,1.6)])
print('CORE REQUIRED Z',96.8/34-1,108.8/34-1)
hc_over_k=6.62607015e-34/1.380649e-23/2.7255*1e9
def weights(rest,zz):
 obs=rest/(1+zz)
 return rest**3/(1+zz)**2 / np.tanh(hc_over_k*obs/2)
def power(rest,zz):
 zz=zz[(26*(1+zz)<=rest)&(rest<=34*(1+zz))]
 u=weights(rest,zz)
 return len(zz),float(u@u)
def crosscheck():
 for rest,zz in product([36.,40.,50.,102.8],[.2,.4,2.55,2.8]):
  m=mass_unit*rest*1e-12 # GeV, since 1 meV = 1e-12 GeV.
  gamma=m**3/(64*math.pi*6.582119569e-25)
  d_comoving=3333.
  d_lum=d_comoving*(1+zz)
  bb=1+2/math.expm1(hc_over_k*rest/(1+zz))
  val=gamma*(d_comoving/d_lum)**2*bb
  units=(mass_unit*1e-12)**3/(64*math.pi*6.582119569e-25)
  assert math.isclose(val/units,weights(rest,np.array([zz]))[0],rel_tol=2e-15)
crosscheck()
def local(w,t,lo,hi):
 sel=np.zeros(n,bool)
 for r0,d0 in centres:
  sel|=(abs((ra-r0)*math.cos(d0*rad))<=w)&(abs(dec-d0)<=w)
 return z[sel&(types==t)&(z>=lo)&(z<=hi)]
def desi(w):
 zs={}
 for i,(r0,d0) in enumerate(centres,1):
  with open(f'desi-{i}.csv') as f:
   rows=csv.DictReader(f)
   assert rows.fieldnames[:4]==['targetid','mean_fiber_ra','mean_fiber_dec','z'],rows.fieldnames
   for row in rows:
    if row['zcat_primary'].lower() not in ('t','true','1') or int(row['zwarn'])!=0:continue
    if row['spectype'].strip()!='GALAXY': continue
    if row['survey'].strip()!='main' or row['program'].strip() not in ('bright','dark'): continue
    x=(float(row['mean_fiber_ra'])-r0)*math.cos(d0*rad); y=float(row['mean_fiber_dec'])-d0
    uz=float(row['z'])
    if abs(x)<=w and abs(y)<=w and 0<=uz<=1.6:
     zs[int(row['targetid'])]=uz
 return np.array(list(zs.values()))
has_desi=all(os.path.exists(f'desi-{i}.csv') and open(f'desi-{i}.csv').read(8).lower()=='targetid' for i in range(1,4))
for w in W:
 high=local(w,b'lae',2.4,3.4)
 low=local(w,b'oii',0,.5)
 if not has_desi: raise RuntimeError('Expected three public DESI query CSVs; run sh desi-query.sh')
 if has_desi:
  dz=desi(w)
  low=np.concatenate((low,dz)) # optimistic: catalog overlaps do not reduce the nominal count
 else: dz=[]
 ref,ih=power(102.8,high)
 def independent(rest,arr):
  out=[]
  for z_ in arr:
   ov=rest/(1+float(z_))
   if 26<=ov<=34:
    s=1+2/math.expm1(hc_over_k*ov)
    out.append((ov**3*(1+float(z_))*s)**2)
  return len(out),math.fsum(out)
 for f_ in (40.,51.,65.,80.,88.4):
  c_,i_=power(f_,low)
  c2_,i2_=independent(f_,low)
  assert c_==c2_ and math.isclose(i_,i2_,rel_tol=3e-15)
 c_,i_=independent(102.8,high)
 assert c_==ref and math.isclose(i_,ih,rel_tol=3e-15)
 choices=[(t/10,*power(t/10,low)) for t in range(260,885)]
 f,nl,il=max(choices,key=lambda x:x[2])
 c_,i_=independent(f,low)
 assert c_==nl and math.isclose(i_,il,rel_tol=3e-15)
 print('FISHER',w,'LAE ref n',ref,'DESI total',len(dz),'low peak GHz',f,'n',nl,'gain in g',(il/ih)**.25,'column factor for fourfold',16*(ih/il)**.5)
