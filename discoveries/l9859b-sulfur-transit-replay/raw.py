import numpy as np, sys, re, mmap, os, warnings
def table_layout(h):
 d={'J':'>i4','D':'>f8','E':'>f4','K':'>i8','B':'u1','I':'>i2'}
 names=[]; fmts=[]; offsets=[]; sz=0
 for k in range(1,int(h['TFIELDS'])+1):
   n,t=re.fullmatch(r'(\d*)([A-Z])',h[f'TFORM{k}']).groups()
   n=int(n or 1); dt=d[t]; offsets.append(sz)
   names.append(h[f'TTYPE{k}']); fmts.append((dt,(n,)) if n>1 else dt); sz+=np.dtype(dt).itemsize*n
 assert sz==int(h['NAXIS1'])
 return np.dtype(dict(names=names,formats=fmts,offsets=offsets,itemsize=sz))
def run(path):
 ext=[]; size=os.path.getsize(path)
 with open(path,'rb') as f:
  p=0
  while p<size:
   d={}; f.seek(p); end=False
   while not end:
    buf=f.read(2880)
    if len(buf)!=2880:break
    for i in range(0,2880,80):
     c=buf[i:i+80].decode('ascii'); k=c[:8].strip()
     if k=='END': end=True; break
     if c[8:10]=='= ': d[k]=c[10:].split('/')[0].strip().strip("'").strip()
   if not end: break
   offset=f.tell()
   n=np.prod([int(d[f'NAXIS{i}']) for i in range(1,int(d['NAXIS'])+1)],dtype=np.int64) if int(d['NAXIS']) else 0
   pn=(n*abs(int(d['BITPIX']))//8+int(d.get('PCOUNT',0))+2879)//2880
   print(path,p,offset,d.get('EXTNAME'),d.get('EXTVER'),d.get('NAXIS1'),d.get('NAXIS2'), flush=True)
   if d.get('EXTNAME')=='EXTRACT1D':
    dt=table_layout(d); num=min((size-offset)//dt.itemsize,int(d['NAXIS2']))
    z=np.memmap(path,mode='r',dtype=dt,offset=offset,shape=(num,))
    a={k:np.array(z[k]) for k in ('INT_NUM','TDB-MID','WAVELENGTH','FLUX','DQ')}
    ext.append(a)
    if num:
     print(' ID',a['INT_NUM'][[0,-1]],'time',a['TDB-MID'][[0,-1]],'wl',np.nanmin(a['WAVELENGTH']),np.nanmax(a['WAVELENGTH']), 'flux median',np.nanmedian(a['FLUX']),flush=True)
   p=offset+pn*2880
 return ext
if __name__=='__main__':
 for p in sys.argv[1:]:
  a=run(p)
  for i,d in enumerate(a):np.savez(p+'.%s.npz'%i,**d)
