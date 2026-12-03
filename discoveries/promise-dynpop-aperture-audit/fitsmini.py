import re, numpy as np
def read(path):
 raw=open(path,'rb').read();pos=0;out=[]
 while pos<len(raw):
  h={}; start=pos
  while True:
   s=raw[pos:pos+80].decode('ascii');pos+=80
   if s[:8].strip()=='END':break
   if s[8:10]=='= ':
    v=s[10:].strip()
    h[s[:8].strip()]=v.split("'")[1].strip() if v.startswith("'") else v.split('/')[0].strip()
  pos=start+((pos-start+2879)//2880)*2880
  na=int(h['NAXIS']); siz=0
  if na:
   siz=int(np.prod([int(h[f'NAXIS{i}']) for i in range(1,na+1)]))*abs(int(h['BITPIX']))//8+int(h.get('PCOUNT',0))
  tab=None
  if h.get('XTENSION')=='BINTABLE':
   cols=[]
   for i in range(1,int(h['TFIELDS'])+1):
    n,t=re.fullmatch(r'(\d*)([ALBIJKLMED])',h[f'TFORM{i}']).groups();n=int(n or 1);name=h[f'TTYPE{i}']
    d={'A':'S','L':'S','B':'u1','I':'>i2','J':'>i4','K':'>i8','E':'>f4','D':'>f8'}[t]
    if t in 'AL': cols.append((name,d+str(n)))
    elif n==1: cols.append((name,d))
    else: cols.append((name,d,(n,)))
   dt=np.dtype(cols);assert dt.itemsize==int(h['NAXIS1']),(dt.itemsize,h['NAXIS1'])
   tab=np.frombuffer(raw,dtype=dt,count=int(h['NAXIS2']),offset=pos)
  out.append((h,tab));pos+=((siz+2879)//2880)*2880
 return out
if __name__=='__main__':
 for i,(h,t) in enumerate(read('SDSSDR17_MaNGA_JAM.fits')):
  print(i,h.get('EXTNAME'),None if t is None else t.dtype.names)
