from pathlib import Path
from re import fullmatch
import numpy as np

def memfits(path):
    with open(path,'rb') as f:
        def header():
            out={}
            while True:
                b=f.read(2880)
                if len(b)!=2880:raise ValueError('missing FITS header')
                a=[b[i:i+80].decode('ascii') for i in range(0,2880,80)]
                for x in a:
                    k=x[:8].strip()
                    if k=='END':return out
                    if x[8:10]=='= ':
                        v=x[10:].strip()
                        out[k]=v[1:v.index("'",1)].strip() if v.startswith("'") else v.split('/',1)[0].strip()
        assert header()['NAXIS']=='0'
        h=header(); start=f.tell()
    fields=[]
    code={'L':'S1','A':'S1','B':'>u1','I':'>i2','J':'>i4','K':'>i8','E':'>f4','D':'>f8'}
    for j in range(1,int(h['TFIELDS'])+1):
        g=fullmatch(r'(\d*)([A-Z])',h['TFORM'+str(j)])
        dim=int(g[1] or 1); c=g[2]
        shape=() if dim==1 else (dim,)
        if c=='A':code['A']=f'S{dim}';shape=()
        fields.append((h['TTYPE'+str(j)],code[c],shape))
    dtype=np.dtype(fields)
    assert dtype.itemsize==int(h['NAXIS1']),dtype
    assert Path(path).stat().st_size>=start+int(h['NAXIS1'])*int(h['NAXIS2'])
    return np.memmap(path,dtype,offset=start,shape=(int(h['NAXIS2']),),mode='r')

if __name__=='__main__':
    p=memfits('uds-catalog.fits')
    for RA,DEC in [(34.508456,-5.199438),(34.429618,-5.112296)]:
        dr=np.hypot((p['ra']-RA)*np.cos(DEC*np.pi/180),p['dec']-DEC)*3600
        idx=np.argsort(dr)[:5]
        print('target',RA,DEC)
        for i in idx: print(i,int(p[i]['id']),p[i]['ra'],p[i]['dec'],float(dr[i]))
        i=idx[0]; row=p[i]
        if dr[i]<.6:
            for nm in p.dtype.names:
                if nm.startswith('f_f'):
                    f,e=row[nm],row['e'+nm[1:]]
                    print(nm,f,e,f/e if e>0 else 'NA')
            print([ (k,str(row[k])) for k in p.dtype.names if k.startswith(('use','flag','flux_radius'))])
