from pathlib import Path
import re
import numpy as np
def value(line):
    t=line[10:].strip()
    if t.startswith("'"):
        return t[1:t.index("'",1)].strip()
    t=t.split('/')[0].strip()
    if t in ['T','F']:return t=='T'
    try: return int(t)
    except ValueError:
        try:return float(t.replace('D','E'))
        except ValueError:return t
def read(path):
    with open(path,'rb') as f:
        off=0
        while off< Path(path).stat().st_size:
            f.seek(off); cards={}
            done=False
            while not done:
                block=f.read(2880)
                if len(block)!=2880:raise EOFError()
                for i in range(0,2880,80):
                    l=block[i:i+80].decode('ascii'); k=l[:8].strip()
                    if k=='END':done=True;break
                    if l[8:10]=='= ':cards[k]=value(l)
            bo=cards['BITPIX']; shape=tuple(cards[f'NAXIS{j}'] for j in range(cards['NAXIS'],0,-1))
            dat=f.tell()
            bs=0 if not shape else int(np.prod(shape))*abs(bo)//8
            dt={-32:'>f4',-64:'>f8',8:'>u1',16:'>i2',32:'>i4',64:'>i8'}[bo]
            z=np.memmap(path,dtype=dt,mode='r',offset=dat,shape=shape) if shape else None
            yield cards,z
            off=dat+(bs+2879)//2880*2880
def main(root):
    from hashlib import md5
    import json
    import math
    import urllib.request
    root.mkdir(parents=True,exist_ok=True)
    url='https://zenodo.org/api/records/20531681'
    with urllib.request.urlopen(url,timeout=90) as obj: files=json.load(obj)['files']
    files=[f for f in files if f['key']=='G395H_subCube.fits' or f['key'].startswith('13CO_JWST')]
    assert len(files)==10
    for f in files:
        p=root/f['key']
        if not p.exists():
            import shutil
            with urllib.request.urlopen(f['links']['self'],timeout=120) as s, p.with_suffix('.partial').open('wb') as o:
                shutil.copyfileobj(s,o)
            p.with_suffix('.partial').replace(p)
        with p.open('rb') as ff:
            dig=md5()
            for b in iter(lambda: ff.read(1048576),b''): dig.update(b)
        assert dig.hexdigest()==f['checksum'].split(':')[1],p
    H={a.get('EXTNAME'):(a,b) for a,b in read(root/'G395H_subCube.fits')}
    sh,S=H['SCI']; E=H['ERR'][1]
    assert S.shape==(2182,49,59)
    assert all(H[x][1].shape==(3610,49,59) for x in ('ERR','DQ','WMAP'))
    print('On-disk wavelength planes:', {k:H[k][1].shape[0] for k in ('SCI','ERR','DQ','WMAP')})
    dz=sh['CDELT3']*sh.get('PC3_3',1)
    wave=sh['CRVAL3']+(np.arange(len(S))+1-sh['CRPIX3'])*dz
    print(f'SCI wavelength centers: {wave[0]:.12f} to {wave[-1]:.12f} microns')
    asdf=H['ASDF'][1].tobytes().decode('ascii','ignore')
    match=re.search(r'crval3: ([0-9.]+), ctype1: RA---TAN',asdf)
    old_start=float(match.group(1))
    j=(wave[0]-old_start)/dz
    shift=round(j)
    assert abs(j-shift)<1e-8 and shift==1022
    print(f'Original ASDF start {old_start:.12f}, recovered error index offset: {shift}')
    mask=np.isfinite(S)
    for j in (0,shift-1,shift,shift+1):
        e=E[j:j+len(S)]
        bad=np.count_nonzero(mask!=(np.isfinite(e)&(e>0)))
        print(f'Mask mismatches with error offset {j}: {bad:,}')
        if j==shift:assert bad==0
        if j==0:assert bad==492944
    for f in sorted(files,key=lambda f:f['key']):
        if not f['key'].startswith('13CO_JWST'):continue
        with (root/f['key']).open() as inp:
            table=inp.read().split('<DATA>\n',1)[1].split('</DATA>',1)[0].splitlines()
        a=np.loadtxt(table)
        m=a[:,0]>wave[-1]+dz/2
        o=a[m]
        assert len(a)==507 and len(o)==74
        assert np.all(np.isfinite(o)) and np.all(o[:,2]>0)
        # Every in-cube config wavelength maps to a SCI center, not just to the same interval.
        k=(a[~m,0]-wave[0])/dz
        assert np.max(abs(k-np.rint(k)))<1e-7
        print(f'{f["key"]}: {len(o)}/{len(a)} outside SCI; {o[0,0]:.12f}–{o[-1,0]:.12f} microns')
if __name__=='__main__':
    import sys
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'zenodo-inputs'))
