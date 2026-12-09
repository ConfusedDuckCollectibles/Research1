"""Validate the two-branch combined output then atomically route it."""
import argparse, contextlib, gzip, hashlib, os, re, tempfile
from pathlib import Path
from checkpoint58 import locate,hash_data
p=argparse.ArgumentParser()
p.add_argument('source',type=Path);p.add_argument('field',choices=['1','2'])
p.add_argument('lo',type=int);p.add_argument('hi',type=int);p.add_argument('--directory',type=Path,default=Path('.'))
p.add_argument('--gzip',action='store_true')
a=p.parse_args(); assert 0<=a.lo<a.hi<=5601
stem=f'{a.lo:04d}-{a.hi:04d}'
branches=(0,2)
paths={z:locate(a.directory/f'z{z}-f{a.field}',stem) for z in branches}
paths={z:x if x.exists() or not a.gzip else x.with_suffix('.out.gz') for z,x in paths.items()}
for x in paths.values(): x.parent.mkdir(parents=True,exist_ok=True)
temp={}; count=dict.fromkeys(branches,0); footer={}
rx=re.compile(rb'z (\d+) tasks (\d+) frames (\d+) raw (\d+) smooth (\d+)\n')
def temp_digest(x):
    with (gzip.open(x,'rb') if a.gzip else x.open('rb')) as f:return hashlib.file_digest(f,'sha256').hexdigest()
try:
    with contextlib.ExitStack() as s:
        backing={z:s.enter_context(tempfile.NamedTemporaryFile(dir=path.parent,prefix=stem+'-route-',delete=False)) for z,path in paths.items()}
        temp={z:Path(x.name) for z,x in backing.items()}
        f={z:s.enter_context(gzip.GzipFile(filename='',fileobj=h,mode='wb',mtime=0,compresslevel=1))
           if a.gzip else h for z,h in backing.items()}
        with a.source.open('rb') as g:
            for l in g:
                if l.startswith(b'candidate Z '):
                    c,_,zd,body=l.split(maxsplit=3)
                    z=int(zd)
                    assert z in branches and not footer and body.startswith(b'N 58 A ') and len(body.split())==14
                    f[z].write(c+b' '+body)
                    count[z]+=1
                else:
                    rec=rx.fullmatch(l)
                    assert rec is not None
                    z,t,b,r,n=map(int,rec.groups())
                    assert z in branches and z not in footer and t==a.hi-a.lo and b>0 and r>=n==count[z]
                    f[z].write(f'tasks {t} frames {b} raw {r} smooth {n}\n'.encode())
                    footer[z]=1
        assert set(footer)==set(branches)
        if a.gzip:
            for file in f.values():file.close()
        for file in backing.values():
            file.flush();os.fsync(file.fileno())
    for z,x in paths.items():
        if x.exists():
            assert temp_digest(temp[z])==hash_data(x), f'inconsistent retry: {x}'
    for z,x in paths.items():
        if not x.exists():
            assert a.gzip==(x.suffix=='.gz')
            temp[z].replace(x)
finally:
    for x in temp.values():x.unlink(missing_ok=True)
