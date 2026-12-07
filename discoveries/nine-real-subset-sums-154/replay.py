"""Independently regenerate necessary rows, then replay exact cap-154 shards."""
from pathlib import Path
from hashlib import sha256
import argparse
import contextlib
import multiprocessing as mp
import sys
import traceback
if not __debug__:
    sys.exit("Run with assertions enabled (no python -O or PYTHONOPTIMIZE).")
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--integer', action='store_true', help='use exact common-denominator integer checks')
parser.add_argument('--native-kernel', action='store_true', help='enable the optional exact C++ row kernel')
parser.add_argument('--jobs', type=int, default=4, help='number of parallel certificate workers')
parser.add_argument('--source', default='transcripts', help='folder containing the complete certificate set')
parser.add_argument('--resume', action='store_true',
                    help='trust matching success logs from a previous local run, rather than recomputing those shards')
args=parser.parse_args()
if args.jobs < 1:
    parser.error('--jobs must be positive')
base=Path(__file__).resolve().parent
SHARD_COUNT=201
todo={}
for i in range(SHARD_COUNT):
    p=base/args.source/f'root-{i}.jsonl'
    if p.is_file():
        with p.open('rb') as f:
            f.seek(max(0,p.stat().st_size-600))
            lines=f.read().splitlines()
            if lines and lines[-1].startswith(b'["complete",'):
                todo[i]=p
missing=sorted(set(range(SHARD_COUNT))-todo.keys())
if missing:
    sys.exit(f"Missing or incomplete certificates (root indices): {missing}")
from cuts154 import found as regenerated_cuts
assert len(regenerated_cuts)==47
schema=(base/'verifier_multiprefix.py').read_text()
roster=(base/'roster154_multiprefix.py').read_text()
compat=(base/'compatible.cc').read_bytes()
key=sha256(schema.encode()+roster.encode()+compat+(base/'cut_config.py').read_bytes()).hexdigest()[:20]
s=schema.index('D,E,live=structural()')
u=schema.index('from fractions import Fraction',s)
r1=roster.index('import pickle\nfrom hashlib')
ns={'__name__':'cap154_replay','__file__':str(base/'roster154_multiprefix.py')}
exec(compile(schema[:s],'independent-definitions','exec'),ns)
# Always regenerate; no producer roster or local snapshot is trusted.
m=roster.index('def structural():')
exec(compile(roster[m:r1],'exact-structure','exec'),ns)
print('Regenerated exact structure',key,flush=True)
if args.native_kernel:
    from native_hook154 import install
    install(ns,schema,base)
source=schema[u:]
if args.integer:
    a=source.index('def check_dual(')
    b=source.index('def logical_lp(',a)
    source=source[:a]+"""from math import lcm,gcd
rpower_int=tuple(int(x) for x in rpower)
def check_dual(event,dense,kind):
    assert len(event)==4 and event[0]=='dual' and event[1]==kind
    target=tuple(event[2])
    assert target in (zero_tuple,target_tuple)
    terms=[]
    den=[]
    for row,right,q in event[3]:
        assert len(row)==9 and all(type(z) is int and abs(z)<=1 for z in row[:8])
        assert type(row[-1]) is int and abs(row[-1])<=2 and type(right) is int
        index=zero+sum(a*b for a,b in zip(rpower_int,row))
        assert dense[index]!=missing and dense[index]>=right,(kind,row,right,dense[index])
        up,sep,down=q.partition('/')
        n=int(up); d=int(down) if sep else 1
        assert n>=0 and d>0 and gcd(n,d)==1
        terms.append((row,right,n))
        den.append(d)
    assert terms
    common=lcm(*den)
    coeff=[n*(common//d) for (_,_,n),d in zip(terms,den)]
    for j,t in enumerate(target):
        assert sum(r[j]*w for (r,_,_),w in zip(terms,coeff))==t*common
    bound=sum(b*w for (_,b,_),w in zip(terms,coeff))
    assert bound>0 if target==zero_tuple else bound>=154*common
"""+source[b:]
tail=compile(source,'independent-certificate','exec')
outdir=base/'replay-results'
outdir.mkdir(exist_ok=True)
def work(data):
    i,p=data
    digest=sha256(p.read_bytes()).hexdigest()
    capture=outdir/f'check-{i}.log'
    if args.resume and capture.is_file():
        l=capture.read_text().splitlines()
        if l and l[-1].startswith(f'EXACT REPLAY ({i}, {i+1}) ') and l[-1].endswith(' '+digest):
            return i,True
    scope=dict(ns)
    sys.argv=['verifier_multiprefix.py',str(p),str(i),str(i+1)]
    try:
        with capture.open('w') as out,contextlib.redirect_stdout(out):exec(tail,scope)
        return i,True
    except Exception:
        (outdir/f'error-{i}.log').write_text(traceback.format_exc())
        return i,False
if __name__=='__main__':
    need=min(x.bit_count() for x in ns['live'] if x.bit_count()>1)
    assert need==SHARD_COUNT, ('regenerated root count', need)
    print('REPLAY',len(todo),'of',need,flush=True)
    assert todo
    all_good=True
    with mp.get_context('fork').Pool(args.jobs) as pool:
        for i,ok in pool.imap_unordered(work,sorted(todo.items(),key=lambda z:z[1].stat().st_size,reverse=True),chunksize=1):
            print('VERIFIED' if ok else 'FAILED',i,flush=True)
            all_good &= ok
    assert all_good
    print('CHECKED',len(todo),'of',need,flush=True)
