"""Exact cell-by-cell continuation and aggregation for a fixed parameter set."""
import argparse,json,sys,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from screen import setup
import check_six_prefix as s
def install_cell_cache():
 original=s.propose
 cache=lru_cache(maxsize=3500)(original)
 def proposed(ell,b,top,h,rates,conditions,cap,mass,local):
    return cache(ell,b,top,h,tuple(rates),tuple(conditions),cap,mass,local)
 s.propose=proposed
def launch(a):
 c,cut,i,out,four,carry,wheel=a
 h=setup(c,cut)
 if wheel:
    from prefix_wheel import install
    install(s)
 if carry:
    from prefix_carry import install
    install(s)
 if four and not hasattr(s,"_four_marks"):
    from six_four import cost
    original=s.six_budget
    def combined(a0,a1,mass,whole):
        bounds=[]
        for fn in (lambda:original(a0,a1,mass,whole),
                   lambda:cost(s.C,s.H,s.MODULUS_CUTOFF,a0,a1,mass,whole)):
            try:bounds.append(fn())
            except (ValueError,ArithmeticError,AssertionError):pass
        if not bounds:raise ValueError("both six-component branches failed")
        return min(bounds)
    s.six_budget=combined;s._four_marks=True
 if not hasattr(s,"_memoized_propose"):
    install_cell_cache();s._memoized_propose=True
 started=time.monotonic()
 charge,reserve,count=s.cover(i,i+1)
 item=dict(c=str(c),cutoff=cut,H=str(h),lo=i,hi=i+1,C=str(charge),R=str(reserve),n=count)
 path=Path(out)/f'{i:03}.json'
 tmp=path.with_suffix('.tmp')
 tmp.write_text(json.dumps(item)+'\n')
 tmp.replace(path)
 print('SAVED',i,float(charge),float(reserve),count,round(time.monotonic()-started,1),flush=True)
 return item
def seed(path,c,h,cut):
 for row in Path(path).read_text().splitlines():
    tok=row.split()
    if tok[:3]==['RESULT',str(c),str(h)] and len(tok)==10:
        _,_,_,i,j,C,R,n,_,_=tok
        yield dict(c=str(c),cutoff=cut,H=str(h),lo=int(i),hi=int(j),C=C,R=R,n=int(n))
def check(z,c,k,h):
 assert (Q(z['c']),z['cutoff'],Q(z['H']))==(c,k,h)
 assert 0<=z['lo']<z['hi']<=100 and Q(z['C'])>=0 and Q(z['R'])>=0 and z['n']>=z['hi']-z['lo']
 return set(range(z['lo'],z['hi']))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('c');p.add_argument('--cutoff',type=int,default=9880);p.add_argument('--jobs',type=int,default=5)
 p.add_argument('--seed',action='append',default=[]);p.add_argument('--seed-dir',action='append',default=[]);p.add_argument('--inspect',action='store_true')
 p.add_argument('--four',action='store_true');p.add_argument('--carry',action='store_true');p.add_argument('--wheel',action='store_true');p.add_argument('--only',default='');p.add_argument('--lo',type=int,default=0);p.add_argument('--hi',type=int,default=100)
 a=p.parse_args();c,k=Q(a.c),a.cutoff;h=setup(c,k)
 out=Path(f'checkpoints-{c.numerator}-{c.denominator}-{k}'+('-four' if a.four else '')+('-carry' if a.carry else '')+('-wheel' if a.wheel else ''));out.mkdir(exist_ok=True)
 globalSet=set();done=[]
 # Prefer individual-cell receipts to avoid overlap with imported old partitions.
 for f in sorted(out.glob('*.json')):
    z=json.loads(f.read_text());ints=check(z,c,k,h);assert not globalSet&ints
    globalSet|=ints;done.append(z)
 def take(z):
    global globalSet
    ints=check(z,c,k,h)
    if globalSet&ints:return
    # Reuse old proof unchanged only where the new six budget is irrelevant
    # or where the earlier proof already incurred no transfer charge.
    if a.carry and Q(z['C']):return
    if a.four and Q(z['C']) and Q(z['lo'],100)<(7-c)/7 and Q(z['hi'],100)>(c-2)/3:
        return
    globalSet|=ints;done.append(z)
 for d in a.seed_dir:
    for f in sorted(Path(d).glob('*.json')):take(json.loads(f.read_text()))
 for log in a.seed:
    for z in seed(log,c,h,k):take(z)
 todo=set(range(a.lo,a.hi))-globalSet
 if a.only:todo&={int(i) for i in a.only.split(",")}
 print('COVERED',len(globalSet),'missing subset',sorted(todo),flush=True)
 if a.inspect:sys.exit(0)
 needed=[*range(45,58),*range(58,67),*range(0,45),*range(67,100)]
 todo=[i for i in needed if i in todo]
 with ProcessPoolExecutor(max_workers=a.jobs) as p:
    F=[p.submit(launch,(c,k,i,str(out),a.four,a.carry,a.wheel)) for i in todo]
    for f in as_completed(F):
        z=f.result();ints=check(z,c,k,h);assert not globalSet&ints
        globalSet|=ints;done.append(z)
 C=sum(Q(z['C']) for z in done);R=sum(Q(z['R']) for z in done)
 print('TOTAL',len(globalSet),float(C),float(R),C<R,'exact=',str(C),str(R),flush=True)
 if len(globalSet)==100 and C<R:
    result=dict(parameter=str(c),cutoff=k,H=str(h),charge=str(C),reserve=str(R),windows=done)
    (out/'full-certificate.receipt').write_text(json.dumps(result,indent=2))
