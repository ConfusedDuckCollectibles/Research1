"""Durable quarter-cell continuation for a hard-to-seal base index."""
import argparse,json
from fractions import Fraction as Q
from pathlib import Path
from screen import setup
from durable_cells import install_cell_cache
from prefix_wheel import install as wheel
from prefix_carry import install as carry
from six_four import cost as four_cost
import check_six_prefix as s
p=argparse.ArgumentParser()
p.add_argument('c');p.add_argument('i',type=int);p.add_argument('--cutoff',type=int,default=9880)
p.add_argument('--slices',type=int,default=4)
p.add_argument('--quarter',type=int)
p.add_argument('--no-reserve',action='store_true')
a=p.parse_args();c,i,n,q=Q(a.c),a.i,a.cutoff,a.slices
h=setup(c,n)
assert 0<=i<100 and q>=1 and 2*(c-3)>s.RECEIVER[1]
wheel(s);carry(s);install_cell_cache()
orig=s.six_budget
def six(a,b,m,w):
    vals=[]
    for f in (lambda:orig(a,b,m,w),lambda:four_cost(c,h,n,a,b,m,w)):
        try:vals.append(f())
        except (ValueError,ArithmeticError,AssertionError):pass
    if not vals:raise ValueError('no valid six-component route')
    return min(vals)
s.six_budget=six
# Expand candidate rates without changing exact verifier; only missing cell 66.
if i == 66:
    orig_propose=s.propose
    def improved(ell,b,top,h,rates,conditions,cap,mass,local):
        refined=tuple(sorted(set(rates)|{r*k for r in rates for k in (Q(9,10),Q(11,10))}))
        return orig_propose(ell,b,top,h,refined,conditions,cap,mass,local)
    s.propose=improved
lo,hi=Q(i,100),min(Q(i+1,100),1-s.D)
spl=[(c-2)/3,(7-c)/7,Q(3,5),*s.RECEIVER]+[lo+(hi-lo)*Q(j,q) for j in range(1,q)]
edges=[lo]+sorted({x for x in spl if lo<x<hi})+[hi]
store=Path(f'subcell-{c.numerator}-{c.denominator}-{n}-{i}-{q}')
store.mkdir(exist_ok=True)
deep=Path(('branch-cells-no-reserve-' if a.no_reserve else 'branch-cells-')+f'{c.numerator}-{c.denominator}-{n}-{i}-{q}')
deep.mkdir(exist_ok=True)
def solve(l,r,phi,key,depth=0):
    leaf=deep / (key+'.json')
    if leaf.exists():
        z=json.loads(leaf.read_text())
        assert (Q(z['l']),Q(z['r']),Q(z['request']))==(l,r,phi)
        return Q(z['C']),Q(z['R']),z['n']
    def save(C,R,count):
        payload=dict(l=str(l),r=str(r),request=str(phi),C=str(C),R=str(R),n=count)
        tmp=leaf.with_suffix('.tmp')
        tmp.write_text(json.dumps(payload)+'\n')
        tmp.replace(leaf)
        if count==1: print('LEAF',i,key,float(l),float(r),float(C),float(R),flush=True)
        return C,R,count
    explored_children=any(deep.glob(key+'[LR]*.json'))
    if not explored_children and (i!=66 or depth>=1):
        tests=[(16,phi,False)]
        if depth and phi<1:
            tests.append((16,min(Q(1),phi+Q(1,20)),False))
        if depth>=3:
            tests += [(32,p,True) for p in dict.fromkeys([phi,min(Q(1),phi+Q(1,20)),Q(1)])]
        error=None
        for grid,cap_,route in tests:
            try:
                cost,moved=s.cell(l,r,grid,fraction=cap_,route=route,seven_floor=route)
                if cost<cap_:
                    return save((r-l)*moved,(r-l)*(1-cap_),1)
                error=float(cost)
            except (AssertionError,ValueError) as e:
                error=str(e)
        if depth==7:
            raise AssertionError((l,r,error))
    mid=(l+r)/2
    left=solve(l,mid,phi,key+'L',depth+1)
    right=solve(mid,r,phi,key+'R',depth+1)
    return save(left[0]+right[0],left[1]+right[1],left[2]+right[2])
C=R=Q(0);count=0
for j,(l,r) in enumerate(zip(edges,edges[1:])):
    f=store/f'{j:03}.json'
    if a.quarter is not None and j!=a.quarter and not f.exists():continue
    if f.exists():
        z=json.loads(f.read_text())
        assert Q(z['l'])==l and Q(z['r'])==r
    else:
        phi=Q(1)
        if not a.no_reserve and s.RECEIVER[0]<=l and r<=s.RECEIVER[1]:phi=Q(19,20) if r<=Q(3,5) else Q(9,10)
        charge,reserve,k=solve(l,r,phi,str(j))
        assert charge>=0 and reserve>=0 and k>=1
        z=dict(l=str(l),r=str(r),C=str(charge),R=str(reserve),n=k)
        tmp=f.with_suffix('.tmp');tmp.write_text(json.dumps(z)+'\n');tmp.replace(f)
        print('SEALED',i,j,float(l),float(r),float(charge),float(reserve),flush=True)
    C+=Q(z['C']);R+=Q(z['R']);count+=z['n']
if any(not (store/f'{j:03}.json').is_file() for j in range(len(edges)-1)):
    raise SystemExit(0)
entries=[json.loads((store/f'{j:03}.json').read_text()) for j in range(len(edges)-1)]
assert [(Q(z['l']),Q(z['r'])) for z in entries]==list(zip(edges,edges[1:]))
C=sum(Q(z['C']) for z in entries);R=sum(Q(z['R']) for z in entries);count=sum(z['n'] for z in entries)
path=Path(f'checkpoints-{c.numerator}-{c.denominator}-{n}-four-carry-wheel')
path.mkdir(exist_ok=True)
out=path/f'{i:03}.json'
z=dict(c=str(c),cutoff=n,H=str(h),lo=i,hi=i+1,C=str(C),R=str(R),n=count)
if not out.exists() or Q(json.loads(out.read_text())['C'])-Q(json.loads(out.read_text())['R'])>C-R:
    tmp=out.with_suffix(f'.subcelltmp{a.quarter}');tmp.write_text(json.dumps(z)+'\n');tmp.replace(out)
print('BASE SEALED',i,float(C),float(R),count)
