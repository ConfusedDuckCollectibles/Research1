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
lo,hi=Q(i,100),min(Q(i+1,100),1-s.D)
spl=[(c-2)/3,(7-c)/7,Q(3,5),*s.RECEIVER]+[lo+(hi-lo)*Q(j,q) for j in range(1,q)]
edges=[lo]+sorted({x for x in spl if lo<x<hi})+[hi]
store=Path(f'route47-subcell-{c.numerator}-{c.denominator}-{n}-{i}-{q}')
store.mkdir(exist_ok=True)
C=R=Q(0);count=0
for j,(l,r) in enumerate(zip(edges,edges[1:])):
    f=store/f'{j:03}.json'
    if f.exists():
        z=json.loads(f.read_text())
        assert Q(z['l'])==l and Q(z['r'])==r
    else:
        phi=Q(1)
        if s.RECEIVER[0]<=l and r<=s.RECEIVER[1]:phi=Q(19,20) if r<=Q(3,5) else Q(9,10)
        options=[]
        for width in (14,21,27):
            try:
                regular,moved=s.cell(l,r,width,fraction=phi,route=True,seven_floor=True)
                print('TRIAL',i,j,width,float(regular),float(moved),flush=True)
                if regular<phi:
                    options.append((moved,regular))
                    if moved<Q(1,30):break
            except (AssertionError,ValueError,ArithmeticError) as e:
                print('REJECT',i,j,width,str(e)[:150],flush=True)
        if options:
            moved,regular=min(options)
            k,charge,reserve=1,(r-l)*moved,(r-l)*(1-phi)
        else:
            _,k,charge,reserve=s.certify(l,r,phi)
        assert charge>=0 and reserve>=0 and k>=1
        z=dict(l=str(l),r=str(r),C=str(charge),R=str(reserve),n=k)
        tmp=f.with_suffix('.tmp');tmp.write_text(json.dumps(z)+'\n');tmp.replace(f)
        print('SEALED',i,j,float(l),float(r),float(charge),float(reserve),flush=True)
    C+=Q(z['C']);R+=Q(z['R']);count+=z['n']
path=Path(f'checkpoints-{c.numerator}-{c.denominator}-{n}-route47')
path.mkdir(exist_ok=True)
out=path/f'{i:03}.json'
z=dict(c=str(c),cutoff=n,H=str(h),lo=i,hi=i+1,C=str(C),R=str(R),n=count)
if not out.exists() or Q(json.loads(out.read_text())['C'])-Q(json.loads(out.read_text())['R'])>C-R:
    tmp=out.with_suffix('.subcelltmp');tmp.write_text(json.dumps(z)+'\n');tmp.replace(out)
print('BASE SEALED',i,float(C),float(R),count)
