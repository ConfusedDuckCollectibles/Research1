import sys
from collections import Counter
def co(a,b):
    return {(a*s,b*s) for s in [-1,1]}|{((a+b)*s,-b*s) for s in [-1,1]}
s=Counter(); categ=Counter(); hard=Counter()
for pp in sys.argv[2:]:
    for row in open(pp):
        if not row.startswith('surface '):
            assert row.startswith('classes without norm3,')
            k=list(map(int,row.split()[-6:]));assert k[4]==0
            s.update(dict(enumerate(k)));continue
        _,i,d,a,b,x,y,*tail=row.split()
        i,d,a,b,x,y=map(int,(i,d,a,b,x,y));a,b=sorted([a,b])
        assert d==a*b-x*x-x*y-5*y*y
        assert {
         (6,5,5):co(-1,2),(7,3,4):co(0,1),(7,5,6):co(1,2),
         (8,3,3):co(1,0),(8,3,5):co(1,1),(8,4,7):co(0,2),(8,7,9):co(-5,3),
         (9,4,4):co(1,1),(10,5,6):co(0,2)
        }[d,a,b].__contains__((x,y))
        categ[d,a,b]+=1
        if d>=9:hard[d,i]+=1
assert {d:sum(n for (a,b,c),n in categ.items() if a==d) for d in (6,7,8,9,10)}=={6:13822,7:19120,8:813,9:28,10:16}
expected=Counter()
for (d,i),n in hard.items():expected[i]+=n
actual=Counter(); orders=Counter(); uv=set()
for z in open(sys.argv[1]):
    tag,i,p,a,b,mark=z.split(maxsplit=5)
    i,p,a,b=map(int,(i,p,a,b))
    assert tag=='mark' and (a,b)==({2:3,3:1,5:2}[p],0)
    assert (i,mark) not in uv
    uv.add((i,mark))
    actual[i]+=1
    orders[p]+=1
assert actual==expected,(actual,expected)
assert orders=={2:8,3:14,5:22},orders
print('verified symmetry witnesses by order',sorted(orders.items()))
assert s[3]==sum(categ.values()) and s[4]==0
print('lattice totals',sorted(s.items()))
print('lattice categories',sorted(categ.items()))
print('hard marks',sorted(hard.items()))

