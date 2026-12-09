"""Keep one representative under base automorphisms and field conjugation."""
import sys
def mul(x,y):
    a,b=x%5,x//5
    c,d=y%5,y//5
    return (a*c+2*b*d)%5+5*((a*d+b*c)%5)

def power(x,n):
    a=1
    for _ in range(n): a=mul(a,x)
    return a

sq={mul(a,a) for a in range(1,25)}
ns=min(set(range(1,25))-sq)
cube=[a for a in range(1,25) if power(a,3)==1]
assert len(cube)==3
norms={}
for last in range(1,25):
    goal=1 if last in sq else ns
    norms[last]=next(x for x in sq if mul(x,last)==goal)
def normalize(a):
    # The census uses both twists and all square scales when B=0.
    # Reduce that exceptional case too, by the leading nonzero A coefficient.
    last=next(x for x in reversed(a) if x)
    return tuple(mul(x,norms[last]) for x in a)

# For each symmetry, possible last nonzero coefficient and its value,
# precompute the normalized lookup for all ten coefficient positions.
def maps():
    tables={}
    for last in range(10):
        for v in range(1,25):
            order=[]
            for sigma in (1,5):
                for t in cube:
                    for sign in (1,4):
                        factors=[power(t,i) for i in range(6)]+[mul(sign,power(t,i)) for i in range(4)]
                        lead=mul(power(v,sigma),factors[last])
                        row=[tuple(mul(power(x,sigma),mul(f,norms[lead])) for x in range(25)) for f in factors]
                        order.append(tuple(row))
            tables[last,v]=tuple(order)
    return tables
table=maps()
def canonical(a):
    i=next(j for j in range(9,-1,-1) if a[j])
    return min(tuple(p[q] for p,q in zip(m,a)) for m in table[i,a[i]])

if __name__=='__main__':
    records={}
    n=0
    for line in open(sys.argv[1]):
        p,_,r=line.strip().partition('; ')
        w=r.split()
        assert w[:4]==['candidate','N','61','A'] and w[10]=='B'
        a=tuple(map(int,w[4:10]+w[11:]))
        assert len(a)==10
        key=canonical(a)
        if key in records: assert records[key][0]==p
        if key not in records or a<records[key][1]: records[key]=(p,a,line.rstrip())
        n+=1
    print('full profile matches',n,'orbit representatives',len(records),file=sys.stderr)
    for k in sorted(records): print(records[k][2])
