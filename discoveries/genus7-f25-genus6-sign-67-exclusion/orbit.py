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

def canonical(a):
    o=[]
    for v in (a,tuple(power(x,5) for x in a)):
        for t in cube:
            s=tuple(mul(x,power(t,i)) for i,x in enumerate(v[:6]))
            b=tuple(mul(x,power(t,i)) for i,x in enumerate(v[6:]))
            o.append(normalize(s+b))
            o.append(normalize(s+tuple(mul(4,x) for x in b)))
    return min(o)

if __name__=='__main__':
    records={}
    n=0
    for line in open(sys.argv[1]):
        p,_,r=line.strip().partition('; ')
        w=r.split()
        assert w[:4]==['candidate','N','67','A'] and w[10]=='B'
        a=tuple(map(int,w[4:10]+w[11:]))
        assert len(a)==10
        key=canonical(a)
        if key in records: assert records[key][0]==p
        if key not in records or a<records[key][1]: records[key]=(p,a,line.rstrip())
        n+=1
    print('full profile matches',n,'orbit representatives',len(records),file=sys.stderr)
    for k in sorted(records): print(records[k][2])
