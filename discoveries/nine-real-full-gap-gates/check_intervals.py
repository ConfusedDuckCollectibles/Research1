"""Check connectivity for at most five heavy coordinates independent of weights.
All pairs are allowed in any order (even infeasible orders), since all sorted
positive 148..161 weights put each cardinality before the next. Singletons are
sorted and triples are their reverse complements.
"""
from itertools import permutations
for h in range(1,5):
    single=[1<<i for i in range(h)]
    allbits=(1<<h)-1
    threshold=(148+(1<<(8-h))-1)//(1<<(8-h))
    orders=set()
    if h==1: orders.add((0,1))
    if h==2: orders.add((0,*single,allbits))
    if h==3: orders.add((0,*single,*(allbits-u for u in single[::-1]),allbits))
    if h==4:
        pairs=tuple(u for u in range(16) if u.bit_count()==2)
        for p in permutations(pairs):
            orders.add((0,*single,*p,*(allbits-u for u in single[::-1]),allbits))
    checks=0
    for order in orders:
        for i in range(len(order)):
            for j in range(i+threshold,len(order)+1):
                band=set(order[i:j])
                reached={order[i]}
                frontier=list(reached)
                while frontier:
                    u=frontier.pop()
                    for bit in single:
                        v=u^bit
                        if v in band and v not in reached:
                            reached.add(v)
                            frontier.append(v)
                assert band==reached,(h,order,i,j)
                checks+=1
    print(h,threshold,len(orders),checks)

# Five heavy coordinates:
# componentwise dominance is necessary for sums of sorted positive weights.
h=5
single=[1<<i for i in range(h)]
allbits=(1<<h)-1
pairs=tuple((i,j) for i in range(h) for j in range(i+1,h))
pre={p:{q for q in pairs if q!=p and q[0]<=p[0] and q[1]<=p[1]}
     for p in pairs}
def extensions(left,prefix=()):
    if not left:
        yield prefix
    for p in sorted(left):
        if not (pre[p]&left):
            yield from extensions(left-{p},prefix+(p,))
orders=checks=0
for p in extensions(set(pairs)):
    order2=tuple((1<<i)|(1<<j) for i,j in p)
    order=(0,*single,*order2,*(allbits-u for u in order2[::-1]),
           *(allbits-u for u in single[::-1]),allbits)
    orders+=1
    for i in range(32):
        for j in range(i+19,33):
            band=set(order[i:j])
            reached={order[i]}
            frontier=list(reached)
            while frontier:
                u=frontier.pop()
                for bit in single:
                    v=u^bit
                    if v in band and v not in reached:
                        reached.add(v)
                        frontier.append(v)
            assert band==reached,(h,order,i,j)
            checks+=1
print(h,19,orders,checks)
