from fractions import Fraction as F
from itertools import product
from math import comb
# n, participants with at least one phototoxic reaction, reactions, dizziness
T=(91,24,71,45)
C=(92,52,231,10)
def cap_limits(n,m,total,d,k):
    return (m-1+min(k,total-m+1),min(k*m,total))
def range_mean(a,b,k):
    ta,tb=cap_limits(*a,k)
    ca,cb=cap_limits(*b,k)
    return F(ta,a[0])-F(cb,b[0]), F(tb,a[0])-F(ca,b[0])
def no_both(n,m,total,d):
    return max(0,n-m-d),n-max(m,d)
def extent(a,b):
    ta,tb=no_both(*a)
    ca,cb=no_both(*b)
    return F(ta,a[0])-F(cb,b[0]),F(tb,a[0])-F(ca,b[0])
def possible_ge2(n,m,s,d):
    # Every recurrence count in this interval is attainable for these data.
    return range(int(s>m),min(m,s-m)+1)
def perm_p(a,b,tests):
    # Fixed pooled outcomes, exact random assignment of n_A labels.
    n1=sum(a);n2=sum(b)
    N=n1+n2
    Q=[x+y for x,y in zip(a,b)]
    sfix=Q[1]+2*Q[2]
    S1=a[1]+2*a[2]
    z=abs(N*S1-n1*sfix)
    numerator=0
    for i in range(min(Q[1],n1)+1):
        for j in range(min(Q[2],n1-i)+1):
            zer=n1-i-j
            if zer>Q[0] or abs(N*(i+2*j)-n1*sfix)<z: continue
            numerator+=tests[Q[0]][zer]*tests[Q[1]][i]*tests[Q[2]][j]
    return F(numerator,tests[N][n1])
if __name__=='__main__':
    f=lambda seq:tuple(round(float(x),6) for x in seq)
    print('Any reaction risk difference:',float(F(T[1],T[0])-F(C[1],C[0])))
    print('Dizziness risk difference:',float(dz:=F(T[3],T[0])-F(C[3],C[0])))
    print('Neither event counts:',no_both(*T),no_both(*C),'RD',f(extent(T,C)))
    for k in (1,2,3,4,5,10,180):
        lo,hi=range_mean(T,C,k)
        print('Cap',k,'difference',f((lo,hi)),'worst-case break-even dizziness/report unit',float(-hi/dz))
    tests=[[comb(n,k) for k in range(n+1)] for n in range(T[0]+C[0]+1)]
    p1=perm_p((T[0]-T[1],T[1],0),(C[0]-C[1],C[1],0),tests)
    p2=[(perm_p((T[0]-T[1],T[1]-a,a),(C[0]-C[1],C[1]-b,b),tests),a,b)
        for a,b in product(possible_ge2(*T),possible_ge2(*C))]
    print('Exact complete-randomization sharp-null sensitivity at cap one:',float(p1))
    print('Exact complete-randomization sharp-null sensitivity at cap two: min/max',
          *[(float(p),a,b) for p,a,b in (min(p2),max(p2))])
    print('Caps with always negative arm difference:',
          [k for k in range(1,22) if range_mean(T,C,k)[1]<0])
    from math import ceil
    missed_people=ceil(F(T[0]*C[1],C[0]))-T[1]
    missed_episodes=ceil(F(T[0]*C[2],C[0]))-T[2]
    print('One-sided undercount tipping, participants and episodes:',missed_people,missed_episodes)
    print('If all missed participants were dizzy, max overlap of recorded reactions+dizziness:',T[3]-missed_people)
