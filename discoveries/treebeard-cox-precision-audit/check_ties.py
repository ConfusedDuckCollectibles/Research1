from math import exp, log
import random
r=random.Random(2612972)
def ll(pop, beta, gamma, efron):
    events = sorted(set(row[0] for row in pop if row[1]))
    l=0.0
    for t in events:
        risk=[(exp(beta*x+gamma*z),event and tm==t) for tm,event,x,z in pop if tm>=t]
        m=sum(event for _,event in risk)
        for j in range(m):
            normalization=sum(w*(1-j*e/m if efron else 1) for w,e in risk)
            l-=log(normalization)
        l+=sum(log(w) for w,e in risk if e)
    return l
checks=0
for efron in (False, True):
    for _ in range(1000):
        n=r.randrange(12,55)
        pop=[(r.randrange(1,15),r.randrange(2),r.randrange(2),r.uniform(-2,2)) for _ in range(n)]
        d=sum(row[1] for row in pop)
        b,c=r.uniform(-2,2),r.uniform(-1,1)
        h=.005
        forward=ll(pop,b+h,c,efron)
        mid=ll(pop,b,c,efron)
        backward=ll(pop,b-h,c,efron)
        curvature=-(forward+backward-2*mid)/h**2
        assert -1e-6 <= curvature <= d/4+1e-6
        checks+=1
print(checks, 'Breslow/Efron partial-likelihood finite difference checks')
