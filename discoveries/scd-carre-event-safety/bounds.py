"""Aggregate-only calculations for the two SCD-CARRE arms."""
from itertools import product
from math import sqrt
from fractions import Fraction as F
from scipy.stats import fisher_exact, norm

nt,nc=86,87
ft,fc=40,22
dt,dc=3,4
adverse={"antibodies":(10,3),"delayed":(3,0),"thrombosis":(4,1),"ferritin":(15,8)}
assert round(100*ft/nt,1)==46.5 and round(100*fc/nc,1)==25.3

def wilson(k,n):
    z=norm.ppf(.975); p=k/n; d=1+z*z/n
    m=(p+z*z/(2*n))/d
    w=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return m-w,m+w

def newcombe(x,n,y,m):
    a,b=wilson(x,n);c,d=wilson(y,m)
    P=x/n;Q=y/m
    return P-Q-sqrt((P-a)**2+(d-Q)**2),P-Q+sqrt((b-P)**2+(Q-c)**2)

def pval(x,y):
    return fisher_exact([[x,nt-x],[y,nc-y]]).pvalue
print("event-free RD, Newcombe CI, Fisher p",100*(ft/nt-fc/nc),*[100*z for z in newcombe(ft,nt,fc,nc)],pval(ft,fc))

def possible(n,f,counts):
    # The union is sharp in [max counts, sum counts] clipped to n.
    # Its overlap with the set of f event-free people has the Frechet interval.
    s=set()
    for u in range(max(counts,default=0),min(n,sum(counts))+1):
        for k in range(max(0,u+f-n),min(u,f)+1):
            s.add(f-k)
    return s

for description,keys in [("None",[]),("Delayed reaction or catheter thrombosis",["delayed","thrombosis"]),
                         ("Add new alloimmunization",["delayed","thrombosis","antibodies"]),
                         ("Add increased ferritin",list(adverse))]:
    X=possible(nt,ft,[adverse[k][0] for k in keys])
    Y=possible(nc,fc,[adverse[k][1] for k in keys])
    rds=[F(x,nt)-F(y,nc) for x,y in product(X,Y)]
    cis=[newcombe(x,nt,y,nc) for x,y in product(X,Y)]
    ps=[pval(x,y) for x,y in product(X,Y)]
    print(description, (min(X),max(X)),(min(Y),max(Y)),
          "RD pp",*[float(v*100) for v in (min(rds),max(rds))],
          "union of 95% intervals",100*min(v[0] for v in cis),100*max(v[1] for v in cis),
          "largest Fisher p",max(ps))

print("minimum active status changes to reverse sign",next(x for x in range(ft+1) if F(ft-x,nt)<=F(fc,nc)))
print("minimum active status changes to lose Fisher p<.05",next(x for x in range(ft+1) if pval(ft-x,fc)>=.05))

# A count-based pairwise win calculation: death < any survivors with events < event-free.
# See text for the unknown within-middle ranks in the six-level ordinal endpoint.
t=[dt,nt-ft-dt,ft]; c=[dc,nc-fc-dc,fc]
win=sum(t[i]*c[j] for i in range(3) for j in range(i))
tie=sum(x*y for x,y in zip(t,c)); den=nt*nc
best,worst=F(2*win+tie+t[1]*c[1],2*den),F(2*win+tie-t[1]*c[1],2*den)
print("win, tie-as-half",float(F(2*win+tie,2*den)),"unknown middle rank range",float(worst),float(best))
print("middle-pair win fraction at rank break-even",float((F(1,2)-worst)/(best-worst)))
