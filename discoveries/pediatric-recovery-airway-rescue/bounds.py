from fractions import Fraction as F
from datetime import date

# n, hypoxemia, severe hypoxemia, recorded airway rescue
children=((634,26,12,19),(630,83,56,75))
adults=((1073,58,8,68),(1070,161,51,148))

def union(n,a,b):
    return max(a,b),min(n,a+b)

def second_union(n,a,b):
    possible = []
    for u in range(n+1):
        if min(u,a-u,b-u,n-a-b+u)>=0:
            possible.append(a+b-u)
    return min(possible),max(possible)

def pp(v):
    return round(float(v)*100,5)

def analyze(arms, endpoint):
    (nt,*_), (nc,*_)=arms
    a,b=[(row[endpoint],row[3]) for row in arms]
    tu,cu=union(nt,*a),union(nc,*b)
    assert tu==second_union(nt,*a)
    assert cu==second_union(nc,*b)
    print("  measured RD",pp(F(a[0],nt)-F(b[0],nc)))
    print("  score all treated rescue as events, no extra controls",pp(F(tu[1],nt)-F(b[0],nc)))
    rds=[F(i,nt)-F(j,nc) for i in range(tu[0],tu[1]+1) for j in range(cu[0],cu[1]+1)]
    assert min(rds)==F(tu[0],nt)-F(cu[1],nc)
    assert max(rds)==F(tu[1],nt)-F(cu[0],nc)
    print("  both arms measured-or-rescue RD bounds",pp(min(rds)),pp(max(rds)))

for name, arms in (("Children",children),("Adults",adults)):
    for endpoint in (1,2):
        print(name,("any hypoxemia","severe hypoxemia")[endpoint-1])
        analyze(arms,endpoint)

adult_reported_union=(77,173)
print("Adult reported any-hypoxemia-or-rescue RD",pp(F(77,1073)-F(173,1070)))
print("Adult reported any endpoint plus all rescue-only on lateral side",pp(F(77,1073)-F(161,1070)))
observed_all=F(83,630)-F(26,634)
observed_severe=F(56,630)-F(12,634)
print("Severe share of the observed unadjusted pediatric absolute difference",pp(observed_severe/observed_all))
print("Pediatric oxygen-increase composite events beyond documented hypoxemia",26-26,84-83)
