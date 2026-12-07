"""Independently check ECTOP-2002 margins with a constrained integer model."""
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint

# Four T/A strata in each of the three disjoint sets:
# neck pathology+ in 3FL; additional neck recurrence in 3FL; recurrence in 2FL.
C3=np.array((106,32,25,37))
C2=np.array((106,37,21,36))
T=np.array((0,1,0,1))
A=np.array((0,0,1,1))
rows=[]; lo=[]; hi=[]
def add(row,a,b=None):
    rows.append(row);lo.append(a);hi.append(a if b is None else b)
for j,k in enumerate((43,4,14)):
    row=np.zeros(12);row[j*4:(j+1)*4]=1;add(row,k)
row=np.zeros(12);row[0]=1;add(row,7)
add(np.tile(T,3),38)
add(np.tile(A,3),26)
for i in range(4):
    row=np.zeros(12);row[i]=row[4+i]=1;add(row,-np.inf,C3[i])
    row=np.zeros(12);row[8+i]=1;add(row,-np.inf,C2[i])
Aeq=np.array(rows);con=LinearConstraint(Aeq,lo,hi)
for lab,v,expected in [('Thoracic',T,(20,36)),('Abdominal',A,(8,26))]:
    q=np.r_[v,np.zeros(8)]
    actual=[]
    for sign in (1,-1):
        z=milp(sign*q,integrality=np.ones(12),bounds=Bounds(np.zeros(12),np.full(12,np.inf)),constraints=con)
        assert z.success,z.message
        u=np.rint(z.x).astype(int)
        assert (Aeq@u>=lo).all() and (Aeq@u<=hi).all()
        actual.append(int(q@u))
    assert tuple(actual)==expected
    print(lab,actual,'matches the exact enumeration and elementary margins')
