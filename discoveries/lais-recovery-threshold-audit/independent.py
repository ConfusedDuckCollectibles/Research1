import numpy as np
from scipy.optimize import linprog
import check
ij=[(i,j) for i in range(7) for j in range(7)]
A=np.array([[int(i==k) for i,j in ij] for k in range(7)]+[[int(j==k) for i,j in ij] for k in range(7)])
h=np.array([int(j>i) for i,j in ij])
x=np.array([int((i,j)==(2,1)) for i,j in ij])
f=np.r_[check.CONTROL,check.TREAT]
p=np.r_[check.CONTROL_PRINTED,check.TREAT_PRINTED]
def solve(k, ban=False, harm_max=None, rounding=False):
 b=[(0,0) if ban and (i,j)==(2,1) else (0,None) for i,j in ij]
 ae,be=((np.ones((1,49)),[10000]) if rounding else (A,f))
 au,bu=((np.r_[A,-A],np.r_[p+5,-p+5]) if rounding else ([],[]))
 if harm_max is not None:
    au=list(au)+[h];bu=list(bu)+[harm_max]
 r=linprog(k,A_eq=ae,b_eq=be,A_ub=au if len(au) else None,b_ub=bu if len(bu) else None,bounds=b,method="highs")
 assert r.success,r.message
 return (round(h@r.x,9),round(x@r.x,9),round(k@r.x,9))
cases=[
 (solve(h),38), (solve(h,ban=True),1142), (solve(-x),-2108),
 (solve(x,harm_max=38),1104),(solve(-x,harm_max=38),-1326),
 (solve(h,ban=True,rounding=True),1130),
 (solve(h+x,rounding=True),1130),
 (solve(-x,rounding=True),-2115),
]
for result, expected in cases:
 print(result,expected)
 assert result[2]==expected
print("PASS: independent SciPy linear program")
