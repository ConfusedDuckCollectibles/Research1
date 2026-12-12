"""Exact arithmetic for the published PROGRESS aggregate sensitivity."""
from fractions import Fraction as F
from itertools import product

N_E, N_C = 373, 371
H_E, H_C, LINKED, CLASS1 = 26, 52, 28, 21
Y_E, Y_C, A_E, A_C = 60, 85, 356, 341
R_E, R_C, Q_E, Q_C = 134, 76, 344, 327

def pp(v):
    return f"{float(100*v):+.4f} pp"

def gap(r):
    return F(H_C-r, N_C)-F(H_E, N_E)

print("Hospitalization, surveillance minus early TAVR:")
for n in (0, LINKED-CLASS1, LINKED):
    print(f"  r={n}: {H_C-n}/{N_C} vs {H_E}/{N_E}, {pp(gap(n))}")
threshold = next(i for i in range(LINKED+1) if (H_C-i)*N_E < H_E*N_C)
assert threshold == 27 and all(gap(i)>0 for i in range(threshold)) and gap(threshold)<0
print(f"  first reversal: {threshold}")

def binary_bound(ce, cc, me, mc, early_favorable):
    def d(x,y):
        val = F(ce+x,N_E)-F(cc+y,N_C)
        return val if early_favorable else -val
    vals = [d(x,y) for x,y in product(range(me+1),range(mc+1))]
    lower,upper = (d(0,mc),d(me,0)) if early_favorable else (d(me,0),d(0,mc))
    assert (min(vals), max(vals)) == (lower,upper)
    return lower,upper

p = binary_bound(Y_E, Y_C, N_E-A_E, N_C-A_C, False)
q = binary_bound(R_E, R_C, N_E-Q_E, N_C-Q_C, True)
assert p[0]>0 and q[0]>0 and gap(28)<0
print("Primary composite, fewer with early TAVR:", pp(p[0]), pp(p[1]))
print("Sustained health-status response, more with early TAVR:", pp(q[0]), pp(q[1]))
