"""Checks based on published summary quantities only."""
from math import sqrt, erfc

# Supplemental Figure S3: contrasts (CI), lower- and higher-baseline-tau strata.
lo45=(-.89,-1.76,-.01); hi45=(-.05,-.59,.48)
lo90=(-.54,-1.37,.29); hi90=(.27,-.27,.80)
def se(x): return (x[2]-x[1])/3.92
a = sum(se(x)**2 for x in (lo45,hi45,lo90,hi90))
b = se(lo45)*se(lo90)+se(hi45)*se(hi90)
z = ((lo45[0]-hi45[0])+(lo90[0]-hi90[0]))/2
for rho in [0,.25,.5,.75,1]:
    s=sqrt((a+2*rho*b)/4)
    print(f"rho {rho:.2f} exploratory interaction {z:.3f}, interval [{z-1.96*s:.3f}, {z+1.96*s:.3f}], p={erfc(abs(z/s)/sqrt(2)):.4f}")
print(f"Common correlation crossing zero: {(4*(z/1.96)**2-a)/(2*b):.4f}")

# Appendix pp. 7, 10: analysis set, any scan outside window, missing PET,
# missing clinical outcome. The leftovers have no out-of-window scan recorded.
rows=[("45 mg/kg",152,105,45,22),("90 mg/kg",152,106,36,25),("placebo",156,115,53,32)]
lo=hi=0
for label,n,out,miss_pet,miss_cdr in rows:
    rem=n-out
    bounds=(max(0,rem-miss_pet-miss_cdr),min(rem,n-miss_pet,n-miss_cdr))
    lo+=bounds[0]; hi+=bounds[1]
    print(label,bounds)
print(f"Possible joint in-window complete counts: {lo}–{hi} of 460")
assert (lo,hi)==(0,134)
