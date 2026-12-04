#!/usr/bin/env python3
"""Independent background/conservation check, using CLASS's background table.

Run `python conservation.py qcd-audit-build/standard/qcd_synchronous__background.dat`.
The ratio is of uncancelled continuity-equation metric terms, not a density
contrast or a direct observational error.
"""
import bisect, json, math, re, sys
from pathlib import Path
lines=Path(sys.argv[1]).read_text().splitlines()
header=next(l for l in lines if "rho_qcd" in l and "rho_b" in l)
names={v.strip():int(i)-1 for i,v in re.findall(r"(\d+):([^:]*?)(?=\s+\d+:|\s*$)",header)}
zcol,rcol,pcol,bcol,ccol=[names[n] for n in ("z","(.)rho_qcd","(.)p_qcd","(.)rho_b","(.)rho_cdm")]
rows=[[float(x) for x in l.split()] for l in lines if l and not l.startswith("#")]
rows=sorted((x for x in rows if x[zcol]<=6.3),key=lambda x:x[zcol])
zs=[x[zcol] for x in rows]
points=(0,.25,.5,.67,1,1.5,2,3,6)
out={}
for z in points:
 j=max(1,bisect.bisect_left(zs,z));lo=rows[j-1];hi=rows[j]
 t=(z-lo[zcol])/(hi[zcol]-lo[zcol])
 interp=lambda c:lo[c]+t*(hi[c]-lo[c])
 rho,p=interp(rcol),interp(pcol)
 eta=(rho+p)/(interp(bcol)+interp(ccol))
 out[str(z)]={"w_effective":p/rho,"metric_forcing_ratio":eta}
# A separate finite difference of ln rho_qcd checks that the background does
# satisfy the homogeneous continuity equation. It uses neither the CLASS H'
# values nor the paper's pressure expression.
diff=[]
for i in range(1,len(rows)-1):
 L,R=rows[i-1],rows[i+1];a=rows[i];z=a[zcol]
 if not 0.03<z<4.0:continue
 w_num=-1-(math.log(R[rcol])-math.log(L[rcol]))/(3*(-math.log1p(R[zcol])+math.log1p(L[zcol])))
 diff.append(abs(w_num-a[pcol]/a[rcol]))
assert len(diff)>10 and max(diff)<1e-3
print(json.dumps({"values":out,"checked_central_differences":len(diff),"max_abs_w_check":max(diff)},indent=2))
