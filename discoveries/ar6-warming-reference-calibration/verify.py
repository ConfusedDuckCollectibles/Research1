"""Independent scalar summation of model/region scores and interval coverage."""
from calibration import load,table
from math import sqrt,fsum,isclose
e,p,raw,groups,schemes,regions=load()
pub={(a[1],a[2],a[5]):a[6] for a in table('M7.xlsx')}
scores=[[],[],[]]
for s,name in enumerate(schemes):
 counts=[0,0]; losses=[]
 for i,region in enumerate(regions):
  error=[]; inside=[0,0]; cross=[]
  for group in groups:
   r3=fsum(float(raw[j,i]) for j in group)/3
   for j in group:
    z=float(e[s,j,i,0]); L=float(e[s,j,i,1]); U=float(e[s,j,i,2])
    assert isclose(U-z,z-L,rel_tol=1e-10)
    low=z-1.31*(U-z); high=z+1.31*(U-z)
    other=[float(raw[t,i]) for t in group if t!=j]
    r2=fsum(other)/2
    inside[0]+=low<=r3<=high;inside[1]+=low<=r2<=high
    error.append(((z-r3)/r3)**2)
    cross.append((z-other[0])*(z-other[1]))
  cr=1/sqrt(fsum(error)/45)
  assert abs(cr-pub[name,region,'Confidence ratio'])<1e-12
  assert abs(100*inside[0]/45-pub[name,region,'Coverage rate after adjustment'])<1e-12
  counts=[a+b for a,b in zip(counts,inside)]
  losses.extend(cross)
 scores[0].append(counts[0]);scores[1].append(counts[1])
 scores[2].append(sqrt(fsum(losses)/(45*46)))
assert scores[0][4]==1863 and scores[1][4]==1755
assert abs(scores[2][4]-.30473569)<1e-7
print('Verified all 322 confidence ratios, all 322 adjusted coverages, and the selected scheme’s staggered reference calculations.')
print(scores)
