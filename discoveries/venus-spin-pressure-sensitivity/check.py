"""Check the diagnostic sizes and solver agreement in a fresh replay."""
import csv
import math
import sys
from collections import defaultdict
groups=defaultdict(list)
with open(sys.argv[1],newline='') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        assert len(r)==10 and None not in r and None not in r.values()
        p,d,t=float(r['pressure']),float(r['depth']),float(r['Myr'])
        period,tilt=float(r['period']),float(r['tilt_final'])
        assert all(map(math.isfinite,[p,d,t,period,tilt]))
        assert abs(abs(round(period))-245)<=6 and abs(abs(math.cos(math.radians(tilt)))-1)<.01
        groups[p,d].append(r)
expected={(.5,210/887):341.474,(.5,480/887):845.079,
          (4,240/887):125.402,(4,480/887):185.555}
assert len(groups)==4
for (p,d),expect in expected.items():
    matches=[rs for (p_,d_),rs in groups.items() if p_==p and abs(d_-d)<1e-12]
    assert len(matches)==1
    rs=matches[0]
    assert {(r['method'],r['rtol']) for r in rs}=={
      ('BDF','1e-05'),('BDF','1e-07'),('Radau','1e-05'),('Radau','1e-07'),
      ('published-entry','default')}
    assert len(rs)==5
    tight=[float(r['Myr']) for r in rs if r['rtol']=='1e-07']
    assert max(tight)-min(tight)<.020 and all(abs(x-expect)<.12 for x in tight)
    assert all(abs(float(r['Myr'])-expect)<3 for r in rs if r['rtol']=='default')
print('Four paired branches: duration, spin class, and solver agreement verified.')
