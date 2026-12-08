import csv,math
from pathlib import Path
S=Path('earth-horizons.txt').read_text().split('$$SOE')[1].split('$$EOE')[0]
D=list(csv.reader(S.strip().splitlines()))
v=[tuple(float(k) for k in D[i][2:5]) for i in (0,67)]
h=[v[1][j]-v[0][j] for j in range(3)]
a,b=map(math.radians,[6.056240864856082,-57.267819977459006])
q=(math.cos(b)*math.cos(a),math.cos(b)*math.sin(a),math.sin(b))
t=sum(x*y for x,y in zip(h,q))
P=math.sqrt(sum((h[j]-t*q[j])**2 for j in range(3)))
print('JPL TDB snapshots:',D[0][1],D[67][1]);print('Transverse Earth baseline AU:',P)
for r in [500,600,700]:
 ds=math.degrees(math.atan(P/r))*3600
 # Bound true travel on the short time span, with solar G*M=4pi² AU³/year²
 rmin=(r**1.5-1.5*math.sqrt(8*math.pi**2)*(67/365.25))**(2/3)
 omeg=math.sqrt(8*math.pi**2/rmin**3)*(67/365.25)
 print(f'{r=}: parallax {ds:.3f}", maximum orbital angle {math.degrees(omeg)*3600:.3f}"')
