import fitz,numpy as np
import hashlib, sys
from pathlib import Path
pdf = Path(sys.argv[1])
digest = hashlib.sha256(pdf.read_bytes()).hexdigest()
if digest != 'bca51d105220e78932a2af6133eceee07ad1a9d6fd909ddcbc6e07034d9e9cdb':
    raise SystemExit(f'Unexpected PDF checksum: {digest}')
D=fitz.open(pdf)
for name,pn,n,left,model,right in [('Izanamisia',5,95,1234,1829,2654),('Acherysia',5,56,4344,4731,5302),('Figure5a',7,80,1198,1707,2409),('Figure5b',7,90,4095,4654,5432)]:
 d=D[pn].get_drawings()
 def coord(z):r=z['rect'];return np.array([(r.x0+r.x1)/2,(r.y0+r.y1)/2])
 ly=-np.array([coord(i)[1] for i in d[left:left+n]])
 yl=np.array([coord(i)[0] for i in d[left:left+n]])
 ml=-np.array([coord(i)[1] for i in d[model:model+n]])
 xm=np.array([coord(i)[0] for i in d[model:model+n]])
 assert np.max(abs(yl-xm))<.001
 ld=np.array([i['rect'].height for i in d[left:left+n]])
 rb=np.array([np.array(list(i['items'][0][1]))-np.array(list(i['items'][0][2])) for i in d[right:right+n]])
 rc=np.array([coord(i) for i in d[right:right+n]])
 # Both printed axes increase in the negative PDF coordinate directions.
 sc=np.sqrt(np.linalg.lstsq(rb**2,ld**2,rcond=None)[0]);v=-rb*sc
 norm=np.linalg.norm(v,axis=1);u=v/norm[:,None]
 assert np.max(abs(ld/norm-1))<2e-4
 y=np.sum((-rc*sc)*u,axis=1)
 N=np.c_[np.ones(n),u]
 M=np.c_[N,ly,ml]
 z=np.linalg.lstsq(M,y,rcond=None)[0]
 def rms(a):
  q=a-N@np.linalg.lstsq(N,a,rcond=None)[0];return np.sqrt(np.mean(q*q)),np.max(abs(q))
 print(name,n,'scale',sc,'coeffs',z[-2:],'direct RMS/max',rms(y-ly),'reflection RMS/max',rms(y+ly-2*ml))
 assert max(abs(z[-2:] - [-1,2])) < 0.001
 assert rms(y+ly-2*ml)[0] < 0.001 and rms(y-ly)[0] > 2
