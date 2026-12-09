"""Digitize Figure 5 high S1c panel, then exactly enumerate its binned null."""
import math,itertools
from scipy.stats import norm,poisson
import fitz
from pathlib import Path
import sys
from hashlib import sha256
PDF=Path(sys.argv[1] if len(sys.argv)>1 else 'lz.pdf')
assert sha256(PDF.read_bytes()).hexdigest()=="54ae96529a3765ea5e285e9fc225b5517d594aebc4d6e272125a2d6254609dbd"
doc=fitz.open(PDF)
p=next(p for p in doc if '0.0106' in p.get_text())
draw=p.get_drawings()
def typical(rgb,n):
   paths=[d for d in draw if d.get('type')=='s' and d.get('color')==rgb and 285<d['rect'].y0<315 and len(d['items'])>n]
   assert len(paths)==1
   return paths[0]
B=typical((0.,0.,1.),48)
brown=next(d.get('color') for d in draw if (d.get('dashes') or '').startswith('[ 2.938') and 285<d['rect'].y0<288)
S=typical(brown,35)
points=[d for d in draw if d['type']=='fs' and d['fill']==(0.,0.,0.) and len(d['items'])==8 and d['rect'].width<2 and 272<d['rect'].y0<274 and d['rect'].x0>400]
assert len(points)==1
dot=points[0]['rect']
zero=(dot.y0+dot.y1)/2
left=344.053
step=6.52155
xs=[left+step*(k+.5) for k in range(32)]
idx=min(range(32),key=lambda j:abs(xs[j]-(dot.x0+dot.x1)/2))
# Axis ticks of 10^0 and 10^-6 provide the independent zero+scale calibration.
ticks=[]
for d in draw:
 for it in d['items']:
    if it[0]!='l':continue
    a,b=it[1:]
    if abs(a.y-b.y)<1e-4 and abs(a.x-b.x)<4 and min(a.x,b.x)<344.1<max(a.x,b.x) and 273< a.y <330:
        ticks.append(a.y)
assert any(abs(v-zero-6*9.21805)<0.0003 for v in ticks)
ydec=9.21805
def read(d):
    y=[None]*32
    for _,a,b in (it for it in d['items'] if it[0]=='l'):
        if abs(a.y-b.y)>1e-5 or abs(a.x-b.x)<.001:continue
        for j,x in enumerate(xs):
            if min(a.x,b.x)<x<max(a.x,b.x):
                assert y[j] is None or y[j]==a.y
                y[j]=a.y
    return [0 if v is None or v>340 else 10**((zero-v)/ydec) for v in y]
b=read(B);s=read(S);P=[x/sum(s) for x in s];n=sum(b)
print('event x bin, b, P, integrated B',idx, b[idx],P[idx],n)
for j,x in enumerate(xs):
   if b[j] or P[j]:print(j, f'{b[j]:.8g}',f'{P[j]:.8g}', f'{P[j]/b[j]:.4f}' if b[j] else 'inf')
assert .0097<n<.0099
if len(sys.argv)>2:
    requested=float(sys.argv[2]); b=[x*requested/n for x in b]; n=sum(b)
def T(ids):
    r=[P[i]/b[i] for i in ids]
    if sum(r)<=1:return 0.
    lo,hi=0.,float(len(r))
    for k in range(46):
        z=(lo+hi)/2
        if sum(v/(1+z*v) for v in r)>1:lo=z
        else:hi=z
    h=(lo+hi)/2
    return 2*(sum(math.log1p(h*v) for v in r)-h)
t=T([idx])
tail=0.
for k in range(1,4):
    subtotal=0.
    for ids in itertools.combinations_with_replacement([j for j in range(32) if b[j]>0],k):
        if T(ids)>=t-1e-10:
            prod=math.prod(b[j] for j in ids)/math.prod(math.factorial(ids.count(j)) for j in set(ids))
            subtotal+=prod
    tail+=subtotal*math.exp(-n)
    print('tail contribution',k,subtotal*math.exp(-n))
print('t',t,'sqrt_t',math.sqrt(t),'Gaussian p',norm.sf(math.sqrt(t)),'exact binned p bracket',tail,tail+poisson.sf(3,n),'z',norm.isf(tail))
# Independent enumeration sandwich from the single-event likelihood-ratio order.
g=sum(v for j,v in enumerate(b) if v and P[j]/v>=P[idx]/b[idx]-1e-10)
simple=-math.expm1(-g)
assert simple<=tail+poisson.sf(3,n)+1e-12 and simple+poisson.sf(1,n)>=tail-1e-12
print('one-or-more high-ratio event probability, lower bound',simple)
