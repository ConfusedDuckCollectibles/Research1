"""Independent aggregate count derivation from plotted censor marks and risk table."""
import fitz
from fractions import Fraction as F
doc=fitz.open('eu.pdf')
p=doc[11]
sh=p.get_drawings()
colors=[]
for w in sh:
 if len(w['items'])>100 and w['rect'].y0<120: colors.append(w['color'])
rs=([248,240,237,228,215,207,193,181,164,149,129,100,76,49,32,16,11,5,4,0],
    [252,236,219,197,172,147,133,112,95,80,69,52,35,25,15,10,5,4,0,0])
marks=[]
for col in colors:
 xs=[]
 for s in sh:
  b=s['rect']
  if 109<b.y0<219 and b.x0>=164 and b.x1<501 and abs(b.width-3.88)<.05 and b.height<1e-5 and s['color']==col and len(s['items'])==1:
    xs.append((b.x0+b.x1)/2)
 marks.append(xs)
assert [len(xs) for xs in marks]==[124,83],list(map(len,marks))
pairs={}
for m in (3,6,9,10,11,12):
  x=166.33486938476562+17.451012*m
  counts=[sum(v<x for v in xs) for xs in marks]
  assert min(abs(v-x) for xs in marks for v in xs)>.01
  row=[(r[0],r[m],r[0]-r[m]-z,z) for r,z in zip(rs,counts)] # N, known alive, known dead, censored
  pairs[m]=row
  a,b=row
  low=F(a[1],a[0])-F(b[1]+b[3],b[0])
  high=F(a[1]+a[3],a[0])-F(b[1],b[0])
  print(m,row,f'difference bounds {float(low)*100:+.6f} to {float(high)*100:+.6f} pp')
assert [v[2] for v in pairs[6]]==[55,109]
assert [v[2] for v in pairs[9]]==[84,149]
assert [v[2] for v in pairs[11]]==[106,166]
assert [v[2] for v in pairs[12]]==[112,169]
a,b=pairs[12]
reversals=[(x,y) for x in range(1+a[3]) for y in range(1+b[3])
           if (a[1]+x)*b[0]<=(b[1]+y)*a[0]]
print('12-month reversal: requires',min(y for x,y in reversals),'control unknown survivors, permits at most',max(x for x,y in reversals),'daraxonrasib unknown survivors;',len(reversals),'reversing assignments of',(a[3]+1)*(b[3]+1),'count pairs (not a probability)')
