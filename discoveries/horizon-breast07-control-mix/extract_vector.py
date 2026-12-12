import fitz
from math import isclose
pdf=fitz.open('loibl.pdf')
for i in (5,7,9):
 p=pdf[i]
 gs=sorted([d for d in p.get_drawings() if d['type']=='s' and len(d['items'])>80 and d['rect'].width>350 and d['color'] and abs(d['color'][0]-.471)<.002],key=lambda a:a['rect'].x0)
 assert len(gs)==2
 for j,d in enumerate(gs):
  r=d['rect']
  words=p.get_text('words')
  cen=lambda w:(w[0]+w[2])/2
  wx=[w for w in words if w[4]=='24' and 470<w[1]<480 and abs(cen(w)-(419 if j==0 else 1093))<5]; assert len(wx)==1
  w1=[w for w in words if w[4]=='1.0' and 155<w[1]<175 and abs(w[0]-(109 if j==0 else 782))<5]; assert len(w1)==1
  w2=[w for w in words if w[4]=='0.2' and 390<w[1]<410 and abs(w[0]-(109 if j==0 else 782))<5]; assert len(w2)==1
  x24=cen(wx[0]); one=d['items'][0][1].y
  height=(w2[0][1]-w1[0][1])/.8
  point=[]
  for month in (12,18,24):
   x=(x24-r.x0)*month/24+r.x0
   ys=[]
   for t,u,v in d['items']:
    if t=='l' and min(u.x,v.x)-1e-3<=x<=max(u.x,v.x)+1e-3:ys.extend([u.y,v.y] if abs(u.x-v.x)<1e-4 else [u.y+(v.y-u.y)*(x-u.x)/(v.x-u.x)])
   if not ys:raise ValueError((i,j,x))
   point.append(tuple(round(1-(y-one)/height,5) for y in ys))
  print(i,j,round(r.x0,2),round(x24,2),round(one,2),round(height,2),point)
