import fitz
import csv
from pathlib import Path
p=fitz.open("Figures_Official/Fig24_gR_PvalueMinimum_ASF.pdf")[0]
draw=p.get_drawings()
# Tick at sqrt(s)=17.0: (x varying horizontal in rotated PDF, unrotated y=236.292);
# choose g_R = 1.00 at x=315.423. Derive scales from exact major tick segments.
ticks=[]
for d in draw:
 r=d["rect"]
 if d["color"]==(0.,0.,0.) and len(d["items"])==1 and d["items"][0][0]=='l':
  if abs(r.x1-369.847)<.001 and 9.7<r.width<9.9 and r.height<.001: ticks.append(r.y0)
mt=sorted(set(round(v,3) for v in ticks)); assert len(mt)==6,mt
def mass(y):return 16.4+(mt[-1]-y)/(mt[-1]-mt[0])
gx=sorted(set(round(d['rect'].x0,3) for d in draw if d["color"]==(0.,0.,0.) and len(d["items"])==1 and d["items"][0][0]=='l' and d['rect'].width<.001 and abs(d['rect'].y1-487.630)<.003 and 12<d['rect'].height<14))
assert len(gx)==7,gx
scale=(gx[-1]-gx[0])/.12
def response(x):return .98+(gx[-1]-x)/scale
dat=[];green=[]
for d in draw:
 r=d["rect"]; x=(r.x0+r.x1)/2; y=(r.y0+r.y1)/2
 if d['fill'] and abs(r.height-6.498)<.02 and x>200:
  if d['fill'][1]>0:green.append((y,x));continue
  sc=1 if len(d['items'])==2 else 2
  masked=bool(d['fill'][0])
  l=[e['rect'] for e in draw if e['type']=='s' and len(e['items'])==1 and e['color']==d['fill'] and abs(e['rect'].y0-y)<.003 and e['rect'].height<.003 and 12<e['rect'].width<30]
  assert len(l)==2,(len(l),x,y,l)
  lo=min(t.x0 for t in l);hi=max(t.x1 for t in l)
  assert abs(x-(lo+hi)/2)<.002
  dat.append([mass(y),sc,int(masked),response(x),(hi-lo)/scale/2,y])
assert len(dat)==len(green)==42
with open('observations.csv','w') as fp:
 w=csv.writer(fp);w.writerow(['energy_mev','scan','masked','gR','sigma','published_signal_fit']);
 for s,sc,m,r,sig,y in sorted(dat):
  yy,x=min(green,key=lambda v:abs(v[0]-y));assert abs(yy-y)<.003
  w.writerow([f'{s:.7f}',sc,m,f'{r:.7f}',f'{sig:.7f}',f'{response(x):.7f}'])
print(mt,gx,scale)
