import fitz,re
import numpy as np
D=fitz.open('04307.pdf')
def axis_and_shaded():
 p=D[3]; ds=p.get_drawings()
 horizontal=[v['rect'] for v in ds if v['type']=='s' and v['color']==(0.,0.,0.) and v['rect'].x0>300 and v['rect'].y0<230 and v['rect'].height<1e-4 and v['rect'].width>150]
 a,b=horizontal[0].x0,horizontal[0].x1
 P=sorted([v['rect'] for v in ds if v['type']=='f' and v['fill'] is not None and min(v['fill'])<.1 and len(v['items'])>1000],key=lambda z:z.x0)
 assert len(P)==2
 f,q=[np.array([r.x0-a,r.x1-a])/(b-a) for r in P]
 odds=lambda x:x/(1-x)
 rho=odds(f)/odds(q)
 return q,f,rho
p=D[4]
ds=p.get_drawings()
B=[v['rect'] for v in ds if v['type']=='s' and v['color']==(0.,0.,0.) and v['rect'].y0<330 and v['rect'].x0>300 and v['rect'].width>150 and v['rect'].height<1e-4]
a,b=B[0].x0,B[0].x1
R=sorted([v['rect'] for v in ds if v['type']=='s' and v['color'] and min(v['color'])>.1 and .9<v['width']<1.4 and v['rect'].height<1e-4 and a<=v['rect'].x0<v['rect'].x1<=b and 83<v['rect'].y0<320],key=lambda z:z.y0)
assert len(R)==24
txt=p.get_text('words')
names=[min((abs((w[1]+w[3])/2-r.y0),w[4]) for w in txt if re.fullmatch('BH[0-9]+',w[4]) and 300<w[0]<330 and w[1]<320)[1] for r in R]
assert names==['BH'+str(i) for i in range(1,27) if i not in (4,21)]
q,f,rho=axis_and_shaded()
print('theta quantile endpoints',q,'detected quantile endpoints',f,'rho independently at endpoints',rho)
with open('factors.tsv','w') as out:
 for nm,r in zip(names,R,strict=True):
  y=np.array([r.x0-a,r.x1-a])/(b-a)
  odds=y/(1-y)*(1-q)/q
  assert abs(np.log(odds[1]/odds[0]))<0.001,(nm,odds)
  print(nm,*y,*odds,sep='\t',file=out)
