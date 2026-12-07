import fitz,numpy as np,sys
from collections import defaultdict
for path in sys.argv[1:]:
 d=fitz.open(path)[0]
 shapes=d.get_drawings(); raw=[]; mods=[[],[]];bars=[]
 for g in shapes:
  r=g['rect'];x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2
  if not 70<x<365 or not 220<y<390:continue
  n=len(g['items']);cl=g['color'];f=g['fill']
  if n==8 and cl==f==(0.,0.,0.) and not ('izanamisia' in path and g['seqno']==2761):raw.append((x,y,r.width,g['seqno']))
  if n==8 and cl and cl[0]==0 and cl[1]>.4 and f:mods[0].append((x,y))
  if n==8 and cl and cl[0]>.9 and cl[1]<.3 and f:mods[1].append((x,y))
  if n==1 and cl==(0.,0.,0.) and f is None and r.width<.001 and r.height>.01:bars.append((x,y,r.height,g['seqno'],g['width']))
 print(path,'counts',len(raw),[len(v) for v in mods],len(bars),'raw',raw[:2],'mods',[v[:2] for v in mods],'bars',bars[:3])
 R=[]
 for x,y,_,q in raw:
  C=[b for b in bars if abs(b[0]-x)<.0002 and abs(b[1]-y)<.01]
  if len(C)!=1:
   print('bars ambiguity',x,y,len(C));continue
  old,new=[min(v,key=lambda m:abs(m[0]-x)) for v in mods]
  assert abs(x-old[0])<.0002 and abs(x-new[0])<.0002
  h=C[0][2]/2
  R.append([x,y,old[1],new[1],h])
 R=np.asarray(R)
 if not len(R):continue
 dx=R[:,0]; e=(R[:,1,None]-R[:,2:4])/R[:,4,None]
 gain=e[:,0]**2-e[:,1]**2
 print('pairs',len(R),'chi2',np.sum(e*e,0),'sum delta',gain.sum(),'median delta',np.median(gain), 'top pos', sorted(gain,reverse=True)[:10])
 print('drop largest five and ten',gain.sum()-sum(sorted(gain,reverse=True)[:5]),gain.sum()-sum(sorted(gain,reverse=True)[:10]))
 np.savetxt(path.split('/')[-1].replace('.pdf','-score.txt'),np.column_stack((R,e,gain)))
