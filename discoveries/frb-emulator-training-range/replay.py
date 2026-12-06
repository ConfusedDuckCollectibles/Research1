"""Independent SVG and PDF vector readback of FRB-only wCDM red histograms."""
from pathlib import Path
import re
from itertools import combinations
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from lxml import etree
import fitz

# Axis ticks transcribed from Figure 5. Coordinates in original standalone SVG.
PANELS={
    "h0": (76.425,530.4,94.425,60,1.8),
    "wb": (152.025,454.8,161.425,.0210,20000),
    "om": (227.625,379.2,236.625,.15,180),
    "w":  (454.425,152.4,478.425,-2,24),
}
# Position in independent embedding of fig on PDF p.8, converted via black
# tick strokes in its vector content. Coordinates here are MuPDF page points.
F=fitz.open('frb.pdf')[7]
V=F.get_drawings()
def red(c): return c and max(abs(a-b/255) for a,b in zip(c,(208,73,73)))<1e-4
def black(c): return c and max(abs(a) for a in c)<1e-4

def svg_panels():
 d=etree.parse('corner.svg')
 redpaths=d.xpath('//*[local-name()="path" and @stroke="#d04949"]')
 out={}
 for key,(left,bottom,tick,offset,scale) in PANELS.items():
  cand=[]
  for p in redpaths:
   s=p.get('d','')
   m=re.match(r'M([\d.]+) ([\d.]+)',s)
   if m and abs(float(m[2])-bottom)<1e-6 and left<=float(m[1])<left+72 and len(s)>300 and not re.search('[ZCLQ]',s):
    cand.append(s)
  s,=cand
  x,y=map(float,re.match(r'M([\d.]+) ([\d.]+)',s).groups())
  bins=[]
  for code,num in re.findall(r'([HV]?)\s*([\d.]+)',s[re.match(r'M([\d.]+) ([\d.]+)',s).end():]):
   num=float(num)
   if code=='V': y=num
   else:
    if num>x: bins.append((x,num,y-bottom))
    x=num
  t1=offset+(np.asarray(bins)[:,:2]-tick)/scale
  p=np.asarray(bins)[:,2]
  p/=p.sum()
  assert len(p)==30 and np.min(p)>=0
  out[key]=(t1,p)
 return out

def pdf_panels():
 out={}
 rows={"h0":(238.3054,125.66,15), "wb":(296.2377,190.44,.0015), "om":(354.1700,241.63,.15), "w":(527.9669,415.42,1)}
 for key,(yb,x0,dt) in rows.items():
  _,_,_,val,_=PANELS[key]
  matches=[d for d in V if red(d['color']) and abs(d['rect'].y1-yb)<.003 and abs(d['rect'].x0-x0)<.02 and 59<=len(d['items'])<=61]
  d,=matches
  r=d['rect']
  ticks=[]
  # Axis ticks are directed from the baseline up into the panel.
  for t in V:
   if not black(t['color']) or not (.44<t.get('width',0)<.48):
    continue
   for s,*p in t['items']:
    if s=='l' and abs(p[0].x-p[1].x)<.001 and abs(abs(p[0].y-p[1].y)-1.5326)<.004 and abs(max(p[0].y,p[1].y)-r.y1)<.004:
     ticks.append(p[0].x)
  xf=sorted(set(round(q,4) for q in ticks if r.x0-8<q<r.x0+60))
  xf,=[x for x in combinations(xf,3) if abs(x[0]+x[2]-2*x[1])<.001]
  assert len(xf)==3,(key,xf,r)
  tick,scale=xf[0],(xf[-1]-xf[0])/(2*dt)
  bins=[]
  for code,a,b in d['items']:
   assert code=='l'
   if abs(a.y-b.y)<.001 and b.x>a.x:
    bins.append((val+(a.x-tick)/scale,val+(b.x-tick)/scale,r.y1-a.y))
  a=np.array(bins); a[:,2]/=a[:,2].sum()
  assert len(a)==30 and np.min(a[:,2])>=0
  out[key]=(a[:,:2],a[:,2])
 return out

def cdf(t,x,kind='uniform'):
 h,p=t
 if kind=='lower': return p[h[:,1]<=x].sum()
 if kind=='upper': return p[h[:,0]<x].sum()
 return np.dot(p,np.clip((x-h[:,0])/(h[:,1]-h[:,0]),0,1))

def bound(t,u):
 h,p=t; b,q=u
 n=len(h); m=len(b)
 bad=np.ones((n,m))
 for i,(l,r) in enumerate(h):
  l=max(60,l); r=min(76,r)
  if l>r: continue
  for j,(s,t) in enumerate(b):
   if t>=.04*(l/100)**2 and s<=.055*(r/100)**2:
    bad[i,j]=0
 A=lil_matrix((n+m,n*m))
 for i in range(n):
  for j in range(m):
   A[i,i*m+j]=1; A[n+j,i*m+j]=1
 pr=linprog(bad.ravel(),A_eq=A.tocsr(),b_eq=np.r_[p,q],bounds=(0,None),method='highs')
 assert pr.success,pr
 dual=np.dot(pr.eqlin.marginals,np.r_[p,q])
 assert abs(pr.fun-dual)<1e-10
 # Optimistic matching: no assumptions about where inside each bin samples lie.
 return pr.fun

def report(d):
 for key,a in d.items():
  g=np.linspace(a[0][0,0],a[0][-1,1],20001)
  q=np.interp([.16,.5,.84], [cdf(a,x) for x in g],g)
  print(key,"q",q)
 for k,lo,hi in [("h0",60,76),("om",.22,.40),("w",-1.30,.25)]:
  print(k, "outside independently", *(cdf(d[k],lo,s)+1-cdf(d[k],hi,t) for s,t in [('lower','upper'),('uniform','uniform'),('upper','lower')]))
 print("out-of-box minimum H0, physical baryon density marginals",bound(d["h0"],d["wb"]))
 for threshold in (62.10,62.5,63.,63.5):
  print('rectangle',threshold,.055*(threshold/100)**2,cdf(d["h0"],threshold,'lower')-cdf(d["wb"],.055*(threshold/100)**2,'upper')+1-cdf(d["h0"],76,'upper'))
 return bound(d["h0"],d["wb"])

if __name__=='__main__':
 s=svg_panels(); a=report(s)
 assert a>.58
 p=pdf_panels(); b=report(p)
 assert abs(a-b)<.002
 for key in s:
  assert np.max(np.abs(s[key][1]-p[key][1]))<1e-5,key
