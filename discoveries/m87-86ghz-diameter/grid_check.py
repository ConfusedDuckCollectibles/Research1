import fitz, numpy as np
from scipy.integrate import trapezoid,cumulative_trapezoid
import sys
x0=40.38219451904297; x9=503.50390625
dx=(x9-x0)/90.
y0=141.5232; dy=(141.5232-121.9232)/.1
grid=np.arange(50,140.0001,.01)
def trace(z):
 points=[z['items'][0][1]]+[k[-1] for k in z['items']]
 x=np.array([50+(p.x-x0)/dx for p in points]); y=np.array([max((y0-p.y)/dy,0) for p in points]);return np.interp(grid,x,y)
def process(f):
 p=fitz.open(f)[0]
 a=p.get_drawings()
 col=[x for x in a if x['type']=='s' and len(x['items'])>25 and x['color']!=(0,0,0)]
 joint=[x for x in a if x['type']=='s' and len(x['items'])>25 and x['color']==(0,0,0)]
 for model,plts,j in zip(['ring','disk'],[col[:5],col[5:]],joint):
  Y=np.array([trace(x) for x in plts])
  J=trace(j);JJ=np.prod(Y,axis=0)
  yi=Y/Y.max(axis=1)[:,None]; prr=JJ/JJ.max(); jrr=J/J.max()
  print(f,model,'peaks',grid[np.argmax(Y,axis=1)],'joint product',grid[np.argmax(JJ)],'actual',grid[np.argmax(J)])
  print('actual norm',trapezoid(J,grid),'density part',trapezoid(Y,grid,axis=1))
  print('joint mismatch max',np.max(abs(prr-jrr)),'RMS',np.sqrt(np.mean((prr-jrr)**2)))
  D=-2*np.log(JJ.max()/np.prod(Y.max(axis=1)))
  Ddrop=[]
  for n in range(5):
   a=np.delete(Y,n,axis=0)
   Ddrop.append((-2*np.log(np.prod(a,axis=0).max()/np.prod(a.max(axis=1))),grid[np.argmax(np.prod(a,axis=0))]))
  print('common D',D,'leave out',Ddrop)
  for a,b in [(1,3),(2,3),(1,2)]:
   za=Y[a];zb=Y[b]
   cdf=cumulative_trapezoid(zb,grid,initial=0)/trapezoid(zb,grid)
   PP=trapezoid(za*cdf,grid)/trapezoid(za,grid)
   print('pair',a,b,PP,'profile delta',-2*np.log(np.max(za*zb)/(za.max()*zb.max())))
if __name__=="__main__":
 for p in sys.argv[1:]:process(p)
