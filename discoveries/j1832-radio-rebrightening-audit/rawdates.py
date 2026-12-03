import pickle,builtins,numpy as np
from datetime import datetime,timezone,timedelta
from pathlib import Path
ALLOWED={('numpy.core.multiarray','_reconstruct'):np._core.multiarray._reconstruct,('numpy._core.multiarray','_reconstruct'):np._core.multiarray._reconstruct,('numpy.core.multiarray','scalar'):np._core.multiarray.scalar,('numpy._core.multiarray','scalar'):np._core.multiarray.scalar,('numpy','ndarray'):np.ndarray,('numpy','dtype'):np.dtype,('builtins','slice'):slice}
class ReadArrays(pickle.Unpickler):
 def find_class(self,m,n):
  if (m,n) not in ALLOWED:raise pickle.UnpicklingError((m,n))
  return ALLOWED[m,n]
p=[]
for k in Path('ids.txt').read_text().split():
 fname='inputs/SB'+k+'.pkl'
 with open(fname,'rb') as f: a=ReadArrays(f).load()
 assert type(a) is dict and all(type(sl) is slice for sl in a['pulses'])
 for sl in a['pulses']:
  x=a['TIMES_GPS'][sl]; y=a['BCDEL'][sl]; s=a['Imean'][sl]; assert len(x)==len(y)==len(s)
  try: j=np.nanargmax(s)
  except: j=len(x)//2
  p.append((k,len(x),x[j],x[j]+y[j]))
print(len(p))
assert len(p)==87 and p[24][0]=='58753' and p[25][0]=='60091'
for i in [0,14,15,24,25,35,36,79,86]:
 k,n,g,b=p[i]
 u=datetime(1980,1,6,tzinfo=timezone.utc)+timedelta(seconds=float(g)-18)
 print(i,k,n,u.isoformat(),44244+(g-18)/86400)
for i,j in [(14,15),(24,25),(0,86),(4,86)]:
 dt=(p[j][2]-p[i][2])/86400
 print(i,j,dt,'150/days',150/dt,'2656/(150/days)',2656.25325*dt/150)
