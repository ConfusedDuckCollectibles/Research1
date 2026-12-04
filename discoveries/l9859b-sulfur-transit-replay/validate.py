import numpy as np
from contrast_extra import estimate,summarize
x,p=np.load('tpl.npz')['2'].T
for f in range(1,5):
 D=np.load(f'v{f}.fits.curves.npz')
 for d in (0,1):
  t,m,B,w=[D[k+str(d)] for k in 'tmbw']
  q=np.trapezoid(np.interp(w[:,None]+np.linspace(-.02,.02,501),x,p),dx=1/500,axis=1)
  q=q-q.mean()
  inject=B*(1-1e-6*q[:,None]*m[None,:])
  result=[]
  for h in (100,640):
   for deg in (1,2,3):
    s=estimate(t,m,B,w,3,deg,5,True,first=h)[0]
    r=estimate(t,m,inject,w,3,deg,5,True,first=h)[0]-s
    assert .988<r<1.012,(h,deg,r)
    result.append(r)
  print(f,d,np.round(result,5))
