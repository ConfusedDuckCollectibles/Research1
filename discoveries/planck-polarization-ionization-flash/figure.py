"""Replay three mass-weighted ionization histories from arXiv:2611.16005v1 Figure 1."""
import json, sys
import fitz
from scan import BASE,ys,np,tauquad,cmb,sims
page=fitz.open(sys.argv[1])[2]
drawings=page.get_drawings()
grid=[drawings[i]['items'][0] for i in [2,5,26,31]]
px0=grid[0][1].x
dx=(grid[1][1].x-px0)/5
y0=grid[2][1].y
dy=(y0-grid[3][1].y)/.2
def path(index):
  items=drawings[index]['items']
  assert len(items)==84 and all(e[0]=='l' for e in items)
  v=[items[0][1]]+[e[2] for e in items]
  z,x=(np.array([[5+(p.x-px0)/dx,(y0-p.y)/dy] for p in v]).T)
  assert 32.0<z[-1]<32.1 and z[0]==5
  return z,x
z0,x0=path(76)
z1,x1=path(77)
z2,x2=path(78)
assert .22 < np.interp(23,z1,x1) < .24
for hx in ('no-flash','flash','minihalos','flash-0.09'):
 for rstep in (.5,.34,.25):
  for hold in (0,1):
    for hestep in (3.,3.5):
      xx = z0 if hx!='minihalos' else z2
      hxx = x0 if hx=='no-flash' else (x2 if hx=='minihalos' else x1)
      z=np.unique(np.r_[np.arange(0,5,rstep),xx[::(2 if rstep>.49 else 1)],33.,37.,45.,55.])
      neutral_tail=np.maximum(.00021,1e-10+0*z)
      a=np.interp(z,z0,x0,left=1,right=0)
      b=np.interp(z,xx,hxx,left=1,right=0)
      he=ys*.5*(1+np.tanh((hestep-z)/.35))
      xx0=(1+ys)*a+he
      xx1=(1+ys)*b+he
      if hx=='flash-0.09':
         f=(.09-tauquad(z,xx0))/tauquad(z,xx1-xx0)
         xx1=xx0+f*(xx1-xx0)
      tau0=tauquad(z,xx1)
      p=BASE.copy()
      if hold:p['A_s']*=np.exp(2*(tau0-.054))
      xx1=np.maximum(xx1,neutral_tail);xx1[-1]=0
      zs=','.join(f'{v:.4g}' for v in z)
      xs=','.join(f'{v:.5g}' for v in xx1)
      assert max(len(zs),len(xs))<1024
      p.update(reio_parametrization='reio_inter',reio_inter_num=len(z),reio_inter_z=zs,reio_inter_xe=xs,reionization_z_start_max=56.)
      tau,dl=cmb(p)
      print(json.dumps({'point':[hx,rstep,hold,hestep],'tau':tau,'tau_quad':tau0,'ll':sims(dl),'dl':dl.tolist()}),flush=True)
