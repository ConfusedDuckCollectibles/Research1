from compare import *
from scipy.integrate import quad
p=fitz.open('cf.pdf')[7]
cfs=[d for d in p.get_drawings() if len(d['items'])==14 and d['color'] and 85<d['rect'].x0<96 and d['rect'].x1<280 and 235<d['rect'].y0<500]
assert len(cfs)==12
Hs=np.arange(74.6,76.61,.4)
Radii=np.arange(20,301.,20)
assert len(Hs)==6
ys=np.array([[v['items'][0][1].y, *[s[2].y for s in v['items']]] for v in cfs]).reshape(2,6,15)
zero=np.array([292.47613525,423.17242432])
scale=np.array([25.36694336,25.58435059])/200
vsrc=(zero[:,None,None]-ys)/scale[:,None,None]
ext=np.array([np.polyval(np.polyfit(Hs,vv,1),H) for vals in vsrc for vv in vals.T]).reshape(2,15)
dz=np.asarray([brentq(lambda zz: R(zz)*H/100-d,0,.16) for d in Radii[1:]])
down=[]
for dd in doc[4].get_drawings():
    if dd['color'] and max(dd['color'])<.01 and abs((dd['width'] or 0)-.4923)<.0001 and len(dd['items'])==1:
        t,a,b=dd['items'][0]
        if t=='l' and a.x==b.x and a.x<80 and 120<a.y<188:
            z=(a.x-64.03271484375)*2.5/(284.89227294921875-64.03271484375)
            k=2000/(156.0275-146.98138)
            down.append((z,(156.0275-(a.y+b.y)/2)*k,abs(a.y-b.y)*k/2))
zz,Y,S=np.array(down).T
assert max(abs(zz-dz))<4e-4, max(abs(zz-dz))
print("z discrepancy max",max(abs(zz-dz)))
print('r,y,s, extRaw, extCorrected')
print(np.c_[Radii[1:],Y,S,ext[:,1:].T].round(2))
print('rmse raw corr',np.sqrt(np.mean((Y-ext[:,1:])**2,axis=1)))
print('fraction of extrapolated profile relative to @75.8 difference', np.c_[Radii[1:],ext[1,1:]-vsrc[1,3,1:]].round(2))
for i in range(2):
 h,v,d,p=curves(i)
 def vc(z): return v(z)*(R(z)**2)*C/H/ez(z)
 avg=np.array([3*quad(vc,0,z,epsabs=10,epsrel=1e-6,limit=200)[0]/R(z)**3 for z in zz])
 corr=np.array([3*quad(lambda x:vc(x)*ez(z)*fz(z)*Gr(z)/(1+z)/(ez(x)*fz(x)*Gr(x)/(1+x)),0,z,epsabs=10,epsrel=1e-6,limit=200)[0]/R(z)**3 for z in zz])
 print('fig',i+1,'chisq point, lightcone avg, equal-time avg',*[float(np.sum(((Y-q)/S)**2)) for q in [v(zz),avg,corr]])
 print('at 100/160/240/300:')
 for j in [3,6,10,13]:
  print(Radii[1:][j],zz[j],*(round(q[j],1) for q in [Y,S,v(zz),avg,corr]))
print('input PDF paths are digitization sources, not raw velocity catalogs')
