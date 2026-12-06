import fitz,numpy as np,csv
p=fitz.open('gaia.pdf')[17]; ds=p.get_drawings()
o=list(csv.DictReader(open('orbits.csv')))[0]; x0,y0=423.13931,160.6247; sxy=247.5795
def have(d,col,e=.001,key='color'):
 return d.get(key) is not None and max(abs(a-b) for a,b in zip(d[key],col))<e
top=[d for d in ds if have(d,(.8,)*3) and d['width']>.7 and 1929<=d['seqno']<=3331]
g=np.array([[tuple(d['items'][0][1]),tuple(d['items'][0][2])] for d in top]);assert len(g)==1403
p2=g.mean(1)
wh=np.c_[(x0-p2[:,0])/sxy,(y0-p2[:,1])/sxy]
dif=g[:,0]-g[:,1];dif=-dif/sxy
sd=np.linalg.norm(dif,axis=1)/2
u=dif/(2*sd[:,None])
blue=[d for d in ds if have(d,(.255,.412,.882),.002,'fill') and len(d['items'])==8 and d["seqno"]>=8472]
assert len(blue)==1409,len(blue)
bb=np.array([((r.x0+r.x1)/2,(r.y0+r.y1)/2) for r in [d['rect'] for d in blue]])
t=2015+(bb[:,0]-119.46782)/76.644257
res=(328.9798584-bb[:,1])/43.16723
bars=[d['rect'] for d in ds if have(d,(.5,)*3) and abs(d['width']-.52625)<.003 and len(d['items'])==1]
assert len(bars)==1409
sy=np.array([r.height/2/43.16723 for r in bars])
de=np.deg2rad
ph=de(float(o['omega']))+2*np.pi*(t-float(o['T0']))/float(o['P_year'])
N=de(float(o['OMEGA']));i=de(float(o['i']))
orbit=float(o['a1'])*np.c_[np.sin(N)*np.cos(ph)+np.cos(N)*np.cos(i)*np.sin(ph),np.cos(N)*np.cos(ph)-np.sin(N)*np.cos(i)*np.sin(ph)]
projection=wh@u.T
crossmodel=orbit@u.T
D=abs((projection.diagonal()[None,:]-crossmodel)+res[:,None])
S=abs(sy[:,None]-sd[None,:])
# Largest monotone set of matches in the two vector drawing streams.
# Compatible matches satisfy both independently calibrated projections and error bars.
G=(D<.00025)&(S<.000015)
tree=[(-1,1e99,())]*(len(u)+1)
tree[0]=(0,0,())
for r in range(len(t)):
 all_updates=[]
 for c in np.flatnonzero(G[r]):
    length,neg,route=max(tree[:c+1],key=lambda w:(w[0],w[1]))
    all_updates.append((c+1,(length+1,neg-(D[r,c]+10*S[r,c]),route+((r,c),))))
 for c,item in all_updates:
    if item[:2]>tree[c][:2]:tree[c]=item
_,_,route=max(tree,key=lambda w:(w[0],w[1]))
r,c=np.array(route).T
print('validated',len(r),'unique candidates',G.sum(),'max projection error',max(D[r,c]),'max sigma error',max(S[r,c]))
print('unmatched decision',len(t)-len(r),np.quantile(res[np.setdiff1d(np.arange(len(t)),r)],[0,.1,.5,.9,1]),'all residuals',np.quantile(res,[0,.1,.5,.9,1]))
np.savetxt('monotone-projections.tsv',np.c_[r,t[r],-u[c],sy[r],res[r],-projection.diagonal()[c]],fmt='%.11g',header='id ju_year east_scan north_scan uncertainty_mas residual_mas projection_mas')
good=np.loadtxt('monotone-projections.tsv')
ids=good[:,0].astype(int)
from scipy.spatial import cKDTree
dt,ix=cKDTree(t[ids,None]).query(t[:,None],k=2)
new=np.setdiff1d(np.arange(len(t)),ids)
diff=(t[new]-t[ids[ix[new,0]]])*365.25*24*60
raw=good[ix[new,0]]
print('unmatched rows, nearest matched distance in minutes', len(new), max(abs(diff)))
# Leave-one-out direction holdout on retained samples, limited to actual observed angles.
def nearest_missing(threshold):
    allowed=dt[:,0]*365.25*24*60 <=threshold
    hold=good[ix[ids,1],2:4]
    dots=np.sum(good[:,2:4]*hold,axis=1)
    selected=dt[ids,1]*365.25*24*60<=threshold
    print('leave one out',threshold,selected.sum(), np.quantile(np.rad2deg(np.arccos(np.clip(dots[selected],-1,1))),[.5,.95,1]))
    assert np.sum(dots[selected]<.995)<1
    u0=good[ix[:,0],2:4]
    obs=res+np.sum(u0*orbit,axis=1)
    out=np.c_[np.arange(len(t)),t,u0,sy,res,obs];out[ids]=good
    valid=allowed.copy();valid[ids]=True
    print('full',valid.sum(),'inferred',valid.sum()-len(ids))
    np.savetxt('complete-projections.tsv',out[valid],fmt='%.11g',header='id ju_year east_scan north_scan uncertainty_mas residual_mas projection_mas')
nearest_missing(1.7)
