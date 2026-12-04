"""Read vector markers in Fig. 2(a) of the pinned public preprint, not raw Gaia epochs."""
import hashlib,sys
import fitz
import numpy as np
path=sys.argv[1] if len(sys.argv)>1 else '2612.06217.pdf'
assert hashlib.sha256(open(path,'rb').read()).hexdigest()=='bca51d105220e78932a2af6133eceee07ad1a9d6fd909ddcbc6e07034d9e9cdb'
pdf=fitz.open(path)
d={z['seqno']:z for z in pdf[5].get_drawings()}
def center(k):
    r=d[k]['rect'];return np.array([(r.x0+r.x1)/2,(r.y0+r.y1)/2])
def h(k):return d[k]['rect'].height/2
def centers(r):return np.array([center(i) for i in r])
def years(x):return 2014+(x-center(2838)[0])/(center(2850)[0]-center(2838)[0])
obs=centers(range(1664,1759))
cir=centers(range(1760,1950,2))
assert np.max(abs(obs-cir)) < .0003
ag=centers(range(2187,2282)); mo=centers(range(2282,2377))
assert np.max(abs(obs[:,0]-ag[:,0]))< .0002 and np.max(abs(obs[:,0]-mo[:,0]))<.0002
s=(299.562255859375-240.30953979492188)/20
y0=269.9359130859375
al=(y0-obs[:,1])/s
al_e=np.array([h(i) for i in range(1664,1759)])/s
model=(y0-mo[:,1])/s;base=(y0-ag[:,1])/s
# Recover the signed scan orientation from the endpoints of Fig. 2(a)'s drawn
# uncertainty line segments and the two right-panel axis scales. Do not
# use their midpoints: the across-scan position is filled in by the authors' model.
sx=(center(3728)[0]-center(3748)[0])/5
sy=(center(3883)[1]-center(3915)[1])/40
angles=[];err=[]
for k in range(4014,4109):
    token,p,q=d[k]['items'][0]
    assert token=='l'
    v=(np.array(list(p))-np.array(list(q)))/np.array([-sx,-sy])
    angles.append(v/np.linalg.norm(v));err.append(np.linalg.norm(v)/2)
assert max(abs(np.array(err)-al_e))<8e-6
scan=np.array(angles)
np.savetxt('rawdir.csv',scan,delimiter=',',fmt='%.12g')
np.savetxt('astvector.csv',np.column_stack((years(obs[:,0]),al,al_e,model,base)),delimiter=',',fmt='%.12f',
           header='year,along_scan_mas,uncertainty_mas,published_lensed_mas,published_agis_mas',comments='')
g=centers(range(649,838,2)); r=centers(range(1377,1566,2))
assert np.max(abs(g[:,0]-r[:,0])) < .0002 and np.max(abs(g[:,0]-obs[:,0]))<.0003
bars=[i for i,z in d.items() if 1070<i<1664 and z['type']=='s' and z['color']==(0.,0.,0.)
      and len(z['items'])==1 and z['rect'].width<1e-6 and abs((z['width'] or 0)-.692)<.002]
bc=centers(bars); dist=np.linalg.norm(r[:,None,:]-bc[None,:,:],axis=2)
match=np.argmin(dist,axis=1)
assert len(set(match))==95 and np.max(np.min(dist,axis=1)) < .0003
gs=(center(172)[1]-center(136)[1])/.6
rs=(204.8730926513672-174.4237823486328)/.1
mag=18+(g[:,1]-center(148)[1])/gs
eg=np.array([h(bars[i]) for i in match])/rs
rg=(r[:,1]-189.6484375)/rs
np.savetxt('photvector.csv',np.column_stack((years(g[:,0]),mag,eg,rg)),delimiter=',',fmt='%.12f',
           header='year,g_mag,uncertainty_mag,published_g_residual',comments='')
