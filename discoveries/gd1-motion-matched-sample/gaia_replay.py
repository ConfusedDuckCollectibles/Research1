import csv,sys
import io, zipfile
import numpy as np
from astropy.io import fits
archive=zipfile.ZipFile(sys.argv[1])
def data(name):
    with fits.open(io.BytesIO(archive.read('Jarvis_GD1_DESI_DR2_Zenodo/'+name+'.fits'))) as f:
        return f[1].data.copy()
x,m=(data(p) for p in ['Figure13_muphi1_stars','Figure13_tracks'])
from scipy.interpolate import CubicSpline
R=np.array([[-.4776303088,-.1738432154,.8611897727],[.510844589,-.8524449229,.111245042],[.7147776536,.4930681392,.4959603976]])
GAL=np.array([[-0.0548755604162154,-0.8734370902348850,-0.4838350155487132],[0.4941094278755837,-0.4448296299600112,0.7469822444972189],[-0.8676661490190047,-0.1980763734312015,0.4559837761750669]])
SOL=R@GAL.T@np.array([12.9,245.6,7.78])
C=float(4.740470463)
def basis(a,b):
 a,b=np.radians([a,b]); c=np.cos
 s=np.sin
 return np.array([-s(a),c(a),np.zeros_like(a)]),np.array([-c(a)*s(b),-s(a)*s(b),c(b)])
def norm(a,b):
 a,b=np.radians([a,b]);return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
def gdpm(a,b,p,q,s,t):
 e,f=basis(a,b)
 E,F=basis(s,t)
 mu=R@(e*p+f*q)
 A=np.einsum('i,ij->j',SOL,E)
 B=np.einsum('i,ij->j',SOL,F)
 return np.sum(mu*E,axis=0),np.sum(mu*F,axis=0),A,B
def view(name, a, b):
 z=data(name)
 return CubicSpline(z[a],z[b])
dmod=view('Figure2_track_jarvis','phi1','r-Mr')
track=data('Figure4_phi2_top_track')
sp=CubicSpline(track['phi2'],track['phi1'])
def predict_dist_only(p1,p2,pm1,pm2,ax,bx,D):
 h1=pm1-ax/(C*D);h2=pm2-bx/(C*D)
 return h2/h1, (h1*(p2-pm2)-h2*(p1-pm1))/np.hypot(h1,h2)
for filename in sys.argv[2:]:
    by={}
    with open(filename) as fp:
        for row in csv.DictReader(fp):
            if 'angDist' in row:
                ra,dec,ra0,dec0=[float(row[k]) for k in ['RAdeg','DEdeg','ra','dec']]
            else:
                ra,dec,ra0,dec0=[float(row[k]) for k in ['ra','dec','tra','tdec']]
            sep=np.linalg.norm(norm(ra,dec)-norm(ra0,dec0))*206265
            k=int(row['tid'])
            if k not in by or sep<by[k][0]: by[k]=(sep,row)
    o=[]
    for i,(sep, row) in sorted(by.items()):
        def rc(*keys):
          for k in keys:
           if k in row and row[k]:return float(row[k])
          return np.nan
        p=x['phi1'][i]; q=x['phi2'][i]+sp(p)
        dref=10**(.2*dmod(p)-2)
        r=lambda k:np.interp(p,m['phi1'],m[k])
        e,f,ax,bx=gdpm(np.array([rc('RAdeg','ra')]),np.array([rc('DEdeg','dec')]),np.array([rc('pmRA','pmra')]),np.array([rc('pmDE','pmdec')]),np.array([p]),np.array([q]))
        P1=float((e+ax/(C*dref))[0]);P2=float((f+bx/(C*dref))[0])
        slope,z=predict_dist_only(P1,P2,r('pm1'),r('pm2'),float(ax[0]),float(bx[0]),dref)
        o.append((int(i),sep,p,x['pm1'][i]-r('pm1'),P1-x['pm1'][i],P2-r('pm2'),slope,z,rc('e_pmRA','pmra_error'),rc('e_pmDE','pmdec_error')))
    rows=np.array(o)
    assert len(rows)==43 and max(rows[:,1])<.072 and max(abs(rows[:,4]))<.00081
    ids=rows[:,0].astype(int)
    lon=rows[:,2]
    mu=x["pm1"][ids]
    box=(rows[:,3]<-2)&(-50<lon)&(lon<0)&(-10<mu)&(mu<-7)
    neg=rows[:,3]<-2
    assert neg.sum()==28 and box.sum()==24
    assert max(abs(rows[neg,5]))<2
    for label,flag in [("negative tail",neg),("cloud box",box),("controls",~neg)]:
        r=rows[flag]
        print(label,len(r), "PM2 median/range",np.round(np.percentile(r[:,5],[50,0,100]),6),
              "cold distance-only PM2 median",round(float(np.median(r[:,6]*r[:,3])),6),
              "orthogonal median",round(float(np.median(r[:,7])),6))
