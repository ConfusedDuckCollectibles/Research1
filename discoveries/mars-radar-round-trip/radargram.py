import argparse, hashlib, zipfile
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('morgan_archive')
args=p.parse_args()
with open(args.morgan_archive,'rb') as f:
    assert hashlib.file_digest(f,'md5').hexdigest()=='ea692e367510db35bba4dc70b6ff1804'
with zipfile.ZipFile(args.morgan_archive) as z:
    G=np.genfromtxt(z.open('S_08827401_GEOM.txt'),delimiter=',',usecols=(2,3))
    data={j:np.frombuffer(z.read(f'S_08827401_{j}RGRAM.IMG'),dtype='<f4').reshape(3600,len(G)) for j in ('','L_','H_')}
s=data[''].argmax(0)
N=np.arange(len(G)); y=np.arange(640)
t=.0375*y
lat,lon=np.radians(G.T)
la,lo=np.radians((-81.1,193.0))
distance=2*3389.5*np.arcsin(np.sqrt(np.sin((lat-la)/2)**2+np.cos(la)*np.cos(lat)*np.sin((lon-lo)/2)**2))
for k,X in data.items():
    ratio=X[s[None,:]+y[:,None],N[None,:]]/X[s[None,:]+np.arange(-5,6)[:,None],N[None,:]].max(0)
    for r in (2,4,6):
        idx=distance<=r
        profile=ratio[:,idx].mean(1)
        search=np.where((t>=17.25)&(t<=17.85))[0]
        z=search[np.argmax(profile[search])]
        print(k or 'full',f'{r} km',idx.sum(),f'{t[z]:.4f} us',f'{10*np.log10(profile[z]):.3f} dB')
