"""Velocity-window comparison using Figure 4 vector traces and its Gaussian fits."""
import json
from pathlib import Path
from math import erf,exp,pi,sqrt
D=json.loads(Path(__file__).with_name('channels.json').read_text())
def mass_mom(m,s,lo,hi):
    a,b=(lo-m)/s,(hi-m)/s
    frac=.5*(erf(b/sqrt(2))-erf(a/sqrt(2)))
    return frac, m+s*(exp(-a*a/2)-exp(-b*b/2))/(sqrt(2*pi)*frac)
def window(k,l,u,whole=False):
    vs=fs=0.
    for a,b,z in D[k]:
        if whole:
            if not l<=(a+b)/2<=u:continue
        else:
            a,b=max(a,l),min(b,u)
            if a>=b:continue
        f=(b-a)*z/1000
        fs+=f; vs+=f*(a+b)/2
    return fs,vs/fs
for whole in (False,True):
    for label,l,u in [('FAST',405,450),('VLA',420,454)]:
        f,fc=window('FAST',l,u,whole)
        v,vc=window('VLA',l,u,whole)
        print('whole channel' if whole else 'clipped step',label,l,u,f,v,fc,vc,v/f)
    print('native ratio',window('VLA',420,454,whole)[0]/window('FAST',405,450,whole)[0])
for name,m,s in (('FAST',427.3,13.),('VLA',435.5,12.4)):
    for l,u in ((405,450),(420,454)):
        print('Gaussian',name,l,u,*mass_mom(m,s,l,u))
