"""Original figure from public native measurements; no archive graphics copied."""
from pathlib import Path
import json
import numpy as np
from scipy.special import expit
from profile_scans_shim import S,G,T
from html import escape
# Rounded parameters of the two-band soft-edge case in joint-native.out.
params=(np.array([-.11187283,-.03031299]),np.array([-.229279341,1.22279459,3.29993634,-3.3,500.00006644]))
amp=(.25785126,.25624118)
D=json.load(open('geometry.json'))

iout=[]
def add(s):iout.append(s)
def label(x,y,s,size=13,fill='#303d4a',weight='normal',anchor='start'):
    add(f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" font-weight="{weight}" text-anchor="{anchor}">{escape(s)}</text>')
add('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 690" role="img" aria-labelledby="title desc">')
add('<title id="title">Individual IRAS scans at 60 µm</title><desc id="desc">Twelve panels show each native 60-micron IRAS scan with two fitted models, stationary in green and moving in dashed red. Time advances rightward and downward. There is visible stationary-source signal in the late scans near zero as the moving hypothesis has moved left.</desc>')
add('<rect width="1040" height="690" fill="#f7fbfe"/><g font-family="system-ui,sans-serif">')
label(34,49,'Individual IRAS scans at 60 µm',29,'#152a3b','700')
label(34,80,'Black dots: native flux samples after local background subtraction.',14)
label(34,105,'Solid green: stationary fit',14,'#147f68')
label(278,105,'Dashed red: moving fit, including Earth’s parallax',14,'#a4382b')
add('<defs>')
for j in range(12):
    left=77+(j%4)*239; top=143+(j//4)*154
    add(f'<clipPath id="p{j}"><rect x="{left}" y="{top}" width="211" height="116"/></clipPath>')
add('</defs>')
for j,(name,days,*_) in enumerate(S):
    native=Path('native',name.replace('_srcfit','_offset'))
    q=np.loadtxt([l for l in native.read_text().splitlines() if l.strip() and l.strip()[0] in '-0123456789'])
    x=q[:,0]; y=q[:,1]*3.83e13
    ok=(abs(x)>10)&(abs(x)<35)
    d=y-np.polyval(np.polyfit(x[ok],y[ok],2),x)
    B,F,C,o,err,l=D[name];F=np.asarray(F);C=np.asarray(C)
    sc=np.linalg.norm(B[1])
    p=params[1]; moving=p[:2]-3437.746770784939/p[4]*G[j]+T[j]*p[2:4]
    k=int(name.split('_')[3]);wd=3.45 if k==12 else 3.47 if k==38 else 4.75
    left=77+(j%4)*239;top=143+(j//4)*154
    X=lambda a:left+(a+7.5)*211/15
    Y=lambda a:top+116*(.67-a)/.99
    add(f'<rect x="{left}" y="{top}" width="211" height="116" rx="3" fill="white" stroke="#d1dfe7"/>')
    label(left,top-8,f'{days:4.1f} days after June 26 • det. {k}',11,'#304657','600')
    add(f'<g clip-path="url(#p{j})">')
    add(f'<path d="M{left} {Y(0):.1f}h211 M{X(0):.1f} {top}v116" stroke="#e0e9ef"/>')
    xx=np.linspace(-7.5,7.5,63)
    for p2,F0,color,dash in [(params[0],amp[0],'#147f68',''),(moving,amp[1],'#b74f3f',' stroke-dasharray="4.5 3"')]:
        cent=(p2@F-l)/sc;gain=expit((wd/2-abs(p2@C-o))/.2)
        yy=F0*gain*np.exp(-4*np.log(2)*(xx-cent)**2/1.51**2)
        pts=' '.join(f'{X(t):.1f},{Y(v):.1f}' for t,v in zip(xx,yy))
        add(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="2"{dash}/>')
    seen=(abs(x)<7.5)
    path=''.join(f'M{X(t):.1f} {Y(v):.1f}h.01' for t,v in zip(x[seen],d[seen]))
    add(f'<path d="{path}" fill="none" stroke="#1e252c" stroke-width="3.6" stroke-linecap="round"/></g>')
    for t in [-6,0,6]:label(X(t),top+132,str(t),10,'#3c5567',anchor='middle')
    if j%4==0:
        for t in [-.25,0,.25,.5]:label(left-7,Y(t)+3,f'{t:g}',10,'#3c5567',anchor='end')
label(549,640,'Position along the individual scan (arcminutes)',15,'#253e50',anchor='middle')
add('<text transform="translate(20 376) rotate(-90)" text-anchor="middle" font-size="14" fill="#253e50">Background-subtracted flux density (Jy)</text>')
label(549,666,'Illustrative joint-fit profiles. All native scans and both wavelength bands enter the analysis.',12,'#405769',anchor='middle')
add('</g></svg>')
Path('native-scans.svg').write_text('\n'.join(iout)+'\n')
