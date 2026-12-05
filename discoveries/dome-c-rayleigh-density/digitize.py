from pathlib import Path
import fitz
import numpy as np
from math import *
from datetime import date,timedelta
d=fitz.open('paper.pdf')
def trace(page,rgb,y1,y2,lo=80,width=None):
 gs=[g for g in d[page].get_drawings() if g['color'] and all(abs(a-b)<1e-5 for a,b in zip(g['color'],rgb)) and len(g['items'])>=lo and y1<g['rect'].y0<y2 and (width is None or abs(g['width']-width)<.03) and g['dashes']=='[] 0']
 assert len(gs)==1, [(g['rect'],g['width']) for g in gs]
 v=sorted(set((p.x,p.y) for i in gs[0]['items'] for p in i[1:] if isinstance(p,fitz.Point)))
 return np.array(v).T
def chart(page,rgb,y1,y2,xx,ys,values,**k):
 x,y=trace(page,rgb,y1,y2,**k)
 v=np.interp(xx,x,y)
 return values[0]+(v-ys[0])*(values[1]-values[0])/(ys[1]-ys[0])
days=np.arange(365)
x6=191.166229+(406.571716-191.166229)/365*(days+1)
xb=(147.648148+447.588623)/2+(447.588623-147.648148)/2*days/365
p=chart(18,(.576470971,.439215988,.858824015),217,219,x6,[245.72208,226.66391],[645,660],width=1.001)
dt=chart(18,(.862744987,.078431398,.235293999),283,285,x6,[305.87543,287.23618],[0,15],width=1.001)
t=chart(27,(.501960993,)*3,298,300,xb,[293.74380,343.83313],[255,195],width=1.201)
rline=chart(18,(.501960993,)*3,337,339,x6,[386.60205,336.27136],[0,7.5],width=1.001)
tmean=t+dt/2
ra=lambda dens,delta: dens**2*.0045*9.82*delta*6*4e-9*1007/(1.4e-5*.316)
dens=lambda p,t:100*p/(287.05*t)
unst=dt>0
published=ra(1.36,dt)
layers={'paper_replay':published,'actual_P_219K':ra(dens(p,219),dt),'layer_midpoint':ra(dens(p,tmean),dt),'surface_temperature':ra(dens(p,t),dt),'midpoint_minus_3K':ra(dens(p,tmean-3),dt),'RA_lowP_ref_273':ra(dens(p,273.15),dt)}
print('pressure (hPa)',p.min(),p.max(),'Tsurf (K)',t.min(),t.max(),'delta T',dt.min(),dt.max())
for name,v in layers.items():
 i=np.argmax(v)
 print(name,round(v[i],6),'days >=5',np.count_nonzero(v>=5),'day',i+1,'P/Tsurf/Tmean/DT',*[round(a[i],4) for a in [p,t,tmean,dt]])
valid=(dt>.2)&(days>65)&(days<300); e=published[valid]-rline[valid]
print('raw plot vs Eq7 RMS, max',np.sqrt(np.mean(e**2)),abs(e).max())
print('day,dT, pressure,Tsurf,Ra0,Ra corrected')
for j in (7,60,151,235,298,364):
 print(j+1, dt[j],p[j],t[j],published[j],layers['layer_midpoint'][j])
for name,vals in {'plotted':rline,'rescale plotted with 219K':rline*(dens(p,219)/1.36)**2,'rescale plotted with midpoint':rline*(dens(p,tmean)/1.36)**2,'rescale plotted with surface':rline*(dens(p,t)/1.36)**2}.items():
 i=np.argmax(vals)
 print(name,round(vals[i],6),i+1,np.count_nonzero(vals>=5))
print('Figure 6 fit through origin, slope',np.dot(dt[valid],rline[valid])/np.dot(dt[valid],dt[valid]))
print('P-derived midpoint density min max',dens(p,tmean).min(),dens(p,tmean).max())
print('Density 1.36 implies T (K) range',min(100*p/(287.05*1.36)),max(100*p/(287.05*1.36)))
print('Ratio k_permeability to cross5',5/layers['layer_midpoint'].max(),5/(rline*(dens(p,tmean)/1.36)**2).max())
