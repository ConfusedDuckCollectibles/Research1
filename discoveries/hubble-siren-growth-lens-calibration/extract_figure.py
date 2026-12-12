#!/usr/bin/env python3
"""Digitize vectors, not pixels, from the exact published Figure 2."""
import fitz,numpy as np
d=fitz.open('qi.pdf')
D={x['seqno']:x for x in d[3].get_drawings()}
def xleft(x):
    a=D[714]['rect'].x0;b=D[749]['rect'].x0
    return 50+70*(x-a)/(b-a)
def yleft(y):
    a=D[875]['rect'].y0;b=D[900]['rect'].y0
    return (y-a)/(b-a)
def xright(x):
    a=D[1008]['rect'].x0;b=D[1033]['rect'].x0
    return 60+50*(x-a)/(b-a)
def yright(y):
    a=D[1131]['rect'].y0;b=D[1166]['rect'].y0
    return .8+.7*(y-a)/(b-a)
def path(i,fx,fy):
    it=D[i]['items']; assert all(x[0]=='l' for x in it)
    points=[x[1] for x in it]+[it[-1][2]]
    return np.array([(fx(z.x),fy(z.y)) for z in points])
G=path(993,xleft,yleft);assert len(G)==78 and np.all(np.diff(G[:,0])>0) and .99<max(G[:,1])<1.01
np.savetxt('figure-gw.csv',G,delimiter=',',header='H0,density_relative',comments='')
for prob,i in ((68,1220),(95,1219)):
    c=path(i,xright,yright);assert min(c[:,0])>55 and max(c[:,0])<110
    np.savetxt(f'figure-contour-{prob}.csv',c,delimiter=',',header='H0,lambda',comments='')
    H=75.82
    a,b=c[:-1],c[1:]
    ix=np.flatnonzero((a[:,0]-H)*(b[:,0]-H)<0);assert len(ix)==2
    y=np.sort(a[ix,1]+(b[ix,1]-a[ix,1])*(H-a[ix,0])/(b[ix,0]-a[ix,0]))
    print(prob,'fixed H contour intersection',y,'local-Gaussian fractional width',100*(y[1]-y[0])/(2*np.mean(y)*np.sqrt(-2*np.log(1-prob/100))))
