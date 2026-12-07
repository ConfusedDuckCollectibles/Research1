import fitz,numpy as np
D=fitz.open('figs/izanamisia_vis.pdf')[0]
data=np.loadtxt('izanamisia_vis-score.txt')
P=[]
for d in D.get_drawings():
 r=d['rect'];c=d['color'];w=d['width'];f=d['fill'];it=d['items']
 if c==(0,0,0) and f is None and len(it)==1 and it[0][0]=='l' and abs(w-1)<.005 and (d['seqno']>=4000 and d['seqno']<4300):
  x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2
  if x>432:
   a,b=it[0][1:];P.append([x,y,b.x-a.x,b.y-a.y,d['seqno']])
print('segments',len(P),'first',P[:4], 'last',P[-4:])
# blacklist legends or identify terminal sequence interval: plotted bars are contiguous before markers.
P=[p for p in P if p[-1]<4108]
print('remaining',len(P))
P=np.array(P)
t=(data[:,0]-64.1)/46.82517+2014
w=(309.41729736-data[:,1])/4.28107910
s=data[:,4]/4.28107910
RA=(600.54089355-P[:,0])/19.02273;DEC=(240.0017395-P[:,1])/9.6417389
ux=P[:,2]/19.02273;uy=P[:,3]/9.6417389
err=np.hypot(ux,uy)/2
u=ux/(2*err);v=uy/(2*err)
proj=u*RA+v*DEC
print('sigma ratio median/MAD',np.median(err/s),np.median(abs(err/s-1)))
print('abs-projection comparison',np.max(abs(abs(proj)-abs(w))),np.quantile(abs(abs(proj)-abs(w)),[0,.25,.5,.75,1]))
new=(309.41729736-data[:,3])/4.28107910
print("abs reflection comparison",np.max(abs(abs(proj)-abs(2*new-w))),np.quantile(abs(abs(proj)-abs(2*new-w)),[0,.25,.5,.75,1]))
print("corr centered",np.corrcoef(np.where(abs(proj-(2*new-w))<abs(proj+(2*new-w)),proj,-proj)-new,w-new)[0,1])
print(np.c_[t[:8],w[:8],proj[:8],s[:8],err[:8]])
if np.max(abs(abs(proj)-abs(2*new-w)))<.001:
 sg=np.where(np.abs(proj-(2*new-w))<np.abs(proj+(2*new-w)),1,-1)
 np.savetxt('recovered-gold.txt',np.c_[t,w,s,u*sg,v*sg])
