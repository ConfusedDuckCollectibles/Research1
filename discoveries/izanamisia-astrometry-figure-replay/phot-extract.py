import fitz,numpy as np
D=fitz.open('figs/izanamisia_vis.pdf')[0]
P=[];B=[]
for d in D.get_drawings():
 r=d['rect'];x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2;c=d['color'];f=d['fill'];w=d['width'];it=d['items']
 if 70<x<365 and y<165 and c and (c==f) and c!=(0,0,0) and len(it)==8 and abs(r.width-5)<.002:P.append((x,y,d['seqno']))
 if 70<x<365 and 166<y<220 and c==(0,0,0) and f is None and len(it)==1 and r.width<.002 and r.height>.01:B.append((x,y,r.height,d['seqno']))
print(len(P),len(B),P[:3],B[:3])
A=[]
for x,y,z in P:
 z=[b for b in B if abs(b[0]-x)<.0002]
 assert len(z)==1,(x,z)
 A.append(((x-64.1)/46.825173+2014,17.8+(y-8.600006)/203.0769,z[0][2]/880))
print(A[:4])
np.savetxt('gold-phot.txt',A)
