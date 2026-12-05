from PIL import Image
from collections import Counter
import numpy as np
f='1-s2.0-S0923753426080701-gr2_lrg.jpg'
a=np.asarray(Image.open(f).convert('RGB'),dtype=int)
nominal=np.array([[0,80,43],[242,107,49],[140,198,63],[166,166,166]])
labels=np.array(['R','P','S','N']) # responder, pending, pCR with surgery, other nonresponder
def parse(y):
 pos=np.where(a[y,465:].min(axis=1)<180)[0]+465
 spans=np.split(pos,np.flatnonzero(np.diff(pos)>1)+1)
 assert len(spans)==154
 return (np.array([(r[0]+r[-1])//2 for r in spans]),np.array([np.median(a[y-4:y+5,r[(len(r)//2)-3:(len(r)//2)+4]],axis=(0,1)) for r in spans]))
i,local=parse(1231);j,central=parse(1339)
assert np.max(abs(i-j))<=1
def assign(rgb):
 d=np.linalg.norm(rgb[:,None,:]-nominal[None,:,:],axis=2)
 print('max color distance and minimum winning margin',round(float(d.min(axis=1).max()),2),round(float(np.min(np.sort(d,axis=1)[:,1]-d.min(axis=1))),2))
 assert d.min(axis=1).max()<25 and np.min(np.sort(d,axis=1)[:,1]-d.min(axis=1))>50
 return labels[d.argmin(axis=1)]
p,q=assign(local),assign(central)
print('margins',Counter(p),Counter(q))
print('mine',Counter(zip(p,q)))
print('joint table rows investigator, columns ICR:',list(labels))
for x in labels:print(x,[Counter(zip(p,q))[(x,y)] for y in labels])
assert Counter(p)=={'R':98,'P':10,'S':12,'N':34}
assert Counter(q)=={'R':54,'P':38,'S':12,'N':50}
