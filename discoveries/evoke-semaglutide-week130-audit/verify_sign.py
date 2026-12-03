"""Separate check: the marker areas and axis steps in the low-resolution publisher asset."""
from pathlib import Path
import hashlib
import numpy as np
from PIL import Image
fn=Path("gr3.jpg")
assert hashlib.sha256(fn.read_bytes()).hexdigest()=="44be5ac8f1913af6e8cdbb22d3723df6263137489b0a187da225ace2ce979353"
p=np.asarray(Image.open(fn)).astype('int16')
# Select bands around the week-130 blue square and red diamond in each panel;
# the extremal number of hue pixels per row estimates the marker location.
def center(lo,hi,rgb):
 r=p[lo:hi+1,278:289,:]
 rows=(abs(r-np.array(rgb)).max(axis=2)<64).sum(axis=1)
 m=rows.max()
 assert m>=3
 return lo+np.where(rows==m)[0].mean()
for trial, bu, re, tick in [('evoke',(112,118),(105,112),(38,159)),('evoke+',(304,312),(324,331),(256,377))]:
 yb=center(*bu,[0,83,159])
 yr=center(*re,[178,8,55])
 dif=(yr-yb)/(tick[1]-tick[0])*10
 print('low-res center check',trial,'blue y',yb,'red y',yr,'difference points',dif)
 assert dif<-.3 if trial=='evoke' else dif>1.2
