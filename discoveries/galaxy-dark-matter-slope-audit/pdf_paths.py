import io
from pypdf import PdfReader
import numpy as np
def paths(pdf):
 p=PdfReader(io.BytesIO(pdf)).pages[0]; H=float(p.mediabox.height)
 M=np.eye(3);stack=[]; color=np.array([0.]*3);fill=color.copy();da=()
 poly=[]; out=[]
 def xy(e):
  X=M@np.array([*map(float,e[-2:]),1]); return X[0],H-X[1]
 for a,k in p.get_contents().operations:
  if k==b'q': stack.append((M,color,fill,da))
  elif k==b'Q': M,color,fill,da=stack.pop()
  elif k==b'cm':
   A,B,C,D,E,F=map(float,a); M=M@np.array([[A,C,E],[B,D,F],[0,0,1]])
  elif k in (b'RG',b'G'): color=np.array(list(map(float,a))* (3 if k==b'G' else 1))
  elif k in (b'rg',b'g'): fill=np.array(list(map(float,a))* (3 if k==b'g' else 1))
  elif k==b'd': da=tuple(a[0])
  elif k==b'm': poly=[xy(a)]
  elif k in (b'l',b'c'): poly.append(xy(a))
  elif k in (b'S',b'f',b'B',b'n',b'Do'):
   if len(poly)>=2 and k in (b'S',b'f',b'B'):out.append((k,color,fill,da,np.array(poly)))
   poly=[]
 return out
