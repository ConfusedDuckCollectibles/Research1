from pathlib import Path
import re, numpy as np
SVG=Path("fig13.svg").read_text()
X0,X1=91.12879,546.8754
Y0,Y1=152.22454,256.9766
tunit=60/(X1-X0);runit=6/(Y1-Y0)
pal=['#1f77b4','#ff7f0e']
def parse():
 c=[]; y=[]; er=[]
 for color in pal:
  bars={}
  for line in SVG.splitlines():
   if f'stroke="{color}"' in line:
    m=re.search(r'd="M([.\d]+) ([.\d]+)V([.\d]+)"',line)
    if m:
     x,a,b=map(float,m.groups())
     if x<540 and b-a>1:bars[round(x,3)]=(a,b)
  X=[];Y=[];err=[]
  for line in SVG.splitlines():
   if f'fill="{color}"' in line and 'd="M0-2C' in line:
    m=re.search(r'matrix\(1,0,0,-1,([.\d]+),([.\d]+)\)',line)
    if not m:continue
    x,v=map(float,m.groups())
    if round(x,3) not in bars:continue
    z=279.984-v
    l,h=bars[round(x,3)]
    X.append(3350+(x-X0)*tunit)
    Y.append((z-Y0)*runit)
    err.append([(z-l)*runit,(h-z)*runit])
  assert len(X)==7
  c.append(X);y.append(Y);er.append(err)
 return np.array(c).T,np.array(y).T,np.array(er).transpose(1,0,2)
if __name__=='__main__':
 C,Y,E=parse()
 print(C.T);print(Y.T);print(np.sqrt(np.mean(Y*Y,axis=0)),np.ptp(Y,axis=0))
 print(np.polyfit(np.arange(7),C,1))
 print(np.median(E,axis=0))
