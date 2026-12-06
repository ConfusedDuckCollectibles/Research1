"""Independently extract red/background PDF polygons using Poppler, not PyMuPDF."""
from pathlib import Path
from subprocess import run, DEVNULL
import xml.etree.ElementTree as ET
from tempfile import TemporaryDirectory
import re
import numpy as np
S={
 'fig_04':(64,147.288,3,28.447,171),
 'fig_02':(10,339.457,1,52.847,344),
 'figaux_06a':(20,343.505,1,67.345,344),
 'figaux_06f':(20,340.441,1,56.639,344)}
atom=r'[+-]?(?:\d+(?:\.\d+)?|\.\d+)'
for stem,(N,x0,v0,dx,ylim) in S.items():
 with TemporaryDirectory() as temp:
  svg=Path(temp)/'figure.svg'
  run(['pdftocairo','-svg',stem+'.pdf',str(svg)],check=True,stderr=DEVNULL)
  paths=[]
  for p in ET.parse(svg).getroot().iter('{http://www.w3.org/2000/svg}path'):
   d=p.get('d','');fill=p.get('fill','')
   if fill not in ('rgb(100%, 0%, 0%)','rgb(99.899292%, 99.899292%, 99.899292%)') or p.get('transform'):continue
   coords=[tuple(map(float,s)) for s in re.findall(r'[ML]\s+('+atom+r')\s+('+atom+r')',d)]
   if len(coords)>=N and max(v for u,v in coords)<=ylim:paths.append((fill,coords))
 assert len(paths)==2,(stem,len(paths))
 red,white=[coords for fill,coords in sorted(paths)]
 def vals(c):
  xlo=min(u for u,v in c);xhi=max(u for u,v in c)
  assert xhi-xlo>410
  L=list(zip(c,c[1:]))
  out=[]
  for i in range(N):
   x=xlo+(xhi-xlo)*(i+.5)/N
   a=[v for (u,v),(w,z) in L if abs(v-z)<.002 and min(u,w)<x<max(u,w)]
   assert len(a)==1,(stem,i,a)
   out.append(10**(v0+(x0-a[0])/dx))
  return np.array(out)
 b=vals(white)[-6:] if N==64 else vals(white)
 s=(vals(red)-vals(white))[-6:] if N==64 else vals(red)-vals(white)
 print(stem,round(b.sum(),2),round(s.sum(),2))
