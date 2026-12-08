"""Cross-check the three Figure 1 paths with Poppler rather than PyMuPDF."""
import re, subprocess, sys, xml.etree.ElementTree as ET
import numpy as np
import fitz
pdf = sys.argv[1]
svg = subprocess.check_output(["pdftocairo","-f","3","-l","3","-svg",pdf,"-"])
paths = list(ET.fromstring(svg).iter('{http://www.w3.org/2000/svg}path'))
direct = fitz.open(pdf)[2].get_drawings()
for j,rgb in ((76,'rgb(0%, 0%, 0%)'),(77,'rgb(55.685425%, 26.66626%, 67.842102%)'),(78,'rgb(90.194702%, 49.411011%, 13.33313%)')):
  shape=direct[j]['items']
  a=np.array([list(shape[0][1])]+[list(x[2]) for x in shape])
  found=[]
  for p in paths:
    d=p.get('d','')
    if p.get('stroke')!=rgb or d.count('L')<70:continue
    m=np.array([float(x) for x in re.findall(r'-?[0-9]+(?:\.[0-9]+)?',p.get('transform',''))])
    if len(m)!=6:continue
    b=np.array([float(x) for x in re.findall(r'-?[0-9]+(?:\.[0-9]+)?',d)]).reshape(-1,2)
    b=b@m[:4].reshape(2,2)+m[4:]
    diff=float(np.max(abs(a[:,1]-np.interp(a[:,0],b[:,0],b[:,1]))))
    if diff<.015:found.append(diff)
  assert len(found)==1, (j,found)
  print(f'path {j}: same curve after interpolation, max error {found[0]:.6f} pt')
