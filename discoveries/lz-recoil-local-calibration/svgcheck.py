"""Second vector backend: Poppler PDFToCairo SVG export, not PyMuPDF."""
import math, re, xml.etree.ElementTree as ET
from scipy.stats import norm
root=ET.parse('panel.svg').getroot()
def series(color,tag):
    elems=[e for e in root.iter() if e.tag.endswith('path') and e.get('stroke')==color and tag in e.get('d','')]
    assert len(elems)==1
    e=elems[0]
    assert e.get('transform')=='matrix(0.2647, 0, 0, -0.2647, 323.141, 345.743)'
    pd=[(float(x),float(y)) for x,y in re.findall(r'[ML] ([-.\d]+) ([-.\d]+)',e.get('d',''))]
    return [next((10**((273.656952-(345.743-.2647*a[1]))/9.21805) for a,b in zip(pd,pd[1:])
                  if a[1]==b[1] and min(a[0],b[0])<x<max(a[0],b[0])),0.)
            for x in [79.00902+(i+.5)*24.64 for i in range(32)]]
b=series('rgb(0%, 0%, 100%)','123.565711')
s=series('rgb(64.704895%, 16.470337%, 16.470337%)','74.645353')
q=[x/sum(s) for x in s]
i=12
assert .00980<sum(b)<.00981
for w in (1,.0106/sum(b),.0098/sum(b),.0114/sum(b)):
    bg=[x*w for x in b]
    r=q[i]/bg[i]
    tot=math.fsum(bg)
    selected=[j for j in range(32) if bg[j] and q[j]/bg[j]>=r]
    assert selected==list(range(12,18))
    selected_rate=math.fsum(bg[j] for j in selected)
    low=-math.expm1(-selected_rate)
    high=low+(1-math.exp(-tot)*(1+tot))
    Z=(2*(math.log(r)-1+1/r))**.5
    print(tot,'sqrt q',Z,'Gaussian p',norm.sf(Z),'no-MC p bracket',low,high)
