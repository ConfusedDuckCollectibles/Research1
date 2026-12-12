import sys
from xml.etree import ElementTree as ET
from math import fsum

def load(path, mobile):
    root=ET.parse(path).getroot()
    assert not any(e.get('transform') for e in root.iter() if e.tag.endswith(('polyline','line','g')))
    axes=[tuple(float(e.attrib[k]) for k in ('x1','y1','x2','y2'))
          for e in root.iter() if e.tag.endswith('}line') and e.get('class')=='cls-9']
    xt=sorted(x for x,y,z,w in axes if x==z)
    yt=sorted(y for x,y,z,w in axes if y==w)
    assert len(xt)==10 and len(yt)==5
    curves={e.get('class'): tuple(map(float,e.attrib['points'].split()))
            for e in root.iter() if e.tag.endswith('}polyline')}
    def calibrate(style):
        x=curves[style][::2]; y=curves[style][1::2]
        t=[(u-xt[0])*54/(xt[-1]-xt[0]) for u in x]
        s=[min(1.,1-(v-y[0])/(yt[-1]-yt[0])) for v in y]
        return [(max(0.,a),b) for a,b in zip(t,s)]
    return tuple(calibrate(m) for m in (('cls-2','cls-6') if mobile else ('cls-6','cls-2')))

def value(points,t):
    for (a,p),(b,q) in zip(points,points[1:]):
        if b>a and a<=t<b: return p+(q-p)*(t-a)/(b-a)
    raise ValueError(t)

def int_segments(points,t):
    terms=[]
    for (a,p),(b,q) in zip(points,points[1:]):
        if b<=a or a>=t: continue
        w=min(b,t)-a
        terms.append(w*(p+.5*(q-p)*w/(b-a)))
    return fsum(terms)

def int_grid(points,t):
    n=round(t*1000)
    return t/n*fsum(value(points,t*(j+.5)/n) for j in range(n))

def median(points):
    for (a,p),(b,q) in zip(points,points[1:]):
        if p>.5>=q: return a+(b-a)*(p-.5)/(p-q)
    raise ValueError('No median')
if __name__ == "__main__":
    for i,path in enumerate(sys.argv[1:]):
        a,b=load(path,i==1)
        print(path,'medians',*[round(median(c),3) for c in (a,b)])
        for t in (6,12,18,24,30,36,42):
            vals=[int_segments(c,t) for c in (a,b)]
            grid=[int_grid(c,t) for c in (a,b)]
            assert max(abs(m-n) for m,n in zip(vals,grid))<.003
            print(t,'S',*[round(value(c,t),4) for c in (a,b)],'RMST',*[round(v,4) for v in vals],round(vals[0]-vals[1],4))
