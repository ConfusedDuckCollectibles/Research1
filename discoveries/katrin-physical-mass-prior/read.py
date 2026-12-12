import io, sys, statistics
from math import erf, sqrt
import fitz
from PIL import Image

# origin, right reference, mass at right reference, last bar edge; pixel centers.
PANELS=((11,261.5,1400.5,1.,1347.,839.5),(12,291.5,1225.5,.8,1382.,839.5))

def get_panel(doc,p):
    num,xzero,ref,refmass,last,yzero=PANELS[p]
    page=doc[num]
    im=min(page.get_image_info(xrefs=True),key=lambda x:x['bbox'][0])
    return Image.open(io.BytesIO(doc.extract_image(im['xref'])['image'])).convert('RGB')

def histogram(im,p):
    _,xzero,ref,refmass,last,yzero=PANELS[p]
    scale=refmass/(ref-xzero)
    bins=40
    w=(last-xzero)/bins
    def top(x):
        ys=[y for y in range(55,839) if im.getpixel((x,y)) in ((133,153,184),(120,173,210))]
        return min(ys) if ys else yzero
    def sample(lo,hi): return yzero-statistics.median(top(x) for x in range(round(lo),round(hi)+1))
    return ([(i*w*scale,(i+1)*w*scale,sample(xzero+(i+.25)*w,xzero+(i+.75)*w)) for i in range(bins)],
            [((x-xzero)*scale, max(0,yzero-statistics.median(top(y) for y in range(x-4,x+5)))) for x in range(round(xzero)+5,round(last)-4)],
            scale)

def w_integral(a,b,prior):
    if prior=='flat': return b-a
    if prior=='flat-m2': return b*b-a*a
    if prior=='half-normal': return erf(b/sqrt(2.))-erf(a/sqrt(2.))
    raise ValueError(prior)

def cdf(hist,t,prior):
    return sum(h*w_integral(a,max(a,min(b,t)),prior) for a,b,h in hist)/sum(h*w_integral(a,b,prior) for a,b,h in hist)

def ecdf(pixels,dx,t,prior):
    wt=[(m,h*w_integral(m-dx/2,m+dx/2,prior)) for m,h in pixels]
    return sum(w for m,w in wt if m<=t)/sum(w for _,w in wt)

def shape_free_cdf(hist,t,prior):
    # Relative reweighting over reported 40 bin masses with arbitrary within-bin
    # placement; add a conservative +/- 2 pixels per bin height.
    def g(m): return 2*m if prior=='flat-m2' else 1.
    assert prior in ('flat','flat-m2')
    lower = upper = after_min = after_max = 0.
    for a,b,h in hist:
        mlo=max(0,h-2)*(b-a); mhi=(h+2)*(b-a)
        if b<=t:
            lower+=mlo*g(a); upper+=mhi*g(b)
        elif a>=t:
            after_min+=mlo*g(a); after_max+=mhi*g(b)
        else:
            upper+=mhi*g(t); after_max+=mhi*g(b)
    return lower/(lower+after_max),upper/(upper+after_min)

def quantile(fn,prob=.9):
    a,b=0.,1.
    for _ in range(48):
        c=(a+b)/2
        if fn(c)<prob: a=c
        else: b=c
    return (a+b)/2

if __name__=='__main__':
    doc=fitz.open(sys.argv[1])
    for p in (0,1):
        hist,pixels,dx=histogram(get_panel(doc,p),p)
        print(f'Model {p+2}, raw plot area',sum((b-a)*h for a,b,h in hist))
        for prior in ('flat','half-normal','flat-m2'):
            cv=lambda t:cdf(hist,t,prior)
            cp=lambda t:ecdf(pixels,dx,t,prior)
            q=quantile(cv); qp=quantile(cp)
            print(prior,'Q90',round(q,5),round(qp,5), 'P(<.1)',round(cv(.1),5), 'P(>.45)',round(1-cv(.45),5))
            assert abs(q-qp)<.008
            if prior!='half-normal':
                lo=quantile(lambda t:shape_free_cdf(hist,t,prior)[1])
                hi=quantile(lambda t:shape_free_cdf(hist,t,prior)[0])
                print('Q90 sensitivity:',round(lo,5),round(hi,5),'P(<.1) sensitivity:',tuple(round(x,5) for x in shape_free_cdf(hist,.1,prior)))
