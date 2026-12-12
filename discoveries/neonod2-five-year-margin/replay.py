"""NEONOD2 public aggregate/image audit. Python 3.10+; Pillow only for --image."""
from math import exp, log, sqrt, sinh, comb
from statistics import NormalDist, median
from sys import argv

Z=NormalDist().inv_cdf(.95)
def best_possible_loglog_lower(s, n_events):
    h=-log(s)
    lower_g=4*n_events*sinh(h/(2*n_events))**2
    return exp(-h * exp(Z * sqrt(lower_g)/h))
def check_by_equal_weight(s,n_events):
    k=s**(1/n_events)
    g=n_events*(1-k)**2/k
    return exp(-exp(log(-log(s))+Z*sqrt(g)/(-log(s))))
def threshold(n):
    lo,hi=.7,.95
    for _ in range(70):
        m=(lo+hi)/2
        if best_possible_loglog_lower(m,n)<.7:lo=m
        else:hi=m
    return (lo+hi)/2
def clinical_arithmetic():
    for s in [.808,.812,.816,.818]:
        for n in [7,8]:
            a=best_possible_loglog_lower(s,n)
            assert abs(a-check_by_equal_weight(s,n))<1e-12
            print(f'RFS={s:.3f} E={n} optimistic lower={a:.6f};	point estimate required={threshold(n):.6f}')
    n=81
    c=min(k for k in range(n+1) if sum(comb(n,i)*.7**i*.3**(n-i) for i in range(k,n+1))<=.05)
    assert c==64
    print(f'Complete-follow-up binomial illustration (not actual analysis): need {c}/{n} survivors.')
def image_read(path):
    from PIL import Image
    im=Image.open(path).convert('RGB')
    if im.size != (1626,898): raise ValueError('original-size photograph required')
    print('panel A RGB-profile digitization:')
    for xl,xr in [(411,438),(451,475),(493,509)]:
        # Blue curve by color channel separation, away from the axes and the red trace.
        profile={y:median(im.getpixel((x,y))[2]-im.getpixel((x,y))[0] for x in range(xl,xr+1)) for y in range(339,355)}
        peak=max(profile.values())
        yb=median(y for y,d in profile.items() if d>=peak-1)
        # Vertical calibration uses the neutral 0, .2, .4 and .6 grid lines,
        # avoiding lines where plotted series overlap. Fit pixel y as A+B*S.
        grid=[]
        for s,y in [(0,512),(.2,470),(.4,429),(.6,388)]:
            def luma(row):
                q=[im.getpixel((x,row)) for x in range(xl,xr+1)]
                return median(sum(p)/3 for p in q if max(p)-min(p)<7)
            grid.append((s,min(range(y-2,y+3),key=luma)))
        ms=sum(s for s,y in grid)/len(grid); my=sum(y for s,y in grid)/len(grid)
        b=sum((s-ms)*(y-my) for s,y in grid)/sum((s-ms)**2 for s,y in grid)
        a=my-b*ms
        print(f'x={xl}:{xr}, yblue={yb}, ygrid={grid}, RFS~{(yb-a)/b:.5f}')
if __name__=='__main__':
    clinical_arithmetic()
    if len(argv)==3 and argv[1]=='--image': image_read(argv[2])
