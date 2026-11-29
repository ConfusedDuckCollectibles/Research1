"""An aggregate consistency check; no participant data."""
from math import erfc, hypot, sqrt
from statistics import NormalDist
import argparse
from scipy.stats import t

def measure(path):
    from PIL import Image
    im=Image.open(path).convert('RGB')
    w,h=im.size
    blue=lambda r,g,b:r<145 and b-r>36
    gray=lambda r,g,b:max(r,g,b)<227 and max(r,g,b)-min(r,g,b)<28
    out=[]
    for lo,hi,mask in [(.49,.59,blue),(.59,.685,gray)]:
        candidates=[]
        for x in range(int(.66*w),int(.72*w)):
            ys=[y for y in range(int(lo*h),int(hi*h)) if mask(*im.getpixel((x,y)))]
            if ys:candidates.append((len(ys),x,min(ys),max(ys)))
        _,_,a,b=max(candidates)
        out.append((a,b))
    return out

def graphical(b,g):
    center=lambda u: sum(u)/2
    half=lambda u: (u[1]-u[0])/2
    delta=abs(center(b)-center(g))
    sb,sg=half(b),half(g)
    statistic=delta/hypot(sb,sg)
    max_stat=(delta+8)/hypot(sb-4,sg-4)
    return statistic,erfc(statistic/sqrt(2)),max_stat,erfc(max_stat/sqrt(2))

def welch(means,errors,counts,is_sem):
    v=[s*s if is_sem else s*s/n for s,n in zip(errors,counts)]
    df=sum(v)**2/sum(x*x/(n-1) for x,n in zip(v,counts))
    stat=abs(means[0]-means[1])/sqrt(sum(v))
    return stat,df,2*t.sf(stat,df)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('images',nargs='*',help='optional original figure rasters; omit to use checked pixel endpoints')
    paths=parser.parse_args().images
    rows=[measure(path) for path in paths] or [[(318,359),(373,418)],[(332,376),(391,438)]]
    for i,(b,g) in enumerate(rows,1):
        s,p,z,low=graphical(b,g)
        assert low>.0039 and abs(p-.06)<.01
        print(f'Figure {i}: endpoints {b} {g}; |t|={s:.4f}; normal p={p:.5f}; ±4 px upper |t|={z:.4f}, lower p={low:.5f}')
    for counts in [(433,448),(448,433)]:
        for is_sem in (True,False):
            s,d,p=welch((9.9,11.25),(6.6,7.5),counts,is_sem)
            print(f'Body as {"SEM" if is_sem else "SD"}, placebo/drug {counts}: |t|={s:.5f}, df={d:.3f}, p={p:.6f}')
    original=[928,927,976,977]; ctad=[460,492,433,448]; on=[419,470,398,428]
    assert 433!=448 and 433+448==881
    print('Observed week-130 counts / randomized across both trials:', sum(ctad),sum(on),sum(original))
    h=NormalDist().inv_cdf(.975)
    sd=[.55/(2*h)]*2
    difference=(-.08+.10)/2
    delta=h/(sum(1/s**2 for s in sd)**.5)
    print(f'Week-104 Lancet CDR-SB approximate common effect {difference:.3f} [{difference-delta:.4f}, {difference+delta:.4f}]')
if __name__=='__main__':
    main()
