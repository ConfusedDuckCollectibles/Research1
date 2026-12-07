"""Research1: retrospective sea-level forecast comparison (Python 3, NumPy)."""
import csv, hashlib, io, math, pathlib, urllib.request
import numpy as np

SOURCES = {
    "CU": ("https://sealevel.colorado.edu/files/2026_rel2/gmsl_2026rel2_seasons_rmvd.txt",
           "eef45eb6580a5c07dce151a22bbc17e1b6a360839d1b51b4e1bda48192f6433c"),
    "NOAA": ("https://www.star.nesdis.noaa.gov/socd/lsa/SeaLevelRise/slr/slr_sla_gbl_free_ref_90.csv",
             "539ecde7a3e90e2a2f07c9a5a0a52e3ff34396fa57436d44375516a677c355a7"),
    "NASA": ("https://zenodo.org/api/records/18649998/files/GMSL_extrap_1993_2050.2026_02_05.txt/content",
             "98e4ffcca4e9d7a27abaadd04e88a75aa0d967bbcddfd3284c5e5eeb87e6aa4a"),
}
MODES = ('linear', 'quadratic', 'fixed-2012', 'fitted-break')
KNOTS = [2002+i/12 for i in range(193)]

def raw(name):
    path = pathlib.Path(f"{name}.source")
    if not path.exists():
        path.write_bytes(urllib.request.urlopen(SOURCES[name][0], timeout=30).read())
    b = path.read_bytes()
    if hashlib.sha256(b).hexdigest() != SOURCES[name][1]:
        raise ValueError(f"{name}: not the checked source snapshot")
    return b.decode()

def series(name, cadence, noaa_newest=False):
    source = raw(name)
    if name == 'NOAA':
        rows = []
        for t,*y in csv.reader(line for line in source.splitlines()
                               if line and not line.startswith(('#', 'year'))):
            v = [float(a) for a in y if a]
            if v: rows.append((float(t), v[-1] if noaa_newest else sum(v)/len(v)))
        t,y = np.array(rows).T
    else:
        t,y = np.loadtxt(io.StringIO(source), comments='HDR' if name=='NASA' else '#',
                         usecols=(0,1)).T
        if name=='NASA':
            take = y != 99900
            t,y = t[take], 10*y[take]
    # Common complete calendar years; do not include partial NOAA 2025 or CU 2026.
    keep = (t>=1993)&(t<2025)
    t,y = t[keep],y[keep]
    z = np.floor((t-1993)*cadence).astype(int)
    if cadence==1: assert len(np.unique(z))==32
    return tuple(np.array([a[z==i].mean() for i in np.unique(z)]) for a in (t,y))

def fit(t,y,u,mode):
    def design(t,k):
        x=t-2010.
        cols=[np.ones(len(t)),x]
        if mode=='quadratic': cols.append(.5*x*x)
        if mode.endswith('break') or mode=='fixed-2012': cols.append(np.maximum(t-k,0))
        return np.array(cols).T
    candidates=[]
    for k in KNOTS if mode=='fitted-break' else [2012.]:
        A=design(t,k)
        if np.linalg.matrix_rank(A)!=A.shape[1]: continue
        beta=np.linalg.lstsq(A,y,rcond=None)[0]
        candidates.append((sum((y-A@beta)**2),k,beta))
    rss,k,b=min(candidates,key=lambda x:x[0])
    return rss,k,len(b)+(mode=='fitted-break'),design(u,k)@b

def windows(t,y,h):
    rows={}
    for start in range(2016,2026-h):
        train=t<start
        test=(t>=start)&(t<start+h)
        if not test.any(): raise ValueError("empty test")
        for mode in MODES:
            rss,k,_,pred=fit(t[train],y[train],t[test],mode)
            rows[start,mode]=math.sqrt(np.mean((y[test]-pred)**2))
    return rows

def show():
    for name in SOURCES:
        for cadence in (1,12):
            t,y=series(name,cadence)
            vals = [fit(t,y,np.array([]),mode) for mode in MODES]
            np.set_printoptions(precision=3)
            print(name, 'bins/year',cadence,'n',len(t),'full RSS',
                  [round(float(v[0]),3) for v in vals], 'break',round(vals[-1][1],3))
            for h in range(1,5):
                rows=windows(t,y,h)
                vals=[[v for (s,m),v in rows.items() if m==mode] for mode in MODES]
                print(h, np.array([np.mean(x) for x in vals]), 'folds',len(vals[0]))
                if h==2 and cadence==1:
                    for start in sorted({s for s,m in rows}):
                        print(start, [round(rows[start,m],3) for m in MODES])
    n=series('NOAA',1,True)
    vals=windows(*n,2)
    print('NOAA last nonempty per timestamp annual 2y',
          [round(float(np.mean([v for (s,m),v in vals.items() if m==mode])),3) for mode in MODES])

if __name__=='__main__': show()
