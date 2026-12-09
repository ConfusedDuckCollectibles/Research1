"""Foreground-tail identifiability in the conditional FRB cross-spectrum model."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

PIN = "3ecd9b31224903eb42de988ebed62ccb62c587fe55d644ddf228425257d57930"
galfile=Path(sys.argv[1]).read_bytes()
assert sha256(galfile).hexdigest()==PIN
table=[list(map(F,row.split())) for row in galfile.decode().splitlines()
       if row.strip() and not row.startswith("#")]
centers=[(row[0]+row[1])/2 for row in table]

def interp_range(column):
    indices=[i for i,row in enumerate(table) if row[column]]
    a,b=min(indices),max(indices)
    return centers[max(0,a-1)], centers[min(len(table)-1,b+1)]

def at(i,j,z):
    return table[i][j]+(table[i+1][j]-table[i][j])*(z-centers[i])/(centers[i+1]-centers[i])

def shown(x):
    return f"{float(x):.6f}"

def survive(p,z):
    return sum(w for z0,w in p if z0>z)

def mean(p):
    assert sum(w for _,w in p)==1
    return sum(z*w for z,w in p)

def numeric_template(p, j, order):
    # Exact rational midpoint integration of an illustrative smooth geometric
    # factor times the real galaxy distribution. Not a physical power spectrum.
    a=F(0)
    for i in range(len(table)-1):
        step=(centers[i+1]-centers[i])/5
        for k in range(5):
            z=centers[i]+(F(1,2)+k)*step
            a+=at(i,j,z)*survive(p,z)*step/(1+z)**order
    return a

def main():
    # Main source mixes can differ by foreground bin; these toy models share
    # a high-z tail used to compensate the mean when low-z mass is added.
    a=F(".614")
    eps=F(".20")
    fnew=a/(1-eps)
    low=F(".01")
    for j in (3,4,5,6):
        print(f"Released extended-LRG bin {j-2}, interpolated support endpoints:",
              *(shown(v) for v in interp_range(j)))
    lo=min(interp_range(j)[0] for j in (3,4,5))
    hi=max(interp_range(j)[1] for j in (3,4,5))
    assert low < lo <= hi < 2
    for j in (3,4,5):
        m=F(9+(j-3)*2,10)
        p=[(m,F(".4")),(F(2),F(".6"))]
        shift=eps*(mean(p)-low)/((1-eps)*F(".6"))
        pprime=[(low,eps),(m,(1-eps)*F(".4")),(2+shift,(1-eps)*F(".6"))]
        assert mean(p)==mean(pprime) and 2+shift<3
        for z in sorted({lo,hi,m}|{a for a in centers if lo<=a<=hi}):
            assert a*survive(p,z)==fnew*survive(pprime,z)
        for n in [1,2,3]:
            assert a*numeric_template(p,j,n)==fnew*numeric_template(pprime,j,n)
        print(f"Toy bin {j-2}: fixed mean {shown(mean(p))}, high component moved to {shown(2+shift)}; all three weighted integrals identical")
    print(f"Equal-amplitude ridge at epsilon=.20: {shown(a)} -> {shown(fnew)}")
    for target in map(F,[".7",".8",".9","1"]):
        print(f"Theoretical epsilon at f={float(target):.1f}: {shown(1-a/target)}")
    print("Local derivatives in (f, epsilon) at epsilon=0 are t and -f*t (Fisher rank one).")

if __name__=="__main__":
    main()
