import re,sys
places=[]
for line in open(sys.argv[1]):
    seq=tuple(map(int,line.partition(';')[0].split()))
    assert seq[0]==64 and seq[3]==4
    places.append((64-seq[3])//2)
for p,cap in zip(sys.argv[2:],[190,260]):
    seen={}
    for line in open(p):
        w=re.fullmatch(r"candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)",line.strip())
        assert w,line
        i,r,l,k,s=map(int,w.groups())
        assert i not in seen and 0<r<=cap and l==places[i] and 0<=k<=l and s==0
        seen[i]=l
    assert seen==dict(enumerate(places))
    print("ray cap",cap,"section orbits",len(seen),"total-place choices",sum(seen.values()),"surviving lifts",0)
