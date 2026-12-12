"""Independent coordinate-based count extraction from the same PDF."""
import sys
import fitz

d=fitz.open(sys.argv[1])
counts={}
for p in (45,46,51):
    w=d[p].get_text("words")
    month_x=(77 if p<51 else 139)
    for a,y,_,_,word,*rest in w:
        if not (abs(a-month_x)<4 and word.isdigit() and 4<=int(word)<=92 and int(word)%4==0):
            continue
        t=int(word)
        row=[(x,s) for x,v,_,_,s,*r in w if abs(v-y)<.3]
        def at(x):
            val=[int(s) for z,s in row if abs(z-x)<.5 and s.isdigit()]
            assert len(val)==1,(p,t,x,val)
            return val[0]
        if p<51:
            assert (13,t) not in counts
            counts[13,t]=[at(217.68),at(331.08),at(447.96),at(536.52)]
        else:
            assert (18,t) not in counts
            counts[18,t]=[at(155.88),at(282.96)]
assert len(counts)==46
r=[0,0];d=[0,0];z=[0,0];k=0
for t in range(4,93,4):
    for j in range(2):
        a=counts[13,t][j];b=counts[18,t][j];c=counts[13,t][j+2]
        assert 0<=c<=b<=a
        r[j]+=a;d[j]+=a-b;z[j]+=a-c;k+=a>b
assert (r,d,z,k)==([3765,3401],[1196,948],[2673,2386],39)
assert counts[13,92]==[157,136,0,0] and counts[18,92]==[6,4]
print("Independent coordinate extraction agrees on all aggregate counts.")
