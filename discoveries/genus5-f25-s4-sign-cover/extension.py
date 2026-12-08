from case import *
K=range(625)
A=[[add[a%25][b%25]+25*add[a//25][b//25] for b in K]for a in K]
M=[[add[mul[a%25][b%25]][mul[ns][mul[a//25][b//25]]]
 +25*add[mul[a%25][b//25]][mul[a//25][b%25]] for b in K]for a in K]
I=[0]+[M[x].index(1) for x in range(1,625)]
N=[u.index(0) for u in A]
roots={x:[] for x in K}
for x in K:roots[M[x][x]].append(x)
root_count=[0]*625
for x in range(1,625):root_count[M[x][M[x][x]]]+=1
assert set(root_count)=={0,3}
cubeK={x for x in K if root_count[x]}
print('F625 cube classes size',len(cubeK))
candidates=main()
assert len(candidates)==12
hist={}
for f,qy,fu,c in candidates:
 pts=curve_points(f,K,M,A,roots)
 assert len(pts)==674,(f,len(pts))
 v=list(evalfun(qy,fu,pts,A,M,I,N))
 assert v.count(None)==2
 n=2+sum(root_count[M[c][z]] for z in v if z is not None)
 assert n==2+3*sum(M[c][z] in cubeK for z in v if z is not None)
 hist[n]=hist.get(n,0)+1
 print(f,qy,c,fu[0],n,flush=True)
print('F625 histogram among F25 survivors',sorted(hist.items()))
assert hist=={698:4,734:4,770:4}
print('match required #X(F625)=794:',hist.get(794,0))
