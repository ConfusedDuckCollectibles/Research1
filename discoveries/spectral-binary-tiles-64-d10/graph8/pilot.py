from itertools import combinations
from pathlib import Path
B=[0,27,39,57,77,84,107,119,139,152,172,186,206,223,232,252]
C=[
[51,59,65,73,113,121,128,131,136,139,179,187,193,201,241,249],
[3,7,9,13,86,94,114,118,123,127,208,209,212,217,219,223],
[37,45,67,68,75,76,83,84,91,92,161,169,177,182,185,190],
[113,115,117,122,123,126,163,167,169,173,209,213,216,220,244,252],
[33,34,41,42,87,95,148,151,156,159,215,223,225,226,233,234],
[0,4,32,40,121,125,130,134,167,175,217,218,221,222,240,244],
[17,18,25,26,36,44,100,103,108,111,164,172,209,210,217,218],
[53,61,64,72,85,93,163,164,171,172,177,185,196,204,209,217]]
assert all(len({x^y for x in B for y in c})==256 for c in C)
def w(points,N):
    a=[int(i in points) for i in range(N)]
    h=1
    while h<N:
        for i in range(0,N,2*h):
            for j in range(i,i+h):
                x,y=a[j],a[j+h]; a[j],a[j+h]=x+y,x-y
        h*=2
    return a
def clique(Z,N,target,cap=500000):
    adj=[sum(1<<(z^v) for z in Z) for v in range(N)]
    visits=0
    def go(K,P):
        nonlocal visits
        visits+=1
        if visits>cap: raise TimeoutError
        if len(K)>=target: return K
        if len(K)+P.bit_count()<target: return
        V=[]; colors=[]; m=P; c=0
        while m:
            n=m; c+=1
            while n:
                b=n&-n; v=b.bit_length()-1
                V.append(v); colors.append(c)
                m^=b; n&=~(adj[v]|b)
        for v,c in zip(reversed(V),reversed(colors)):
            if len(K)+c<target: return
            out=go(K+[v],P&adj[v])
            if out:return out
            P^=1<<v
    try:
        return go([0],adj[0]),visits
    except TimeoutError:
        return None,-visits

if __name__=='__main__':
    raw=[w(set(c),256) for c in C]
    for S in combinations(range(8),4):
        A={x+256*t for t,i in enumerate(S) for x in C[i]}
        W=w(A,1024)
        common=[k for k in range(1,256) if all(raw[i][k]==0 for i in S)]
        K,vc=clique(common,256,16,80000)
        if K:
            L=[x+256*t for x in K for t in range(4)]
            assert len(set(L))==64 and all(W[x^y]==0 for x,y in combinations(L,2))
            print(S,'common:',vc,','.join(map(str,K)),flush=True)
            continue
        print(S,'no 16 common:',vc,flush=True)
        z=[j for j in range(1,1024) if W[j]==0]
        m=[sum(W[j+256*t]==0 for t in range(4)) for j in range(256)]
        for M in (1,2,3):
            upper=[]
            for Z in [[j for j in range(1,256) if m[j]>k] for k in (0,M)]:
                val=16
                while val<25:
                    Q,v=clique(Z,256,val+1,80000)
                    if Q is None:
                        upper.append(None if v<0 else val);break
                    val+=1
                else:
                    upper.append(None)
            print('   bound',M,upper,flush=True)
        L,v=clique(z,1024,64,50000)
        print('   full:',v,'none' if not L else ','.join(map(str,L)),flush=True)
