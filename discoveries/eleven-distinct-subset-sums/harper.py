import sys
from itertools import combinations
def harper(n):
    s=set(); out=[0]
    for k in range(n+1):
        for A in combinations(range(n),k):
            x=sum(1<<i for i in A)
            s.add(x)
            s.update(x^(1<<i) for i in range(n))
            out.append(len(s))
    return out
def run(n):
    F=[harper(i) for i in range(n+1)]
    h=max(v-i for i,v in enumerate(F[n]))
    K=[i for i,v in enumerate(F[n]) if v==i+h]
    AC={}
    for k in K:
        sol=[(k-c,c) for c in range(k//2+1) if k-c<2**(n-1) and F[n-1][c]<=k-c and F[n-1][k-c]<=c+h]
        assert len(sol)==1,(k,sol)
        AC[k]=sol[0]
    print('Critical:',h,K)
    top2={}
    for k,(a,c) in AC.items():
        e=int(k-1 in K)
        sol=[]
        for s2 in range(c+1):
            s1=s2+e
            s0=a-s1;s3=c-s2
            if not(max(s1,s2)<=s0 and s3<=min(s1,s2) and s0<=2**(n-2)):continue
            u0=c+h-s0
            if F[n-2][s0]<=u0<=2**(n-2) and F[n-2][s1]<=s0 and F[n-2][s3]<=s1:sol.append((s0,s1,s2,s3))
        assert len(sol)==1,(k,sol)
        top2[k]=sol[0]
    top3={}
    for k,(a,c) in AC.items():
        s0,s1,s2,s3=top2[k]
        e=s1-s2
        if not e:
            assert top2[k+1]==(s0,s1+1,s2,s3)
            assert F[n-2][s1+1]==s0
        opts=[]
        for d in range(s2+1):
            p=s0-d-1;r=s2-d;l=s3-r
            u=c+h-2*p-d-1
            if not(0<=l<=r<=d<=p<=u<=2**(n-3)):continue
            f=F[n-3]
            if f[p]<=u and f[d+1]<=p and f[r]<=d+1 and f[l]<=r: opts.append((p,d,r,l,u))
        assert len(opts)==1,(k,opts)
        p,d,r,l,u=opts[0]
        assert F[n-3][p]==u and F[n-3][d+1]==p
        print(k,top2[k],opts[0], 'p,d+1->F',d+1,p,u)
        top3[k]=opts[0]
    return F,h,K,AC,top2,top3
if __name__=='__main__':run(int(sys.argv[1]))
