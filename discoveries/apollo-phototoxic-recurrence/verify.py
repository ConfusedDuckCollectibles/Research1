"""Reachability and explicit contingency tables, independent of analytic formulas."""
from fractions import Fraction as F
from audit import T,C,extent,range_mean,possible_ge2
def reachable(n,m,s,d,k):
    # Allocate positive integer counts to the m affected participants.
    # Each entry is min/max total capped count for a fixed total.
    state={0:(0,0)}
    for i in range(m):
        nxt={}
        for j,(lo,hi) in state.items():
            for x in range(1,s-j-(m-i-1)+1):
                y=j+x
                a,b=lo+min(k,x),hi+min(k,x)
                aa,bb=nxt.get(y,(float('inf'),float('-inf')))
                nxt[y]=(min(a,aa),max(b,bb))
        state=nxt
    return state[s]
def joint(n,m,s,d):
    goods=[]
    for both in range(n+1):
        no=n-m-d+both
        if min(both,no,m-both,d-both)>=0:goods.append(no)
    return goods
def recurrence(n,m,s,d):
    # A candidate recurrence count r is possible if r people can have
    # at least two events and the others exactly one, with all s events used.
    possible=[]
    for r in range(m+1):
        baseline=m+r
        if baseline==s or (r>0 and baseline<s):
            possible.append(r)
    return possible
if __name__=='__main__':
    for k in (1,2,3,4,5,10,20,21,180):
        a,b=reachable(*T,k)
        c,d=reachable(*C,k)
        assert range_mean(T,C,k)==(F(a,T[0])-F(d,C[0]),F(b,T[0])-F(c,C[0]))
    diff=[F(a,T[0])-F(b,C[0]) for a in joint(*T) for b in joint(*C)]
    assert (min(diff),max(diff))==extent(T,C)
    for arm in (T,C):assert list(possible_ge2(*arm))==recurrence(*arm)
    print('Dynamic programming and independent overlap/recurrence enumeration agree.')
