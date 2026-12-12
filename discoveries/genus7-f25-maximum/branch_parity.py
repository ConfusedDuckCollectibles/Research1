from itertools import product
def partitions(n,lo=1):
    if n==0: yield ()
    for k in range(lo,n+1):
        for tail in partitions(n-k,k):yield (k,)+tail
odd={sum(x%2 for x in part) for part in partitions(4)}
assert odd=={0,2,4}
assert 2*7-2-2*(2*2-2)==8
assert [(a,b)for a,b in product(sorted(odd),repeat=2)if a+3*b==8]==[(2,2)]
print('quadratic branch parity: a=b=2; no odd rational count')
