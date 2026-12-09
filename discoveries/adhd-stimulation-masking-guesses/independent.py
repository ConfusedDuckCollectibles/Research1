"""Independent numerical check of the two observed masking table tests."""
from scipy.stats import fisher_exact, hypergeom
tables = (((6,2,9),(8,3,8)), ((7,3,7),(5,10,4)))
for a,b in tables:
    m,k,r=(sum(x) for x in zip(a,b))
    n=sum(a); total=m+k+r
    def probability(x,y):
        return hypergeom.pmf(x,total,m,n)*hypergeom.pmf(y,total-m,k,n-x)
    p0=probability(a[0],a[1])
    probability_sum=0.; p=0.
    for x in range(min(m,n)+1):
        for y in range(min(k,n-x)+1):
            if not 0<=n-x-y<=r: continue
            t=probability(x,y)
            probability_sum+=t
            if t<=p0+1e-12: p+=t
    assert abs(probability_sum-1)<1e-12
    fb=fisher_exact([[a[1],n-a[1]],[b[1],sum(b)-b[1]]]).pvalue
    print(f'{p:.8f} {fb:.8f}')
