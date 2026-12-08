"""Concordance-margin check and approximation for interval RMST contrasts."""
from fractions import Fraction as Q

# Check whether Tables S3 and S8 can describe a common ever-progression table.
central_total=63     # Table S3, by blinded central review at cutoff
investigator_total=71  # Table S8
s8_implied_both=57     # only if S8 is interpreted as intersection
at_least_central_only=11  # Table S3 footnote c (among the 63)
implied_central_only=central_total-s8_implied_both
max_both=central_total-at_least_central_only
assert implied_central_only==6 and max_both==52 and max_both<s8_implied_both
print('S8-as-overlap implies central-only',implied_central_only,
      'but S3 footnote gives at least',at_least_central_only)
print('same-cutoff max overlap from S3',max_both,'compared with S8 row',s8_implied_both)
print('same-denominator investigator-only minimum, if comparable',
      investigator_total-max_both)
# Appendix S5: marginal nominal 95% intervals. Nested estimates share participants.
# Cauchy-Schwarz gives SD(A-B) <= SD(A)+SD(B) without knowing covariance.
rm={6:(-.33,-.69,.03),12:(.83,-.09,1.75),18:(2.51,1.01,4.02),
    24:(4.03,1.92,6.14),30:(5.43,2.68,8.17),36:(6.82,3.44,10.2)}
for lo,hi in ((6,12),(6,36),(12,36),(18,36),(24,36)):
    x,l,u=rm[lo]; y,L,U=rm[hi]
    width=(u-l+U-L)/2
    print('central additive interval',lo,hi,round(y-x,3),
          [round(y-x-width,3),round(y-x+width,3)])
print('planned progression treatment',Q(59+16,88),'off-study plus crossover all assigned',Q(60+27,150))

# Figures S1 and S2: initial, at risk, cumulative censored, by arm.
# Empirical fixed-time event bounds, not sampling intervals.
risk={
 ('iPFS',6):((149,108,4),(150,97,14)),
 ('iPFS',12):((149,89,6),(150,53,15)),
 ('iPFS',36):((149,34,37),(150,13,39)),
 ('PFS2',6):((149,132,1),(150,135,0)),
 ('PFS2',12):((149,126,1),(150,112,1)),
 ('PFS2',36):((149,54,50),(150,38,46)),
}
for key,(tx,ct) in risk.items():
    n,r,x=tx
    m,s,y=ct
    D,E=n-r-x,m-s-y
    vals=[Q(a,n)-Q(b,m) for a in range(D,D+x+1) for b in range(E,E+y+1)]
    assert min(vals)==Q(D,n)-Q(E+y,m) and max(vals)==Q(D+x,n)-Q(E,m)
    print(key,'event counts',D,E,'sharp empirical event RD pp',float(100*min(vals)),float(100*max(vals)))
