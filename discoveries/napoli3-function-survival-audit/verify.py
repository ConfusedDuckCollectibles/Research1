"""NAPOLI 3 check using only public aggregate landmarks."""
from fractions import Fraction as F

# Lancet Figure 2A: randomized, still at risk, cumulatively censored.
# ESMO Open Figure 4: at risk for first recorded ECOG deterioration.
n=(383,387)
data={
  12:((162,140),(15,17),(53,16)),
  18:((32,28),(97,77),(9,1)),
}
# Conservative readings from ESMO Open Figure 4. Deliberately below the graph.
ecog_floor={12:(59,45),18:(58,45)}
for t,(survival_risk,survival_censored,ecog_risk) in data.items():
    known_deaths = [N-r-c for N,r,c in zip(n,survival_risk,survival_censored)]
    # Two independent arithmetic routes to the same conservative ceiling.
    alive_cap = [r+c for r,c in zip(survival_risk,survival_censored)]
    assert alive_cap == [N-d for N,d in zip(n,known_deaths)]
    lower=[F(e,N) for e,N in zip(ecog_risk,n)]
    upper=[F(a,N) for a,N in zip(alive_cap,n)]
    # A finite enumeration of the aggregate feasible range (not a patient reconstruction).
    assert [max(j for j in range(N+1) if j+d <= N)
            for N,d in zip(n,known_deaths)] == alive_cap
    assert all(F(v,100)>u for v,u in zip(ecog_floor[t],upper))
    print(t,'months:',known_deaths,'known deaths; max alive', [round(float(100*u),3) for u in upper],'%')
    print('difference envelope, percentage points',float(100*(lower[0]-upper[1])), float(100*(upper[0]-lower[1])))

# Numerically distinct estimators: separate questionnaire cohort vs whole trial.
# Use 47% and 40% as conservative lower plot readings for the PRO series.
# No claim of finite-sample bounds using the published overall survival KM.
survey_n=(245,232)
os_km=(F('26.2'),F('19.3'))
for N,m,g,s in zip(n,survey_n,(47,40),os_km):
    implied_joint_min=F(m*g,N)
    assert implied_joint_min>s
    print('GHS curve, estimator comparison only:',float(implied_joint_min-s),'percentage points')
