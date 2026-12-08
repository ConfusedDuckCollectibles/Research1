# Two strengthenings of the existing regular-prefix bound

Neither changes the original height integral or reserve-transfer argument.

## An exact prime-wheel variance bound

In the short profile all supported prime powers are at most sqrt N; set R=floor(sqrt N). All increments attached to a fixed prime have total at most T. The total ordinary coefficients S_a over short moduli are therefore at most T*pi(R). As sqrt N≥R, every exact uniform upper bound u on pi(R)/R for R≥R_min implies kappa<=T*u in Lee's second moment. The prior bound remains usable, so take the smaller of them. The ratio kappa(lambda)/lambda stays nonincreasing; the direct-short interval proof remains valid. An identical observation bounds m/sqrt N in the old-mark two-term inclusion–exclusion error, since every old mark is associated with a distinct prime at most R.

prefix_wheel.py sieves prime counts through 32768. For a wheel W with prime factors P, let C_W(r) count integers from 1 through r coprime to W and h_W be |P|−1+max(C_W(r)−phi(W)r/W) over one period. Every prime at most R either divides W or appears among the coprime integers other than 1. Thus pi(R)/R ≤ phi(W)/W+h_W/R, valid uniformly including periods. The two wheels provide rational tail constants; the tighter envelope is used. The previous 1/3+2/R coefficient reduces to 29/109 at R_min=99, 67/331 at 331, and 100861022/557630073 at R_min=714. This follows from exact sieve counts and wheel enumeration, not a numerical prime counting approximation.

## A piecewise rational cap on carryover overlap

In Lee's lower/preceding decomposition, write C_p=w_p/q_p for the duplicate mass of a prime outside the family, and x_p for its lower-profile contribution. Previously C=sum C_p was bounded by both b*sum p^(-2) and u*lambda_-, using the smallest allowed prime for u. Per prime the same reasoning yields 0≤C_p≤min(b/p²,x_p/p). Hence for any nonnegative rational gamma,
C_p ≤ gamma*x_p + b*max(1−p*gamma,0)/p².
For any chosen small prime q set gamma=1/q. Only primes p<q appear in the last term, so it is a finite rational sum after omitting the explicitly known primes of the family. Not omitting other unknown family primes can only weaken the bound. Summing gives an affine upper bound on C versus lambda_-. Take the lower envelope of these bounds and the previously certified total cap, using exact rational intersection points.

The original exact witness routine already checks upper endpoints for each allowed room and discount. For the segment with C≤a+m*lambda_-, replace room by Lambda+a and discount by 1−m. The envelope clips all segments to [0,Lambda], so this is equivalent to the exact bound lambda_+≤Lambda−lambda_-+C on each piece. Taking the maximum of the exact segment evaluations gives a safe upper bound on that witness cost. We take its minimum with the previous verified computation. This changes only upper estimates, never which events can be paid locally or moved to the receiver. No reliance on the floating heuristic for final exact bounds.

carry-check.py verifies 2,000 deterministic rational checks on sample masses and exact envelope partitions; this is an implementation check, not the proof of the analytic inequality. In a sample at b=.25, lambda_-=.22 with no known excluded prime, the current simple carry cap is .11 and the envelope cap is .092611111... . The integrated effect of this and the other refinements is checked by the complete replay.
