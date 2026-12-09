# Excluding a 67-point genus-six sign cover over F₂₅

A candidate 86-point genus-seven curve in the maximal-elliptic Weil type can no longer have **67 rational points on its genus-six sign cover**. This reduces the possibilities for that sign cover to **52, 55, 58, 61, or 64**. The unrestricted genus-seven maximum remains **84–86** under the [preceding reductions](../genus7-f25-86-four-types/). The lower bound of 84 comes from [Howe’s explicit construction](https://manypoints.org/Details.aspx?g=7&q=25).

## Which case this rules out

In the [maximal-elliptic cubic reduction](../genus7-f25-86-cubic-cover/), the cubic $C\to E$ has symmetric monodromy and $E:y^2=x^3+1$ has 36 points. If the quadratic sign cover $D\to E$ has genus six, there is one rational total branch place in the cubic and the simple branch divisor has degree ten. A total branch place on the cubic is split in $D$ because the residue field has cube roots of unity. As in the [70-point exclusion](../genus7-f25-genus6-sign-70-exclusion/), comparison of the rational fibers gives

    N₁(D) = 52 + 3u,

where $u$ is the number of rational unramified 3-cycle fibers. The new calculation tests $u=5$. It does not test all genus-six covers or the alternative elliptic Weil type.

## 1. Enumerate the quadratic sections

Translation on $E(\mathbb F_{25})=E[6]$ brings every degree-five line bundle to $5O$, since multiplication by five is a bijection. Write the section of twice that bundle as $f=A(x)+yB(x)$, with degrees at most five and three respectively. A nonsquare at a rational point loses two points relative to a split fiber, a zero loses one, and the value at infinity is the coefficient of $x^5$. Exactly 67 points requires total loss five.

For each of 32,553 possible $B$ (normalized by square scaling, including zero), interpolate $A$ from six freely chosen values at distinct paired rational $x$ coordinates. Discard choices once their loss exceeds five, including in the auxiliary coordinates checked by bitmasks. This is pruning by a nonnegative sum, not a probabilistic screen. The common-factor and primitive-norm squarefreeness tests, and the leading pole-order test at infinity, are the same as for the 70-point case. The two runs use different field presentations and opposite interpolation order, then compare the entire normalized coefficient sets.

## 2. Filter by necessary point counts

The shifted real sign polynomial has the form $xG(x)$ with $G$ monic of degree five, roots in [0,20], sum 19, and $G \equiv x^2(x^3-10x^2+29x-25)\pmod 3$. The first factor comes from the elliptic base, and the modulus-three condition is the Artin Euler-factor congruence in the cubic reduction. There are 35,904 real-rooted coefficient candidates from exact Sturm tests and elementary symmetric bounds. Applying the simple-branch Prym parity test and the simultaneous $S_3$ orbit-count constraints through degree eight leaves 35,653 polynomial/branch rows. These are necessary conditions, not claims that the rows are realized.

The matching keys record the point counts over degrees one through three, and the number of simple branch places of each of those degrees. Direct Horner evaluation independently rechecks the degree-two accept/reject decision on every section and all three point counts on every retained orbit representative.

For the cubic-lift test, base substitutions $(x,y)\mapsto(\zeta x,\pm y)$ with $\zeta^3=1$, field conjugation, and square rescaling of the section preserve admissibility. Thus it suffices to test one retained section per orbit. The solution test is invariant under the simultaneous sign reversal of Kummer exponents, so no duplication for the orientation at the possible total place is needed.

## 3. Exclude a cubic lift

At every split place other than the proposed total place, choose one of the two lifts to $D$. Its cubic residue log is zero at a completely split cubic fiber, nonzero at a 3-cycle. At the proposed total place the two Kummer exponents are opposite; choose +1 on the selected lift by inverting if needed. The other entries must have weight exactly five.

As in the [70-point computation](../genus7-f25-genus6-sign-70-exclusion/), for $w^2=f$ take the functions $(g+w)/(g-w)$ where $g$ runs over sections of $5O$ and the norm $g^2-f$ has ten distinct rational zeros. Skip a relation when the function is not a unit at the proposed total place. Weil reciprocity gives necessary linear equations over $\mathbb F_3$ in the unknown logs. Solve them, then enumerate all free assignments having weight at most five and enforce weight five on the completed vector. Two independent choices of relation ordering and caps are tested; full generation of the relation space is not needed for a negative result.

Both field presentations gave **28,792** reduced sections. Of these, **3,150** matched the necessary low-degree arithmetic profiles, giving **273** orbit representatives. All **9,004** possible total-place choices failed in both relation schedules. See [results.txt](results.txt) for the complete run totals. Run `bash replay.sh` with Python 3, curl, a C++20 compiler and OpenMP; `OMP_NUM_THREADS` controls parallelism. The computational result is not externally peer reviewed.
