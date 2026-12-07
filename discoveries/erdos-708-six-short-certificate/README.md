# A shorter computational certificate for the six-modulus case of Erdős #708

**Result:** Eight numbers always suffice, and sometimes eight are necessary. This is a new, smaller verification of the **previously claimed** value $g(6)=8$, not a first determination or a solution of the general Erdős problem. It uses the published small-order inputs $g(1),\ldots,g(5)\leq(1,2,4,5,6)$. For the elements of an interval, the bound means **at most** eight.

The six-modulus proof in [Hu's seven-modulus paper](https://aixiv.online/abs/2611.03374) checks interval maxima through 512 by several filters including a CRT period scan. Here the interval-specific finite branch stops at **71**, and **no CRT interval-start scan** is needed. A separate finite cofactor test has seven-element offsets and periods dividing 420; it does not enumerate the starts of original intervals. The reduction and checks build on Hu's extension and anchor lemmas. Bergström also previously claimed $g(6)=8$ using a different cutoff. This independent package is not externally peer reviewed.

## Statement

Let $A$ consist of six distinct integers at least two, $M=max A$, and $I$ be any interval of $M$ consecutive integers. Then $I$ has a subset of size at most eight whose product is a multiple of $\prod A$.

## Proof

An interval containing zero is immediate; reflect an all-negative interval. For $M\leq8$, the product of all $M$ consecutive positive integers is divisible by $M!$, hence by $\prod A$. Every positive divisor $d\leq M$ has at least $\lfloor M/d\rfloor$ multiples in $I$. If an input divides another while leaving the maximum unchanged, replacing it by the larger integer strengthens the product requirement. Any smaller-order bound applies inside $I$ by considering a subinterval of the relevant length.

### A. $M\geq72$, all target primes at most $C=\lfloor M/8\rfloor$

It is enough that **one** of the six inputs factors $a=uv$ with $u,v\leq C$: cover the other five with six positions, then add distinct fresh multiples of $u,v$, as each has at least eight multiples. For $72\leq M<392$, the finite smooth-factor checker finds at most four exceptions in the entire range $2\leq a\leq M$ for every $M$, using both divisor tests and a table of products. For $M\geq392$, all such inputs split: if $a\leq C$ use 1; if a prime factor is at least 8 use that prime and the cofactor; otherwise multiply prime factors until first reaching 8. The product just before that step is at most 7 and the new factor is at most 7, so the resulting divisor lies between 8 and 49, and its complementary divisor is at most $M/8$.

### B. $M\geq72$, a target prime $p>C$

Then $p>M/8$, $p^2>M$, and $p>7$. Write the inputs divisible by $p$ as $p c$ for distinct $c$ in a set $H\subseteq\{1,\dots,7\}$; write $d=|H|$, $h=max H$, and $R=\prod H$. Cover the other $6-d$ inputs in a set $B_0$ with at most $u=g_{\mathrm{bound}}$6-d$$ positions. Its target is coprime to $p$. Consider the first $h$ multiples $p(x+1),\dots,p(x+h)$ in $I$; there are enough since $ph\leq M$. Let $O$ be the positions already in $B_0$.

Set $Q=\operatorname{lcm}\{j:1\leq j\leq h,\ j\mid R\}$. For any selected fresh positions $S$ among these $h$, the new numbers pay at least $G=\gcd(R,\prod_{i\in S}\gcd(x+i,Q))$ of the cofactor target. They also pay at least $|S|$ powers of $p$; positions in $O$ may be credited for $p$ but are not credited to the cofactor. Thus if $|O|+|S|\geq d$ and $R/G$ factors into at most $8-u-|S|$ factors of size at most 7, the total target is met. Pay these factors by fresh positions, since $7\leq C$ and each has at least eight multiples. All cofactors are prime to $p$, so these payments do not reuse any valuation needed for the original target.

The two checks cover all 281,724 choices of $(H,x\bmod Q,O)$ with $|O|\leq u$. One searches fresh subsets for each overlap and computes the minimum factor capacity. The other enumerates promised fresh subsets first and accumulates their covered overlaps, using reachable products rather than factor minimization.

### C. $9\leq M\leq71$

If a counterexample exists, choose one maximizing the sum of its six moduli (even fixing its offending interval is enough). It is upward closed under multiples within $[2,M]$: otherwise replacement raises the sum and preserves the counterexample. No modulus is at most $M/8$, because after covering the other five with six positions it would have a fresh multiple.

No prime $p\geq11$ divides precisely one or two inputs. Cover the non-$p$ inputs first with at most six or five positions respectively. In the one-input case, add a multiple of the input if fresh; if already selected, use it for the $p$-part and add the cofactor on a fresh position. In the two-input case, select a multiple of the complete input with higher $p$-valuation, then a distinct multiple of the other $p$-power (there are at least two multiples of the smaller power because two distinct inputs are divisible by it). A selected number already in the initial cover costs no slot and its $p$-part was unneeded. Pay the cofactor of the second input, and the first only if its selected multiple was already in the cover. At most three additional positions are required, and the cofactors are at most $\lfloor M/8\rfloor$. In particular a prime greater than $M/3$ and at least 11 cannot divide a surviving input.

There are **32,679** surviving six-sets. Test zero, one or two anchor divisors chosen from the input. A two-anchor choice permits distinct positions if either divisor has at least two guaranteed multiples. Otherwise test both alternatives: the multiples differ, or they coincide and the one position is known to be a multiple of their lcm. For $p^j\leq M$, if $c_j$ anchor positions are known to be multiples of $p^j$, adding the $t$ highest $p$-valuation positions outside the anchors guarantees at least
$$c_j+\min(t,\max(0,\lfloor M/p^j\rfloor-c_j)).$$
multiples of that power. Summing gives a lower bound on $v_p$ of the product; works simultaneously across prime powers by nested divisibility. Combine the sets chosen for different primes; overlaps are allowed, since each prime bound survives taking the union. Count the anchor positions only once. The exact check covers **32,678** sets this way.

The only remaining set is ({21,35,42,49,63,70}). Cover the other five in at most six positions. If a multiple of 70 is fresh, add it. Otherwise 70 divides the existing product, and so does the five-input target $H'$. The additional demand is at most $\gcd(H',70)=70$, which is supplied by two fresh multiples of (10,7): there are at least seven multiples of 10 and ten multiples of 7 in an interval of length 70. This exhausts the cases.

### Sharpness

Take the six-input subset ({221,289,299,323,391,437}) of Hu's seven-input example and the same interval ([96361,96797]). The target is $13^2 17^5 19^2 23^3$. Apart from $T=96577=13\cdot17\cdot19\cdot23$, each position is divisible by at most one of those four primes: distance to $T$ is less than the smallest product of two distinct primes. There is one multiple of $17^2$, none of $17^3$ or $23^2$. If $T$ is selected, at least (1+3+1+2) additional positions are needed; without it, at least (1+4+1+3). The eight offsets (0,13,19,-23,23,-51,-17,17) from $T$ achieve coverage.

## Replay

Run `sh verify.sh` with Python 3.10+ and a C++17 compiler. The Python and C++ scanners use exact integer arithmetic. The checker confirms the proof's finite steps but is not a Lean formalization; the known bounds for smaller orders are mathematical inputs.

References: [Erdős problem #708](https://www.erdosproblems.com/708); [Tripodo, four- and five-modulus bounds and references](https://hexagonmath.org/2611.00694v1); [Bergström, same six-modulus value](https://doi.org/10.5281/zenodo.24366897); [Hu, Section 3–4 and explicit seven-input witness](https://aixiv.online/pdf/2611.03374).
