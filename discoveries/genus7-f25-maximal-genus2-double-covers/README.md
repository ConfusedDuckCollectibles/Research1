# The exact maximum is 84 for genus-seven double covers of the maximal genus-two curve over F25

A smooth genus-seven curve over the field with 25 elements can have 84 rational points. This note proves a narrower upper bound: **84 is the most possible if the curve is a double cover of the 46-point genus-two curve.** It gives an explicit 84-point cover. It also excludes five of the remaining Weil-polynomial candidates for an unrestricted 85-point curve. The unrestricted maximum is still **84 or 85**. This is AI-assisted, computer-backed research and has not been externally peer reviewed.

## Base curve and the cover space

Put $\theta^2=2$ in $\mathbf F_{25}$, and $D:y^2=F(x)=\theta(x^5-x)$. The nonzero trace-zero elements of $\mathbf F_{25}/\mathbf F_5$ have order 8 up to an $\mathbf F_5^\times$ factor and are nonsquares; multiplication by the nonsquare $\theta$ makes all nonzero fibers square. Thus there are five finite Weierstrass points, forty other affine points, and one point at infinity: 46 points total.

This is the unique maximal genus-two curve over $\mathbf F_{25}$ up to isomorphism. A maximal Jacobian has $25$-Frobenius $[-5]$; in its integral Dieudonné module this gives $F=-V$, hence zero Cartier operator. Over an algebraic closure, make a Weierstrass point infinity and write the curve $y^2=x^5+a_4x^4+\cdots+a_0$. The zero Cartier matrix sets coefficients 9, 8, 4, and 3 of the square of the quintic to zero. The first two force $a_4=a_3=0$, and the coefficient at 4 then forces $a_2=0$. Smoothness gives $a_1\ne0$; translation and scaling give $y^2=x^5-x$. Two maximal forms in this geometric class are already isomorphic over $\mathbf F_{25}$: the induced Jacobian isomorphism commutes with the same scalar Frobenius, hence descends, and the action of curve isomorphisms on Jacobians is faithful.

Riemann–Hurwitz gives branch degree 8 for a genus-seven double cover of $D$. In odd characteristic, a double cover is given by a line bundle $L$ of degree 4 and a section $s$ of $L^2$ with simple zero divisor; over the base field include both constant square classes of the equation. This follows by taking the anti-invariant line in the direct image of the cover's structure sheaf; multiplication on that line specifies the section. Line-bundle classes are enumerated by the unique reduced Mumford pair $(u,v)$ of degree $d\le2$, where $u$ is monic, $\deg v<d$, and $u\mid F-v^2$. If $B$ is its finite effective divisor, then $L$ is the class of $B+(4-d)\infty$. See [Cantor's reduced-divisor construction](https://doi.org/10.1090/S0025-5718-1987-0866101-0). The code enumerates **1,296** classes.

The maps $x\mapsto x+1,2x,1/x$, with $y$ factors $1,\sqrt2,\sqrt{-1}/x^3$, and $y\mapsto-y$ preserve $D$. They give 11 orbits on those classes, of sizes $1,15,240,40,240,240,120,120,120,120,40$ in the code’s order. On inversion the base point moves from infinity to $(0,0)$; its difference with infinity is 2-torsion. The code subtracts that class when $d$ is odd. Thus every $L$ is represented, without requiring an assumption about the full automorphism group.

## Exact census

Factor $u=u_Ou_W$, with $u_W=\gcd(u,F)$ and $o=\deg u_O$. With $U=u_O^2u_W$, represent a section as (f=(a+by)/U). Use $deg a\le4+o$, $deg b\le1+o$, and impose $a\equiv b\widetilde v\pmod{u_O^2}$, where $\widetilde v^2\equiv F\pmod{u_O^2}$ lifts $v$. The congruence cancels poles on the opposite sheet, the $u_W$ factors account for even valuation of $x-a$ at Weierstrass points, and the degree bound is the allowed valuation at infinity. These seven independent coefficients give the entire space by Riemann–Roch. The evaluator divides out the corresponding even pole orders at the marked finite places and infinity before computing the local quadratic character. This normalization also counts ramified fibers correctly.

For each orbit representative the scan evaluates all $(25^7-1)/24=254{,}313{,}151$ projective coefficient vectors and tests both square classes. The two implementations independently compute the lifted root and evaluations (Newton/Taylor versus a full lift and binomial series), use different section bases and point orderings, count characters by norm versus exponentiation, and normalize different projective coordinates. Both return the same histogram in every orbit. They screen all sections first, including degenerate ones, and report the following marked counts:

| Count from local fiber scores | Sections found | Projective squares of sections of $L$ |
|---:|---:|---:|
| 84 | 5 | 0 |
| 85–87 | 0 | 0 |
| 88 | 1,448 | 1,448 |
| 89 | 458 | 458 |
| 90 | 1,998 | 1,998 |
| 91 | 1,994 | 1,994 |
| 92 | 1,263 | 1,263 |

These are not counts of distinct curves. In particular, all nominal scores above 84 arise from projective squares. The checker independently builds each $H^0(D,L)$ (dimension 3), takes all 651 projective squares per orbit, and verifies membership for each high-score section. Such a section has an even zero divisor, so it cannot give a smooth genus-seven cover.

## A simple 84-point witness

Use the normalization of the cover
$$
 z^2=\frac{\theta(1+(3+2\theta)x^4)}{x}.
$$
The quartic numerator has four simple roots and is disjoint from the Weierstrass locus: no nonzero element of $\mathbf F_5$ is a root, and zero is not a root. Each root gives two simple geometric zeros on $D$. Poles at $x=0$ and infinity on $D$ have even orders 2 and 6. There are exactly eight geometric branch points, so the genus is seven and the cover is geometrically connected. Direct fiber counting gives 80 points over finite $x\ne0$, plus two over each of $x=0$ and infinity. The witness checker does not use the line-bundle census to count it.

## Consequence for the 85-point case

Use $x=F_q+V_q+10$ in the shifted real Weil polynomial. For each of the following possibilities the $x^2$ factor gives a maximal abelian surface $A$ in the Jacobian:

- $x^2(x-2)^2(x^3-7x^2+11x-4)$
- $x^2(x-4)(x-2)(x-1)(x^2-4x+2)$
- $x^2(x-2)(x^4-9x^3+26x^2-27x+8)$
- $x^2(x-2)^3(x^2-5x+2)$
- $x^2(x-4)(x-2)^3(x-1)$

If $B(x)$ is the complementary polynomial, its constant term has absolute value 16 or 32. The restriction polarization of $A$ has degree $\delta^2$, with $\delta^2\mid |B(0)|$ as follows. The shifted real endomorphism $x$ kills the common kernel, and its degree on the complement is $|B(0)|^2$, so the kernel has no 5-primary part. Also $F_q+5$ kills it, and its degree on the complementary fivefold is $5^5|B(0)|$, by $(F_q+5)(V_q+5)=5x$. The two degree bounds then give the stated divisibility. Trivial gluing would split the Jacobian polarization. As in the [preceding abelian-surface reduction](../genus7-f25-86-four-types/), the image cycle on the dual surface has adjugate type, and when the type is $(1,2)$ or $(1,4)$ it is primitive and has arithmetic genus at most 5. Hence only $(2,2)$ can remain: the map must have generic degree two onto a principal divisor, whose normalization is genus two and whose Jacobian is the dual maximal surface. The census rules out these five cases. Other Weil types are still open.

## Replay

Run `sh replay.sh` with Python 3, a C++17 compiler with OpenMP, and an x86 CPU with AVX2 and POPCNT for the first scan. Use `OMP_NUM_THREADS` to choose worker count. No downloads or third-party code are required.
