# Infinitely many gravity-balance points for sufficiently separated shells

Rubel's question asks whether a universe of discrete positive masses must have a point where gravity balances. This note proves an infinite family of balance points under a restriction on **where the masses are**, but not on their angular arrangement or on convergence of the unnormalized potential. In three dimensions, it is enough for successive occupied shell radii to differ by a factor of at least **80**, provided the ordinary force series converges absolutely. No spherical symmetry or shell-barycenter condition is required. The unrestricted question in three dimensions is not settled here.

## Theorem

Fix n≥2. For j=1,2,… put finitely many distinct positive point masses on the sphere of radius r_j about the origin, with total mass M_j>0. Allow any additional finite collection of distinct positive masses. Suppose that r_{j+1}≥q r_j and Σ M_j/r_j^(n−1)<∞. Write
```
F(x) = b + Σ_p m_p (p−x)/|p−x|ⁿ
```
away from the masses, allowing any fixed vector b (take b=0 for Rubel's question). For q sufficiently large depending only on n, F has zeros escaping to infinity. In n=3 one can take q=80.

More explicitly, a sufficient q admits constants 1<λ<Λ<q satisfying
```
A(Λ) + E(Λ) < B(λ) − E(λ),
A(s) = 1/(s−1)^(n−1),  B(s) = 1/(s+1)^(n−1),
E(s) = (n−1)s / [(q−1)(1−s/q)ⁿ].
```
For every n in the theorem one can fix λ=101/100 and Λ=24/5 and take q large, since B(λ)>A(Λ) and both errors tend to zero.

## Proof

The force series converges uniformly on compact subsets away from the masses: each sufficiently distant shell contributes at most a constant times M_j/r_j^(n−1) there. Near each site the other terms remain bounded.

Set t_j=M_j/r_j^(n−1). Since t_j>0 and tends to zero, there are arbitrarily large indices j with t_j≥t_k for all k>j: each tail attains its maximum. Use only those indices, beyond the radius of every additional finite mass. Denote interior mass up to shell j (including the finite extras) by S_j and set H_j=S_j/r_j^(n−1)≥t_j. Let D_j be b plus the field of all shells k>j at the origin.

**Exterior error.** A point force at displacement y has Jacobian of operator norm (n−1)m/|y|ⁿ: the direction of y and its orthogonal complement give eigenvalues (n−1)m/|y|ⁿ and −m/|y|ⁿ. (The sign convention is for the derivative in the observation coordinate.) Along the segment from 0 to x on the sphere |x|=s r_j, each site on shell k>j stays at distance at least r_k−s r_j. Therefore the exterior field, including b, differs from D_j by at most
```
(n−1) s Σ_{k>j} t_k (r_j/r_k)(1−s r_j/r_k)^(-n)
≤ (n−1) s t_j (1−s/q)^(-n) Σ_{h≥1} q^(-h)
= E(s)t_j ≤ E(s)H_j.
```

**Interior field.** For |x|=s r_j, all interior sites have |p|≤r_j, so the total norm is at most A(s)H_j. The radial component points inward with absolute size at least B(s)H_j. To see the second bound, put u=|p|/r_j and t=p·(x/|x|)/r_j. The inward radial factor of one mass in units m/r_j^(n−1) is
```
(s−t)/(s²+u²−2st)^(n/2),    −u ≤ t ≤ u ≤ 1.
```
Its derivative in t has sign given by (n−1)s²−u²−(n−2)st, which is positive since it is at least (s−u)((n−1)s+u)>0. Its minimum is thus at t=−u, with value (s+u)^(1−n)≥B(s). Sum over the interior masses.

**Two possible boundary degrees.** Pick a fixed number η strictly between A(Λ)+E(Λ) and B(λ)−E(λ). If |D_j|≤ηH_j, use the smaller sphere of radius λr_j. Its field has a strictly inward radial component and its normalized field has degree d=(−1)ⁿ, by straight-line homotopy to the inward radial field. Otherwise use the sphere of radius Λr_j. The difference between F and the constant D_j is at most [A(Λ)+E(Λ)]H_j<|D_j|, so this normalized field has degree zero. These two permitted degrees are all we need; we do not need the same case to occur repeatedly.

Choose a subsequence of these selected spheres with at least two occupied shells between each successive pair, which is possible because the record indices are unbounded and both choices of sphere lie strictly between shell j and shell j+1. Remove a small ball around each of the m mass sites in such an annulus; m≥2. On each ball boundary, oriented as a sphere about its site, the normalized field has degree d because its own attractive singularity dominates the bounded other terms. If there were no zero in this punctured annulus, the normalized field would extend continuously across it. The total degree on its oriented boundary would then be zero. In the usual outward sphere orientations this demands
```
degree(outer sphere) − degree(inner sphere) = m d.
```
The left side has absolute value at most 1, since both terms belong to {0,d}; the right side has absolute value at least 2. Thus each of infinitely many disjoint annuli has a zero. The proof does not assume isolated or nondegenerate zeros.

**Three-dimensional constants.** Set q=80, λ=101/100, Λ=24/5 and η=11/50. The inequalities
```
A(Λ)+E(Λ) < 0.215558 < 0.22 < 0.220955 < B(λ)−E(λ)
```
are checked with exact fractions in [check.py](check.py). Larger q only reduces E. More generally, allow each group j to have radii in [r_j, κ r_j] for any fixed κ≥1. Replace 1 with κ in A and B and require κ<λ<Λ<q and Λ>λ+2κ; these conditions give B(λ)>A(Λ) and the same proof works for sufficiently large q. The exterior lower radius is unchanged and the derivative argument uses u≤κ<λ. The script verifies that the explicit three-dimensional constants also work unchanged for κ=1.001.

## Why the force-only assumption matters

For instance, in three dimensions use r_j=80ʲ and put one mass M_j=r_j²/j² on each shell, rotating through three coordinate directions. Then Σ M_j/r_j²=Σ1/j² converges whereas Σ M_j/r_j=Σr_j/j² diverges. There is no central symmetry, and all masses can lie in the positive octant so the origin is not an equilibrium. The theorem still gives balance points arbitrarily far out.

[Clunie, Eremenko and Rossi (1993)](https://doi.org/10.1112/jlms/s2-47.2.309) study equilibrium existence and potential barriers; [Eremenko's problem statement](https://www.math.purdue.edu/~eremenko/dvi/equil.pdf) distinguishes force summability from potential summability. [Ferudun (2026)](https://doi.org/10.5281/zenodo.23290393) studies barriers under potential summability and their failure in examples. Here the argument uses the degree of the **force** on selected spheres rather than requiring the potential to be uniformly small on them. [Eremenko and Zhang (2026)](https://arxiv.org/abs/2611.17218v2) construct counterexamples for logarithmic potentials in the plane without the separation assumption used here.

Replay the constants with standard-library Python: `python3 check.py`. The proof above gives the infinite result; the script is not a finite scan for zeros.
