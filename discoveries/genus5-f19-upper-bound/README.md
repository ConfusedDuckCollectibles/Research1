# A computer-assisted upper bound of 56 for genus five over F₁₉

**Result:** A smooth, projective, geometrically connected genus-five curve over F₁₉ cannot have 57 rational points. Combined with the existing upper bound of 57 and [Everett Howe’s 55-point example](https://manypoints.org/Details.aspx?e1=18187&e2=7569), this narrows the range to **55–56**. It does not rule out 56 or settle the exact maximum.

The core check does not construct or enumerate all genus-five curves. It enumerates much simpler auxiliary covers over two elliptic curves and checks necessary congruences and cubic-residue relations. The exhaustive run is backed by independent checks of several reductions and sample rows, not a second exhaustive run of the largest search. This note and code were developed with AI assistance and have not been externally peer reviewed.

## 1. Two real Weil polynomials, one cubic cover

Use the real Weil polynomial H(x), whose roots are the five Frobenius trace pairs; for 57 points their sum is −37. Put y=x+8. The shifted roots sum to 3. To enumerate without rounding, put z=4y+3: the z-roots sum to 27 and are strictly positive since their lower bound is 35−4√76. Maclaurin bounds on each elementary symmetric sum give the finite integer search in `weil.py`; exact Sturm counts test the lower endpoint. The upper endpoint for each z-root is automatic since all are positive with total 27. The code enumerates 14 polys. For each coprime factor grouping apply [Howe–Lauter, Prop. 2.8 and Thm. 2.2](https://arxiv.org/abs/1202.6308) with the reduced resultant of the radicals: resultant 1 disallows a Jacobian. Two remain,
```
y³(y²−3y−2) and y⁴(y−3).
```

The first has gluing divisor 2. Hence a hypothetical curve double-covers a genus-three curve of real Weil polynomial (x+8)³ or a genus-two curve of polynomial x²+13x+38. The former cover is unramified by Riemann–Hurwitz, hence has an even number of rational points. For the latter, writing Z for the zeta function, the mod-2 Euler identity for a quadratic cover says Z_C/Z_D² is a polynomial: each ramified closed place of degree d contributes 1−T^d, and unramified factors cancel mod 2. Yet here the quotient reduces to (1+T)⁶/(1+T+T²), not a polynomial. This excludes the first case.

For the second polynomial the gluing divisor is 3. By Howe–Lauter Prop. 2.5 there is a map of degree exactly 3 to a 25-point elliptic curve E. Its two possible isomorphism classes, checked by enumerating nonsingular short equations, are y²=x³+x+14 and y²=x³+2x+11. The computation in `lower.py` also verifies the 55-point witness, using its smooth normalization.

## 2. A cyclic cubic cannot have 57 points

In a cyclic cubic E-cover, tame Riemann–Hurwitz gives four geometric branch points. Each rational branch contributes one rational point and each unramified rational fiber contributes zero or three; 57 is divisible by three, so the number of rational branches is zero (three rational among four geometric points is impossible). The four points can only be one place of degree four or two of degree two. One degree-four place would have valuation 1 or 2 modulo three, violating the condition that the degree of the Kummer divisor is zero modulo three; the two degree-two places must have opposite nonzero weights. All their ordered pairs are considered. The line bundle of the weighted divisor’s cube root can be translated to 2O: multiplication by two on the rational 25-element elliptic group is bijective. Thus normalized data are a section of 6O, with simple zero at the first place and double zero at the second. The code solves the six linear conditions (values and, for the double zero, derivative, each in F₁₉²), verifies exact pole order six, and checks all three twists. Each base gives 1,218 admissible normalized forms from 30,450 ordered pairs and at most 17 completely split rational fibers, hence at most 51 rational points. The calculation agrees using two field presentations and with a separate divisor-function construction.

If the cubic is geometrically cyclic but has arithmetic S₃, its sign extension is the constant quadratic extension. Each unramified rational fiber then has exactly one rational point. Rational total ramification is impossible: the residue Frobenius must act on order-three inertia by the 19-th power, i.e. centralize it, whereas an odd permutation in S₃ inverts it. So that case has at most 25 rational points.

## 3. Geometric S₃ reduces to three finite searches

Let W be the S₃ Galois closure, D its discriminant quadratic cover of E, and r the number of geometric total-ramification points of C→E. Tame Riemann–Hurwitz gives genus(D)=5−r. The permutation characters of S₃ give
```
Z_W = Z_D (Z_C/Z_E)²
W₁ = D₁+64,  W₂ = D₂−208,
```
where X_i is the count over F_(19^i). The cover W→D is cyclic of degree three. Its branch product B=∏(1−T^d), over its closed branch places, satisfies Z_W/Z_D³≡B² mod 3 (the split and inert factors agree by the freshman’s dream). Taking the square root with constant coefficient 1 and using the known Z_C/Z_E gives
```
L_D B ≡ (1−T)²(1+T)⁸ mod 3.
```
Every degree d is 1 or 2: stripping the 3-power part, any other degree would give roots other than ±1 or multiplicity at least three at +1. Each branch place consumes at least one multiplicity at +1. At total ramification the residue Frobenius centralizes order-three inertia since 19^d≡1 mod 3; hence the place splits in D/E. Thus r=0, r=1 from a rational E-place, or r=2 from a degree-two E-place.

### Enumeration and point counts

For each r, D/E is quadratic with 8−2r geometric branch points. Its square-root line bundle has degree m=4−r and can be translated to mO because [m] is bijective on E(F₁₉). Therefore D is the normalization of Z²=twist·f for a section of 2mO with simple section-zero divisor. Enumerate the two twists of each projectively normalized f. The pole is 2m or 2m−1 (otherwise the section has a multiple zero at O); when m=4, negation on E allows taking the first nonzero odd-y coefficient of f in {1,…,9}. The pole-7 domain per base is 19⁶ and the pole-8 domain is (19⁷+19⁴)/2. Smaller repeated-root checks reject only demonstrably non-simple sections, and untested singularity is conservatively included.

W/D is unramified at rational D-places for r=0 and 2, and ramified at exactly two for r=1. Hence the rational count W₁ requires (D₁−32)/3 or (D₁−34)/3, respectively, nonsplit *pairs* of unramified rational places, with a possible pair over O omitted from the finite variables. For r=2 the cover W is genus 11; the [published upper bound 104](https://manypoints.org/Details.aspx?e2=5835) implies D₁≤40. For all r, W₂−W₁=D₂−D₁−272 is the contribution of closed degree-two W-places, a multiple of two. If b₁,b₂ denote counts of degree-one and degree-two D/E branch places, the number of rational unramified transposition places in E is (50−D₁−b₁)/2; each contributes six points to W₂−W₁. Every degree-two simple branch gives six, and every degree-two total-ramification place gives four. After subtracting these and the rational transpositions, the remaining contribution is a nonnegative multiple of 12 (from completely split unramified E-places of degree two). The r=0 cubic over D additionally requires exactly (D₂−D₁+136)/6 nonsplit degree-two pairs. This follows by writing its point-count difference over the two fields: each split D-place of degree two gives six W-points, and each nonsplit D-place gives zero. For r=1 the two rational branches of W/D each give one point over F₁₉², and all other counts over F₁₉² are multiples of three. Thus W₂≡2 and D₂≡0 mod 3. The only further lower bound in the r=1 filter is W₂−W₁≥6 times the number of rational unramified transposition places of E. Across all r, of the two constant twists at most one can attain the necessary rational count: the two D₁ values add to 50, and either admissible value must be at least 32.

### Cubic residue equations

Write W=D(g^(1/3)). At each closed D-place, write g as a uniformizer power times a unit, and take the unit’s cubic character as an element of F₃. The S₃ involution conjugates the cubic group to its inverse, so the characters at paired places have opposite signs, and the character at an involution-fixed place is zero when unramified. This follows from the transformation of g’s class in the Kummer group; a unit’s character does not depend on the uniformizer at unramified places, and residue Frobenius fixes the cubic roots of unity. Use one variable for each finite split sign pair of degree 1 or 2. Ramified places may also have unit variables (using x as local coordinate where needed), without a splitting requirement.

For each tested polynomial h, take the norm-one function ℓ=(Z−h)/(−Z−h). Use h in span(1,x,y) with nonzero y coefficient; the r=0 augmentation adds h with x² coefficient 1 or 2. Use only rows where finite zeros of h²−twist·f exhaust its degree by distinct places of degree 1 and 2, and omit leading cancellations at infinity. Then ℓ has known valuations ±1 at the associated split pairs and no unknown valuations elsewhere. At a fixed shared branch zero Z is a local parameter and gives no net valuation of ℓ. Tame Weil reciprocity, applying the cubic character to the norm of the tame symbols, gives
```
Σ v_P(ℓ) χ_P(g_unit) = Σ v_P(g) χ_P(ℓ_unit)  in F₃ .
```
Signs in tame symbols are cubes. The sums over conjugate places combine in pairs (division by 2 in F₃ is valid). The right side is zero for r=0. For r=1,2 its only possible contributions come from the selected branch pair with exponents opposite modulo 3. Leading units at a simple zero/pole use the derivative in x, or the explicit ratio at O from x∼t⁻², y∼−t⁻³. Nonzero cubes split a Kummer place; noncubes fail to split it. Consequently elimination is a necessary test, not a claim that every solution of the rows gives a cover.

For r=1,2 eliminate degree-two variables first, and compare resulting right sides with all sums of no more than the rational budget of signed columns. At a rational candidate branch its column is allowed to be free and does not count toward that budget; the bound is otherwise relaxed to ignore a potential nonsplit O. For r=0, reduce the homogeneous equations, reject if the kernel support cannot reach the required weights, and enumerate kernel vectors up to nonzero scalar. If the free rank exceeds 13 without a support contradiction, retain the case rather than treating it as excluded. Test exact degree-two weight and the rational interval allowing for O. The zero character vector cannot satisfy degree-two weight because D₂≥D₁ and (D₂−D₁+136)/6>0.

## 4. Reproduction

The companion files report exact totals and contain a complete standalone rerun. Install Python 3 and SymPy; compile C++20 with a recent GCC. The r=0 corpus has 988,093,822 normalized forms across the two elliptic bases and two pole orders, so the full rerun is substantial. Use `python replay.py --smoke` for a small integration check or `python replay.py --jobs 8` for an exhaustive run. The latter defaults to a fresh, separate run directory; generated case data and shard logs can be rebuilt and are not third-party data. Integer-only arithmetic is used. Solver output counts forms satisfying a necessary screening stage, not distinct isomorphism classes of covers.

Run `python check_shards.py` to check the archived normalized prefix intervals and exact totals independently of the search code. The archived totals are:

| Case | Enumerated | Reached residue equations | Retained |
|---|---:|---:|---:|
| r=0, pole 7 | 94,091,762 forms | 2,236,258 forms | 0 |
| r=0, pole 8 | 894,002,060 forms | 23,844,751 forms | 0 |
| r=1 | 68,977 eligible D models | 1,158,990 branch positions | 0 |
| r=2 | 573 eligible D models | 49,720 branch positions | 0 |

The r=1 result also agrees after swapping the nonsquare used to represent F₁₉². For r=2 an independent JavaScript implementation uses a different elimination/support calculation; run `python r2_models.py > r2.models` and `node r2_independent.mjs r2.models`. The largest r=0 case uses one exhaustive census, checked separately for coverage and sampled by other field representations and direct evaluation.

Credit for the previous upper and lower bounds belongs to the authors and maintainers of [manYPoints](https://manypoints.org/). The remaining 56-point possibility needs a separate argument or construction.
