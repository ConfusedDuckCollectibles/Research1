# Genus-four Jacobians from discriminant −67: exact reduction spectrum

Let E be the complex-multiplication elliptic curve with endomorphism ring O = Z[w], w²−w+17=0. For **all 301** principal polarizations of E⁴, this calculation gives the exact integral value of the Schottky modular form. Exactly 23 are decomposable, and **none of the other 278 is a genus-four Jacobian in characteristic zero**. For good split rational primes p>7, the indecomposable reductions become geometric Jacobians at precisely the places in [the 275-prime spectrum](spectrum.txt). The list identifies both the polarization and the residue w↦r. Geometric status alone does not establish descent or which Frobenius sign is realized by a curve.

For p with m=floor(2√p) and 4p−m²=67 outside the spectrum, **Nₚ(4) ≤ p+4m−1**. Among primes p≤1,000,000, [339 upper bounds](bounds.csv) improve the general Weil–Serre bound by two. Explicit curves additionally give the exact maxima **N₄₇₉(4)=652**, **N₈₈₇(4)=1122**, and **N₂₁₇₉(4)=2550**; the first attains the general bound and the latter two attain the sharpened bound. Computer assisted; not externally peer reviewed.

## Exact algebraic normalization

Use [4489.b2](https://www.lmfdb.org/EllipticCurve/Q/4489/b/2), y²+y=x³−7370x+243528, with its invariant differential η, c₄=353760 and Δ=−67³. Its invariant j=−147197952000 is that of Z+Zw. There is one reduced ideal-class representative (1,1,17). Endomorphisms are defined over K=Q(w): the action on the differential is faithful and its values are in K.

We use the [same Hodge normalization](../genus4-f101-interval/exact176/) as for discriminant −43, with the appropriate CM form:

    S(Z) = 16 sum_even θ(Z)^16 − (sum_even θ(Z)^8)^2
    s_H = S(Z) (c₄/E₄(w))^8 / det(B₁)^8,   Z = B₁⁻¹B₂.

The integral q-expansion principle applies since S is a power-of-two multiple of the difference of the two rank-16 even unimodular lattice theta series. The anchored elliptic period Ω satisfies c₄=(2π/Ω)⁴E₄(w). The symplectic period blocks before multiplying by Ω are B₁,B₂, giving the displayed scalar with respect to the eighth power of the wedge of the algebraic differentials. The sign/choice of fourth root of Ω does not affect it. The odd-characteristic vanishing criterion is [Kirschmer–Narbonne–Ritzenthaler–Robert, Theorem 5.8](https://arxiv.org/abs/2004.08315).

The section coefficient s_H belongs to K and is integral at good places by the good polarized product and the η-normalization. At 67, set u⁴=67 and use x=u²X, y+1/2=u³Y. The new equation has coefficients −110 and 217u²/4, discriminant −1, and integral differential η′. Since η=u⁻¹η′, s_H is u³² times the integral good-model coefficient. The product polarization extends as a principal polarization to the good reduction of the product. Hence **s_H∈O**. The numerics identify the unique possible integer coefficients in rigorously certified balls; they do not infer algebraicity from numerical agreement.

## Exhaustive catalogue and reduction

Input is [Schiemann's D−67 catalogue](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-67/) in ranks 2, 3, 4. The script checks the rank-four alternating pairing and symplectic basis exactly, and the three catalogue masses from the recorded automorphism orders. All ideals are principal. A decomposable fourfold either has an elliptic factor (17 possibilities indexed by the rank-three catalogue) or is an unordered pair of indecomposable surfaces (3 available types, giving 6 pairs with repetition). By unique decomposition of principally polarized varieties there are exactly 23. Every decomposable one has S=0, and the two exact evaluations find exactly 23 zeros, thus there is no indecomposable zero in characteristic zero.

Mode 1 uses explicit boxed Gaussian sums, a proved tail bound and second-order duplication; mode 3 evaluates the theta constants using FLINT's independent interval theta routines and different integral symplectic bases. The E₄ normalizers use elliptic theta and a separately bounded Eisenstein series, respectively. Both return identical (a,b) in s_H=a+bw. Mode 2 is a third calculation using direct characteristics modulo four and separate bases; it independently agreed at all 301 labels.

Specialization preserves decomposability in both directions here because ordinary reduction at a split prime preserves the maximal geometric elliptic CM ring; for the fourth power the endomorphism ring is the same matrix algebra over O, and decompositions correspond to self-adjoint idempotents. For each nonzero label, reduce a+bw at each root of w²−w+17 in Fₚ. All vanishing primes divide the positive norm a²+ab+17b² after removing common content supported only on 2,3,5,7,67. The script checks all norm factorizations and certifies the primality of their factors before testing residues. The common content is a unit at every good split p>7.

## Point-count bounds and witnesses

If m=floor(2√p), the Weil–Serre bound is p+1+4m. Equality forces the real Weil type (T+m)⁴: shift roots by m+1, use positivity and an integral product with sum four. At 4p−m²=67 the ordinary elliptic Frobenius order is O, so the entire pure isogeny class is accounted for by the principal ideal and Hermitian classification. Outside the listed exceptions, equality is impossible. Defect one is excluded uniformly: after the same shift, the sum is five and the sole excess-one irreducible factor is X−2 or X²−3X+1 (verified by Maclaurin bounds and Sturm counts); all other factors are X−1. In both cases the [resultant-one obstruction](https://arxiv.org/abs/1202.6308) excludes a smooth curve's Jacobian.

Adjoin √f(x), √g(x) to Fₚ(x) with the two cubics below. In each row the cubics are squarefree and coprime with one shared branch place, infinity. Over the algebraic closure there are seven branch places, all with inertia two; tame Riemann–Hurwitz gives 2g−2=−8+14=6. Their disjoint finite roots give independent square classes. Two exact counts, direct fiber counts and sums of the three quadratic-quotient counts, agree.

| p | f(x) | g(x) | Points |
|---|---|---|---:|
| 479 | x³+x+128 | u³+u+128, u=52x+187 | 652 |
| 887 | x³+5x+159 | u³+u+145, u=273x+225 | 1122 |
| 2179 | x³+2x+2154 | u³+u+1689, u=1268x+1765 | 2550 |

The manYPoints entries for [479](https://manypoints.org/Details.aspx?g=4&q=479), [887](https://manypoints.org/Details.aspx?g=4&q=887), and [2179](https://manypoints.org/Details.aspx?g=4&q=2179) displayed neither bound when inspected. This is not a priority claim.

## Replay

With Python 3, NumPy, SymPy, and python-flint 0.9.0:

```sh
base=https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-67
curl -fLsS "$base/dim4.gz" | gzip -dc > catalogue.txt
curl -fLsS "$base/dim2" -o dim2.txt
curl -fLsS "$base/dim3" -o dim3.txt
sha256sum -c inputs.sha256

# To reproduce the included arithmetic transcripts, run both:
OPENBLAS_NUM_THREADS=1 python certify.py 1 8 > all1.txt
OPENBLAS_NUM_THREADS=1 python certify.py 3 8 > all3.txt
python classify.py --factor
python witnesses.py
```

[fiber.cpp](fiber.cpp) is the search, not a prerequisite for verifying the exhibited curves. Its second argument is a minimum elliptic trace score and its third a target where the search can stop.
