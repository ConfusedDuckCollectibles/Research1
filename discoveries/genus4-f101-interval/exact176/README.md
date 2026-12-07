# The genus-four maximum over F101 is exactly 176

**The largest possible number of F101-rational points on a smooth projective geometrically connected genus-four curve is 176.** This closes the gap in the [previous bounds](../README.md). The remaining 178-point candidates are ruled out by computing six nonzero Schottky–Igusa values in characteristic 101. Two rigorous complex-ball evaluations recover the same exact algebraic integers before reduction. This is a computer-assisted proof, not yet externally peer reviewed.

## 1. What was left

The [initial reduction](../README.md) excludes 179 and above and gives a curve with 176 points. The [177 proof](../mixed177/) excludes 177. At 178, the [mixed-isogeny exclusions](../CANDIDATE178.md) leave only the fourth power of the ordinary elliptic type of trace −19, with endomorphism order O of discriminant −43. The [symmetry and covering checks](../pure178/elliptic-cover/) reduce the principal polarizations in [Schiemann's list](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4) to labels **15, 17, 24, 25, 28, 29**. We test precisely these remaining classes without assuming that their curves have automorphisms.

## 2. A common characteristic-zero lift

Write K=Q(sqrt(−43)), w=(1+sqrt(−43))/2 and O=Z[w]. Use the [elliptic curve 1849a1](https://www.lmfdb.org/EllipticCurve/Q/1849a1/):

    E: y²+y = x³−860x+9707.
    η = dx/(2y+1),   c4 = 41280,   Δ = −43³,   j = −884736000.

This is the CM j-invariant of the lattice Z+Zw. As a check, the discriminant −43 has just one reduced ideal-class form (1,1,11). Thus the CM j is a rational integer, and the [second evaluator](independent.py) recovers it from a certified q-expansion. All of the elliptic endomorphisms are defined over K: their action on the invariant differential is injective in characteristic zero, and those eigenvalues belong to K.

For a positive definite unimodular Hermitian matrix H from the list, put the corresponding principal polarization on E⁴ via the product polarization composed with H. This defines a principally polarized abelian variety over K. Its complex period lattice is a common elliptic-period multiple of O⁴, and its alternating form on O⁴, with principal product form normalized to have e_i paired with w e_i by +1, is

    (x,y) ↦ coefficient of w in conjugate(x)^t H y.

The reduction of E modulo 101 has 83 points, so its quadratic twist is the desired elliptic type with 121 points. Twisting all four factors by central negation does not alter the geometric polarized variety. The endomorphisms extend at good reduction, and specialization identifies the CM order with the full endomorphism order (it is already maximal, since the Frobenius discriminant is −43). We test both specializations w=10 and w=92. Thus the calculation covers either identification of O, not just one CM embedding.

## 3. Why the complex computation gives an exact finite-field certificate

Let S be the weight-eight, level-one Schottky form in the normalization

    S(Z) = 16 sum_even(theta[a,b](Z)^16)
           − (sum_even(theta[a,b](Z)^8))².

This is 256 times the difference of the two rank-16 even unimodular lattice theta series (with this sign convention), hence has integral Fourier coefficients; see [Igusa](https://doi.org/10.1007/978-3-0348-5452-8_24) and [Matone–Volpato, Eq. (3.4)](https://arxiv.org/abs/1102.0006). The level-one integral q-expansion principle ([Faltings–Chai](https://doi.org/10.1007/978-3-662-02632-8), Chapter V, §1) gives an integral section of the eighth power of the determinant Hodge line. At 101 it is a unit multiple of the form in [Kirschmer–Narbonne–Ritzenthaler–Robert, Theorem 5.8](https://arxiv.org/abs/2004.08315); any genus-four Jacobian must have S=0.

Use η on each elliptic factor to give a rational basis of differentials on E⁴. The coefficient s_H of the modular section in the eighth power of their wedge is in K. It is integral at all finite primes except possibly over 43 by good reduction of E together with its polarized product structure. It is also integral there: complete the square using Y=y+1/2 and scale x=u²X, Y=u³Y′ with u⁴=43. Then the new short Weierstrass coefficients are −20 and 21u²/4, and the discriminant is −1. If η′ is the integral differential of this good model, η=u⁻¹η′, so s_H is u³² times the coefficient in the integral differential basis of the good model. That coefficient is integral. The polarized abelian variety has good reduction over this extension as well: all endomorphisms extend on the good product, and H defines a principal polarization. Integrality in the extension implies integrality in K. Consequently **s_H is in O, not merely close to an algebraic integer**.

In the computation a symplectic change of basis of O⁴ gives period blocks B₁,B₂ in M₄(K), before multiplying by the common elliptic period Ω_E. Set Z=B₁⁻¹B₂. The normalized coefficient is

    s_H = S(Z) × (c4/E4(w))^8 / det(B₁)^8.

Indeed c4=(2π/Ω_E)^4 E4(w). The analytic Fourier normalization uses the wedge of 2πi times the normalized complex coordinate differentials. Switching to the given algebraic differential therefore multiplies the scalar by ((2πi)^4/det(Ω_E B₁))^8. The powers remove the choice of fourth root of Ω_E^4. No guessed transcendental scale is involved.

We enclose s_H as a complex ball and from it enclose the two real coefficients a,b in s_H=a+bw. Because they are integers, enclosing exactly one possible integer in each coordinate identifies s_H exactly. Comparison modulo the two primes above 101 gives:

| Schiemann label | a | b | w=10 | w=92 |
| ---: | ---: | ---: | ---: | ---: |
| 15 | −96560533310857102052567285760 | 0 | 26 | 26 |
| 17 | 8914656520180247196126412800 | 0 | 98 | 98 |
| 24 | −64343658324813172223571394560 | 0 | 84 | 84 |
| 25 | 119120368188945103553738833920 | 0 | 52 | 52 |
| 28 | −105817148939239385338478592000 | 74650596783052820242445107200 | 46 | 19 |
| 29 | −31166552156186565096033484800 | −74650596783052820242445107200 | 19 | 46 |

Every residue is nonzero. Hence none of the six is a genus-four Jacobian in characteristic 101, even geometrically. This rules out 178 and completes the proof.

## 4. Independent evaluation and replay

The first calculation uses second-order theta constants, summing lattice vectors according to residues modulo 2 and applying the duplication formula. It uses box cutoff 14 and gives radii below 10⁻²⁴ in the recovered coefficients. The second calculation uses **different integral symplectic bases**, sums the original theta constants by residues modulo 4 with box cutoff 20, and computes the elliptic normalization by a separately bounded Eisenstein q-series. It recovers the same integers and residues without using the duplication identity. Both verify the integral symplectic basis equation and positive definiteness at each tested period. Both use rigorous FLINT/Arb balls.

For the theta error, each code certifies Im(Z) > (2/5)I by Sylvester's criterion. Thus in lattice coordinates z the summands are bounded in absolute value by exp(−c·||z||²), where c=π/5 in the first method and c=π/10 in the second. Bounding the complement of the box by four coordinate tails with geometric majorants gives an explicit error propagated through all subsequent arithmetic.

From this directory, install Python 3, SymPy, NumPy and python-flint (tested with python-flint 0.9.0); then run:

```sh
curl -fLsS https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4 -o catalogue.txt
printf '%s\n' '1f3428cec1776bd6eefbba758350f0fa96eb12577f2ccb1e7aeafa9f2a108dd0  catalogue.txt' | sha256sum -c
python3 compute.py 14
python3 independent.py 20
python3 check.py
```

The [first](swift.txt) and [second](independent.txt) logs record the enclosures and residues. The last script checks the lower-bound witness and residue table using integer arithmetic only; it is not a replacement for the analytic enclosures or the preceding eliminations.

The [complete 69-class calculation](../cm43-spectrum/) independently confirms that only the decomposable classes vanish at either prime over 101, and gives the full ordinary split-prime spectrum.
