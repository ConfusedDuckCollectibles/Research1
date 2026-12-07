# The ordinary reduction spectrum of a fourfold with CM discriminant −43

Let E be the characteristic-zero elliptic curve with CM by the maximal order O of discriminant −43. Among **all 69 principal polarizations** on E⁴, precisely 11 are decomposable, and none of the 58 indecomposable ones is a genus-four Jacobian over C. At a good **ordinary split prime**, some indecomposable class on the reduced elliptic product becomes a geometric genus-four Jacobian **if and only if the prime occurs in the 45-prime list** in [spectrum.txt](spectrum.txt). The list distinguishes the two primes of O over each rational prime and the polarization labels. It does not decide rational descent or the possible number of points on a descended curve at those exceptional primes.

For primes p with floor(2√p)=m and m²+43=4p outside that finite list, the maximum number of points of genus-four curves satisfies **Nₚ(4) ≤ p+4m−1**. This certifies [278 upper bounds for p≤1,000,000](bounds.csv) without asserting priority for each individual bound. For example, N₁₆₇(4)≤266, N₁₉₃(4)≤300, and N₂₅₁(4)≤374.

## Exhaustive values and specialization

We apply the [CM-and-ball normalization used for F101](../exact176/) to the entire [Schiemann catalogue for O⁴](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4). Each label gives an exact Schottky coefficient a+bw, where w=(1+sqrt(−43))/2. The first and second methods use different certified symplectic bases, different theta expansions (second-order duplication versus direct characteristics), and independent elliptic normalizations. They return identical integers for all 69 labels.

The zeros are labels **13, 33, 41, and 62–69**. Their forms each have a block decomposition in the listed basis after at most a permutation. For classes 13 and 33 use the coordinate sets 1,3 and 2,4; for 41 use 1,4 and 2,3. Classes 62–69 have a principal first coordinate splitting off. Every other class is nonzero, so none is decomposable or a genus-four Jacobian in characteristic zero.

At an ordinary split prime p (necessarily p>7 here), the reduction of E has geometric endomorphism ring O. For this CM order of class number one, the ordinary elliptic curve with that maximal geometric CM order is unique up to geometric isomorphism at either prime above p: the Hilbert class polynomial is linear. The specialization of O identifies the lattice classification before and after reduction; splitting as a principal product is equivalent to the existence of a nontrivial self-adjoint idempotent and is unchanged. Thus a nonzero label becomes a geometric Jacobian at the prime w↦r precisely when a+br vanishes in Fp, by [the Schottky–Igusa criterion](https://arxiv.org/abs/2004.08315), Theorem 5.8. A prime can occur only if it divides the positive norm a²+ab+11b². We factor these integer norms, verify each factorization and primality, take only split primes, and test both roots r of r²−r+11 in each residue field. The factorizations are finite and all prime factors fall within the range of deterministic primality verification. No nonsplit or bad-reduction characteristic is classified here.

In particular **neither prime over 101** makes any of the 58 indecomposable polarizations a Jacobian. This gives a direct exclusion for the full pure trace −19 type, without needing symmetry or covering exclusions for 63 of the listed polarizations. The previously published 176 maximum remains unchanged.

## The prime-field point-count consequence

When m²−4p=−43 and m=floor(2√p), attaining p+1+4m would force the pure (T+m)⁴ real Weil type. For clarity, write the roots as t_i and shift them to m+1+t_i. These are positive, since |t_i|≤2√p<m+1. The shifted monic integer polynomial has product a positive integer and root sum 4 in the defect-zero case; by AM–GM all four roots must be one. Then the Frobenius order is maximal and principal (O), and the classification above applies to the entire pure ordinary isogeny class, not just one selected Jacobian. Outside the exceptional primes this forbids defect zero.

Defect one is impossible as well. Its shifted root sum is 5. Each monic irreducible factor with positive roots has integer trace at least its degree, again by AM–GM. Exactly one factor has trace degree plus one; the others must all be X−1. For degrees two through four, the only positive-root irreducible possibility of trace degree plus one is X²−3X+1. The [exact check](spectrum.py) enumerates the coefficients with Maclaurin bounds and counts roots with Sturm's theorem. Including the linear case X−2, the only candidate products are (X−1)³(X−2) and (X−1)²(X²−3X+1). Both split with resultant one and hence cannot be a smooth curve's Jacobian by [Howe–Lauter](https://arxiv.org/abs/1202.6308). This gives the bound two points below the Hasse–Weil–Serre bound.

There are exactly 278 primes p≤1,000,000 of the displayed trace-discriminant form with m=floor(2√p), and none is in the exceptional list. This follows by enumerating integer m; it is not an infinitude claim for primes represented by a quadratic polynomial.

### First example: F167

An explicit, geometrically connected fiber product over F167 is obtained from

    y² = x³+x+18
    z² = (8x+65)³+(8x+65)+18.

The cubic right-hand sides are squarefree and coprime. Their double covers have just the branch point at infinity in common, so the normalization has genus four by tame Riemann–Hurwitz. There are 262 affine points and two over infinity because 8 is a square in F167. Thus **264≤N₁₆₇(4)≤266** by this calculation. The analogous lower bounds are not obtained for all 278 primes.

## Replay

Use Python 3, NumPy, SymPy and python-flint 0.9.0.

```sh
curl -fLsS https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4 -o catalogue.txt
printf '%s\n' '1f3428cec1776bd6eefbba758350f0fa96eb12577f2ccb1e7aeafa9f2a108dd0  catalogue.txt' | sha256sum -c
OPENBLAS_NUM_THREADS=1 python3 certify.py 1 8 > all1.txt
OPENBLAS_NUM_THREADS=1 python3 certify.py 2 8 > all2.txt
python3 spectrum.py
python3 witness167.py
```

The result is computer assisted and not externally peer reviewed.
