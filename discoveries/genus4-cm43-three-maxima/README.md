# Exact genus-four maxima over F193, F283, and F563

The unrestricted maxima are **N₁₉₃(4) = 300**, **N₂₈₃(4) = 414**, and **N₅₆₃(4) = 750** for smooth, projective, geometrically connected curves. This combines explicit witnesses with the previously certified [CM −43 upper-bound method](../genus4-f101-interval/cm43-spectrum/). It is computer assisted and not externally peer reviewed.

## Explicit witnesses

For each row, take the smooth projective model of the function field obtained from Fₚ(x) by adjoining √f(x) and √g(x).

| p | f(x) | g(x), with u as specified | Affine | Above ∞ |
|---|---|---|---:|---:|
| 193 | x³ + 5x + 94 | u³ + 10u + 39, u = 102x + 114 | 300 | 0 |
| 283 | x³ + x + 24 | u³ + 2u + 251, u = 71x + 202 | 412 | 2 |
| 563 | x³ + x + 266 | u³ + 2u + 363, u = 113x + 509 | 748 | 2 |

The two cubics in each row are squarefree and coprime, as checked by exact polynomial gcds. Their square classes over the algebraic closure are independent: at the finite roots of each cubic one has odd valuation and the other has zero valuation. This gives a geometrically connected biquadratic cover of the projective line. Its branch locus consists of the six disjoint finite roots and infinity. Each inertia group has order two, including at infinity because both poles have odd order and the ratio is a unit. Tame Riemann–Hurwitz gives 2g−2 = −8+7·2 = 6, hence g=4.

The affine count sums the number of ordered square roots of f and g at each x. At infinity, the residue extension is determined by the square class of the ratio of their leading coefficients, giving either zero or two rational points. A second count sums the three quadratic-quotient counts and subtracts twice p+1; this identity follows from the three character sums at finite places, and the same local count at infinity. The quotient counts are (219, 221, 248), (315, 317, 350), and (609, 611, 658), respectively.

## Upper bounds

Write m=floor(2√p). Here m=27, 33, or 47, and m²−4p=−43 in all three fields. The Weil–Serre bound is p+1+4m, which is 302, 416, or 752. A curve at that bound would have the pure trace −m elliptic fourth-power isogeny type. For the ordinary elliptic curve in each type the Frobenius order is maximal of discriminant −43 and class number one, so the unpolarized variety is the fourth power of the corresponding CM elliptic curve. The [full exact classification](../genus4-f101-interval/cm43-spectrum/) computes the Schottky value for all 69 principal polarizations. Eleven are decomposable and the other 58 are nonzero at both primes over each of 193, 283, and 563. Thus no curve attains defect zero, even before considering rational descent. The small replay checks the table residues at roots (14,180), (17,267), and (24,540) of w²−w+11, respectively.

At one point below the bound, shift the real Weil polynomial roots tᵢ to m+1+tᵢ. They are positive, have sum five, and the shifted polynomial is monic integral. Any irreducible factor has trace at least its degree by AM–GM, with equality only for X−1. The sole excess-one factor is X−2 or X²−3X+1: Maclaurin's inequalities and exact Sturm root counts exhaust degrees two through four. Both are of resultant one with X−1. By the [Howe–Lauter splitting obstruction](https://arxiv.org/abs/1202.6308), neither product can come from a smooth connected curve. The two witnesses therefore attain the resulting upper bounds.

The public manYPoints detail pages for [193](https://manypoints.org/Details.aspx?g=4&q=193), [283](https://manypoints.org/Details.aspx?g=4&q=283), and [563](https://manypoints.org/Details.aspx?g=4&q=563) listed neither bound when checked on 7 December 2026. This is not a proof of priority.

## Replay

With Python 3 and SymPy, run `python replay.py` in this directory. The two included CM tables are copied from the preceding certificate; to rederive those coefficients, run the independent complex-ball methods in the [pinned CM certificate](https://github.com/ConfusedDuckCollectibles/Research1/tree/f92f593d1d7a0817275f360aeb0604be57149961/discoveries/genus4-f101-interval/cm43-spectrum). The witness counts, smoothness conditions, defect-one search, and reduction residues are checked exactly by the lightweight replay.
