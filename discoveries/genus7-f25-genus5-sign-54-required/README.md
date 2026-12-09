# The genus-five sign cover would need exactly 54 rational points

**Result.** In the maximal-elliptic 86-point candidate for a genus-seven curve over F₂₅, suppose the quadratic sign cover has genus five. Then it must have exactly **54** F₂₅-points. In particular the hypothetical cubic cover can have **no unramified rational 3-cycle fibers** in this branch. We exclude every alternative with at least 57 sign-cover points. The 54-point subcase, other sign genera, and the ordinary Weil type remain open; the overall bound for the genus-seven maximum is still **84–86**.

## What is tested

By the [cubic-cover reduction](../genus7-f25-86-cubic-cover/), the hypothetical cubic C maps to the maximal elliptic curve E, and the quadratic sign cover D/E has two rational total branch places, both split in D, when D has genus five. If u is the number of unramified rational base places with cubic Frobenius a 3-cycle, the same fiber count as in the [genus-four exclusion](../genus7-f25-genus4-cubic-lift-exclusion/) gives N₁(D)=54+3u. There are eight degrees of simple ramification. We test all cases u>0.

| N₁(D) | Normalized sections passing N₂ and initial branch check | Passing smoothness and N₃/branch counts | Oriented pairs tested | Survivors |
|---:|---:|---:|---:|---:|
| 57 | 656,288 | 210,608 | 157,061,776 | 0 |
| 60 | 64,416 | 20,440 | 17,283,480 | 0 |
| 63 | 1,848 | 664 | 617,520 | 0 |
| 66 | 40 | 0 | 0 | 0 |
| 69 | 0 | 0 | 0 | 0 |

The exact Weil-polynomial sieve yields no candidates above 69. These are normalized sections and oriented branch pairs, not isomorphism counts.

## Finite checks

1. **Arithmetic screen.** For the real Frobenius variable shifted by 10, write the sign polynomial as xG(x) with G quartic. For b=2 the earlier mod-3 congruence gives G≡x(x³−10x²+29x−25) mod 3. The roots of G lie in [0,20] and have sum 76−N₁(D). Enumerate coefficient bounds with derivatives and exact Sturm counts; use the same mod-2 simple-branch sieve, orbit-count test through degree eight, and reduced-resultant conditions as in the [genus-four sign census](../genus7-f25-genus4-sign-cover-census/). The program expands Weil numerators by integer convolution instead of symbolic substitution. It uses N₁,N₂,N₃ and the first three simple-branch counts as necessary screens; it need not settle the remaining coefficients of the zeta function.
2. **Two line-bundle classes.** E can be taken as y²=x³+1, with E(F₂₅)=E[6]. A degree-four line bundle is represented by 3O+P. Translations act by 4E(F₂₅), leaving four classes represented by E[2]. The order-three automorphism acts transitively on the nonzero classes. Thus use 4O and 3O+P for P=(−1,0). For the squared sections, bases are (1,x,y,x²,xy,x³,x²y,x⁴) and (1,x,y,x²,xy,x³,1/(x+1),y/(x+1)), respectively. Their allowed pole orders and linear independence give eight-dimensional Riemann–Roch spaces. Enumerate all 6,357,828,776 projectively normalized sections in each class; both twists are covered by selecting the larger rational point count (at most one twist has N₁(D)≥57). At P the quadratic-character frame for the coefficient of 1/(x+1) differs from the y-parameter frame by a factor of 3, a square in F₂₅. At O the leading scale is likewise a square.
3. **Extension counts and reduced branching.** Count fibers over F₆₂₅ and F₁₅₆₂₅, using Frobenius orbit representatives. Check reduced zero divisors via the norm on the elliptic equation: after clearing denominators write A+B y, remove gcd(A,B), test its squarefreeness and intersections with the branch of x and with the residual norm A²−(x³+1)B², and test the residual norm for repeated roots. The pole supports are checked separately for simple zeros or no zeros. In the nontrivial class the possible factor x+1 in the norm is the separately handled P.
4. **Cubic-lift obstruction.** For w²=f and g a section of the degree-four line bundle, keep g for which g²−f has eight distinct rational zeros. The divisor of H=(g+w)/(g−w) is then rationally supported. As in the [genus-four exclusion](../genus7-f25-genus4-cubic-lift-exclusion/), the anti-invariant cubic residue logs at ordinary split places satisfy linear equations modulo 3 from Weil reciprocity. In the P frame for g at P use y/(x+1) to trivialize; the corresponding f value is the leading coefficient of 1/(x+1) divided by 3, since y²/(x+1) specializes to 3. For each pair of split rational places, discard any equation with H nonunit at either selected total place. The two possible orientations give two right-hand sides up to simultaneous sign. The vector of logs at the other split rational places would have exactly u nonzero entries. For u=1 the bit-mask test intersects the possible signed single-coordinate vectors across all retained equations. For u≥2 the checker eliminates equations over F₃ and enumerates all free-variable assignments of weight at most u, rejecting unless some completed solution has weight exactly u. None does. Since any true lift must satisfy every retained equation, it is not necessary to generate the entire group of such relations.

## Replay

Run `bash replay.sh` on x86-64 with a C++20 compiler, OpenMP, Python 3, SymPy and curl. It downloads the shared exact-arithmetic helpers at a pinned commit. AVX-512 VBMI makes the full rational field scan practical; a scalar fallback evaluates the same sums. Set `OMP_NUM_THREADS` to choose the number of threads. The optional `--double` changes the sampled reciprocity relations and verifies the same exclusion. The table can be compared with `results.csv`. The result is computational and has not been reviewed externally.
