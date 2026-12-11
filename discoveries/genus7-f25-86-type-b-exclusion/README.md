# Excluding the type-B 86-point genus-seven case over F25

**A smooth genus-seven curve over F25 with 86 rational points cannot have shifted real Weil type (B),** the type with polynomial `x^4(x^3-10x^2+29x-25)`. The previously reduced type (A) is still open. The unrestricted maximum remains between **84 and 86**, inclusive, using the [known 84-point construction](https://manypoints.org/Details.aspx?g=7&q=25) and the [earlier 86 upper bound](../genus7-f25-87-exclusion/).

The [preceding divisor-class reduction](../genus7-f25-86-surface-reduction/) put every type-B curve into one of two numerical classes on the same product of elliptic curves. We now enumerate those classes. There are 36 systems up to rational translation in each class and 10,172,526 nonzero sections up to scaling per system. In both classes, every candidate with exactly 86 points either has a projection fiber as a component or has a singularity at a rational point. Neither can be the smooth geometrically connected curve in the reduction.

This is a computer-assisted exclusion, with source and reproducible checks; it has not been externally or peer reviewed. Prepared with AI assistance.

## Which sections are enumerated?

Use `E: y²=x³+1` over F25. The 36 rational points and the order-six exponent are checked directly. The automorphism `w` multiplies the x-coordinate by the chosen primitive cube root. Use the same markings as the reduction: `j` is the coordinatewise fifth power, and `3s=(1+2w)(1+j)`. The endomorphism `s` is the degree-two quotient by `(−1,0)` followed by a scaling back to E.

The code identifies the precise scaling by checking the marking relation on all 576 E(F625) points. For clarity, for a kernel `(r,0)`, write `X=x−r`, `B=3r²`; the quotient after removing the quadratic term is `(X+r+B/X, y(1−B/X²))` on `y²=x³+2`. Divide its coordinates by `d²,d³` for `d^6=2`. Both sides of the marking identity have degree 18, so their difference has degree at most 72 (the degree is a positive quadratic form). A nonzero endomorphism of that degree cannot vanish on 576 distinct points. The encoded solution is `r=4,d=15` in the explicitly defined field basis.

Let V_a denote P=a, H_b denote Q=b, and G_u denote P=u(Q), where (P,Q) lies on E×E. The systems may be represented by

- Class 6: V_a + G_−1 + G_s + H_b − H_O;
- Class 7: V_a + H_b + G_−1 + G_w.

Moving (a,b) parametrizes all rational Picard-zero twists, via the two axes. The quotient of the rational points by the image of the corresponding polarization has 36 elements in each case. The code enumerates that image and checks coset coverage on all 1,296 pairs; translating a divisor preserves point counts and smoothness.

## Why the finite evaluation is exact

To each divisor add the companion graphs G_1 and G_−s or G_1 and G_−w. The identity represented by the rational function `x(P)-x(u(Q))` shows that the sum of two opposite graphs is linearly equivalent to twice the first-factor zero axis and twice the pullback of the origin on the second factor. The class-6 envelope is therefore the exterior product of the degree-five bundle `4O+a` and the degree-six bundle `5O+b` (the extra term from the nontrivial 2-torsion kernel point has Abel sum zero). The class-7 envelope has degree-five bundles `4O+a` and `4O+b`.

On the degree-five factor, translate `(1,x,y,x²,xy)` by `5a` or `5b`: it is a basis for the linearly equivalent `5[5a]` or `5[5b]` because the group exponent is six. For `5O+b` in class 6, add `x³` when b=O, or `(y+y_b)/(x−x_b)` when b is affine. The latter has just a simple additional pole at b; the apparent pole at −b cancels when distinct.

A section of the envelope comes from the target if it vanishes identically on each companion. The restrictions to the companions have degree at most 16; each companion supplies **36 distinct rational points**, so vanishing at those points suffices. Exact Gaussian elimination gives six dimensions for every system, as expected from the earlier reduction.

On a companion graph, raw evaluation would count all of its points as false zeros. Instead take the coefficient of order m on a transverse slice, where m is the number of companion graphs through the point. Both coordinate slices are transverse: the companion maps have degree 1 or 2 and are étale in characteristic five. This divides out the local companion equation up to a nonzero factor. The two resulting linear functionals (from slicing in either coordinate) are checked to be proportional and nonzero at each point. At a zero of the target the next term along each slice gives the corresponding derivative up to a nonzero factor. Thus both next terms vanishing proves a rational singularity. The code treats infinity, the vertical tangency at y=0, and poles of the degree-six basis explicitly. A known reducible reference divisor is recovered point-by-point for each class.

## Exhaustive check and independent count

The degree on either projection fiber is three. If the fiber is not a component, it has at most three rational points of the section's zero locus. In each fiber we compress the point evaluation forms to their exact rank-three span, tabulate how many are zero for each triple of values, and tabulate all projective six-vectors. A zero restriction marks a fiber component. The vertical pass and a separately implemented horizontal pass use different fibers, coefficient orders, and field packing.

Reported hits are directly replayed on the full 1,296 points, in uncompressed six-dimensional coordinates. After discarding hits with a component in either orientation, the two passes must agree on the exact remaining section set (normalized back to a shared coefficient convention). Each remaining hit is checked for a rational singularity. This is a necessary screen for smoothness, not an assertion that checking rational points alone generally certifies smoothness. Here no hit survives.

| Class | Sections counted per pass | 86 points, no vertical fiber | 86 points, no horizontal fiber | 86 points, neither fiber type | Survive rational singularity check |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 | 366,210,936 | 52,272 | 52,272 | 6,192 | 0 |
| 7 | 366,210,936 | 198,288 | 198,288 | 132,192 | 0 |

No quotient by a section symmetry is used: these are literal sums across chosen systems and may count isomorphic divisors more than once. The 72 systems cover all twists up to rational translation.

## Reproduce

Run `bash replay.sh` with Python 3, a C++20 compiler and standard Bash tools. `JOBS=2 bash replay.sh` limits concurrency (default 3). This makes a temporary workspace and needs no downloads. The final CSV reports the per-system counts in both directions. Both classes depend on the earlier exact [lattice and divisor reduction](../genus7-f25-86-surface-reduction/); replay the earlier notes separately for that mathematical input.
