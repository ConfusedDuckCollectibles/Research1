# The 64-point genus-six sign-cover branch has no rational branch places

In the maximal-elliptic cubic case for a hypothetical 86-point genus-seven curve over F₂₅, a genus-six sign cover with 64 rational points **cannot have exactly two rational simple branch places**. Combined with the [preceding exact exclusion](../genus7-f25-genus6-sign-64-branch-cap/) for four or more, it must have **zero**. The zero-branch-place subcase is not excluded, so the unrestricted maximum remains **84–86** under the [earlier reduction](../genus7-f25-86-four-types/).

## What is tested

The base is $E:y^2=x^3+1$ with 36 rational points. The quadratic section $f=A(x)+yB(x)$ is modeled in $H^0(10O)$ after translating the degree-five line bundle. Relative to two points per base fibre, a nonsquare loses two and a branch loses one. Thus two rational simple branches at $N_1(D)=64$ require exactly three nonsquare values. We enumerate $A$ by six-point interpolation, use the same $B$-orbit reduction and squarefreeness tests as before, and restrict the initial search by a loss budget of eight and a separate budget of three nonsquares. At the final check the latter must be exactly three.

The two field presentations and different interpolation orders agree on a multiset of **95,372** smooth section records under the reduction on $B$, corresponding to **42,583** section orbits. These are not distinct curve classes. We independently enumerate all **261,818** necessary real-rooted shifted Prym polynomials (root sum 22), then apply the sign-cover branch parity test and joint cubic/sign Frobenius orbit counts through degree eight. Matching through degree three leaves **10,544** section records or **4,617** orbits. Direct Horner evaluation rechecks those profiles.

## Why no such cubic can lift

The cubic has four unramified 3-cycle fibres over rational places and must be totally ramified over one rational place, split on the sign cover. The sign cover has 31 split rational base places. For each proposed total place, the cubic residue logs at the remaining split places must therefore have Hamming weight four. The [previous residue relation method](../genus7-f25-genus6-sign-67-exclusion/) produces necessary equations from split divisors of $(g+w)/(g-w)$, with $w^2=f$, and tests every free assignment of weight at most four. Two relation schedules independently eliminate all **143,127** proposed total places (4,617 sections × 31). It is not necessary to prove that the sampled equations exhaust possible relations.

Run `bash replay.sh` to build and rerun the pinned exact program with a C++20 compiler, OpenMP, Python 3, and curl. See [results.txt](results.txt). This is a computer-assisted exclusion of one branch, not an externally peer-reviewed general result.
