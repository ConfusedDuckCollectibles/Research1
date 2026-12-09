# Excluding the 64-point genus-six sign cover in the 86-point problem

**Result.** In the maximal-elliptic Weil type for a hypothetical genus-seven curve with 86 points over F₂₅, a genus-six quadratic sign cover cannot have **64** rational points. Combining this with the earlier [67-point exclusion](../genus7-f25-genus6-sign-67-exclusion/) and [70-point exclusion](../genus7-f25-genus6-sign-70-exclusion/) leaves **52, 55, 58 or 61** for this branch. The [unrestricted genus-seven maximum](../genus7-f25-86-four-types/) remains **84–86**.

This closes the remaining zero-rational-simple-branch subcase of 64: [four, six and eight simple branch places](../genus7-f25-genus6-sign-64-branch-cap/) and [two simple branch places](../genus7-f25-genus6-sign-64-two-branch-exclusion/) were excluded separately. The original cubic still has one **rational total** branch place. Its two lifts to the quadratic sign cover are unramified in the sign cover and split over the base place.

## Census and arithmetic constraints

In the [maximal-elliptic cubic reduction](../genus7-f25-86-cubic-cover/), the base is $E:y^2=x^3+1$ with 36 rational places. For a quadratic sign cover with $N_1(D)=64$, the loss relative to 72 is eight. A simple rational branch loses one and an inert rational fibre loses two. With zero rational simple branch places, exactly four rational fibres are inert, so 32 split. The rational-fibre relation $N_1(D)=52+3u$ fixes four unramified 3-cycle places in the cubic.

We retain the previous normal form $D:w^2=f=A(x)+yB(x)$ with $\deg A\leq5$ and $\deg B\leq3$. Translating the degree-five line bundle to $5O$ on $E$ and normalizing $B$ under square scaling, cube-root rotations of $x$, and field conjugation leaves 5,601 $B$ representatives. For each, enumerate $A$ by six-point interpolation. A partial choice is discarded only when it exceeds the total loss or nonsquare budget; the final choice must give loss eight with four nonsquares. Infinity is included.

Different field presentations and reversed interpolation orders return the same multiset of **238,686** reduced sections under the $B$ restriction, or **104,239** full section orbits. These counts do not classify isomorphism classes of curves. The 261,818 real Weil candidates of the preceding arithmetic screen give 447,915 simultaneous admissible polynomial/branch rows over all rational branch counts. The degree-two screen retains 78,556 sections here. Exact point and simple-branch counts through degree three retain **25,892** section records, or **11,441** orbits. The degree-two filter and all retained orbit profiles are independently checked by direct Horner arithmetic.

## No cubic lift

Choose one of the 32 split rational base places as the possible total place of the cubic. On its two lifts, the cyclic cubic extension has opposite Kummer exponents; invert the Kummer class if needed so the selected exponent is +1. At each other split place choose one lift. Its cubic residue log must be nonzero precisely for an unramified 3-cycle, so this vector must have weight four.

The [previous reciprocity method](../genus7-f25-genus6-sign-67-exclusion/) tests necessary linear equations from $(g+w)/(g-w)$ when the section $g^2-f$ has ten distinct rational zeros. For each proposed total place, use only relations that are units there. Solve the equations in $\mathbb F_3$ and search all free assignments that could give a completed vector of weight four. Two schedules rule out every one of the **366,112** proposed total places. The fast evaluator reorganizes the finite-field comparisons but not the relations; the independent scalar evaluator replays a spaced sample in both schedules and the complete 125-relation schedule. This does not assume that the sampled equations generate the full relation space.

Run `bash replay.sh` with Python 3, curl, and a C++20 compiler with OpenMP. Default replay also runs the complete scalar schedule; `FULL_SCALAR=0` keeps the spaced scalar checks only. This is a computer-assisted exclusion of one branch and has not been externally peer reviewed.
