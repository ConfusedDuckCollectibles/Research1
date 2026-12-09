# A 64-point genus-six sign cover can have at most two rational branch points

In the maximal-elliptic cubic-cover case for a hypothetical 86-point genus-seven curve over F₂₅, suppose the quadratic sign cover has genus six and 64 rational points. We exclude **four, six, or eight rational branch places on the sign cover**. Only zero or two remain for this point count. This does not exclude the 64-point case as a whole or change the [unrestricted range of 84–86](../genus7-f25-86-four-types/).

The setup is the [maximal-elliptic cubic reduction](../genus7-f25-86-cubic-cover/) and the earlier [67-point exclusion](../genus7-f25-genus6-sign-67-exclusion/). The base is $E:y^2=x^3+1$ with 36 rational places. The cubic's tame total branch has degree one and is split on the sign cover; its simple branch divisor, which is the sign cover’s branch divisor, has degree ten. For every rational base place the difference between two and the sign-cover fibre count is zero (split), one (branched), or two (inert). Thus $z+2i=8$ for $N_1(D)=64$, where $z$ is the number of rational simple branch places and $i$ counts rational inert sign fibres. This test takes $i\leq2$, equivalently $z\geq4$. The cubic has exactly four rational unramified 3-cycle fibres from $N_1(D)=52+3u$.

## 1. Census with two loss budgets

As in the previous genus-six test, normalize a degree-five line bundle by translation to $5O$ and express the section as $A(x)+yB(x)$ with degrees at most five and three. Nonzero $B$ may be normalized by square scaling and further reduced by $x\mapsto\zeta x$ for $\zeta^3=1$ and field conjugation. Every full section maps to one of the 5,600 nonzero representative $B$ choices or $B=0$; all $A$ are still allowed for each representative. The census does not count distinct curves.

Six values of $A$ at paired $x$ coordinates determine $A$ by interpolation. Enumerate their options, pruning only when cumulative loss exceeds eight or the cumulative number of nonsquares exceeds two. The second pass uses a different representation of F₂₅, reverse interpolation order, and an extra auxiliary bitmask. The squarefreeness checks are those in the [67-point census](../genus7-f25-genus6-sign-67-exclusion/). The two runs agree as multisets after normalization under base automorphisms, conjugation, and square scaling.

For $z\geq6$, only four smooth sections occur in the first $B$-quotiented census. Their two exact $(N_2,N_3)$ profiles are $(602,15604)$ and $(594,15724)$. Both already fail the coefficient congruence below. For $z=4$, there are 6,052 smooth sections before applying that congruence and the point-count filters.

## 2. Check the sign polynomial

Write the shifted real sign polynomial as $xG(x)$. The five roots of $G$ are in [0,20] and their sum is 22. The Artin Euler-factor relation gives

    G(x) ≡ x²(x³−10x²+29x−25) (mod 3).

The exact point counts over F₂₅, F₆₂₅, and F₁₅₆₂₅ determine the first three non-leading coefficients of $G$, using the Newton identities on $P_D(t)=t^6(xG(x))|_{x=t^{-1}+25t+10}$. The two $z\geq6$ profiles give second coefficients 160 and 156 respectively, rather than 2 modulo 3 as required. Given all admissible leading coefficients observed in the census, enumerate the remaining two using elementary symmetric bounds, Rolle's theorem, and signed integer Sturm remainders. Impose the simple-branch Prym parity condition and simultaneous $S_3$ Frobenius-orbit counts through degree eight. Keep only sections that match all three point counts and the three low-degree branch counts. Direct Horner evaluation independently checks the retained orbit representatives. As a separate completeness check, starting from all 261,818 admissible real-rooted coefficient vectors without using the observed prefixes retains exactly the same 632 section records.

## 3. Test the cubic lifts

There must be a single total branch place, among the split sign fibres, with opposite Kummer exponents on its two lifts. At all other split places use one of the two lifts and require exactly four nonzero cubic residue logs. As in the prior genus-six exclusion, apply Weil reciprocity with $(g+w)/(g-w)$ on $w^2=f$ when $g^2-f$ has ten distinct rational zeros. Skip a relation if the function is not a unit at the proposed total place. There is no need to assume these are all the necessary relations: the two sampled schedules already exclude the required weight for every proposed place of each retained section.

Run `bash replay.sh` with a C++20 compiler, OpenMP, Python 3 and curl. See [results.txt](results.txt) for counts. This computer-assisted branch exclusion has not been externally peer reviewed.
