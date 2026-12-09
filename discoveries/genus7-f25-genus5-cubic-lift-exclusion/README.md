# The genus-five sign-cover branch is excluded over F₂₅

**Result.** There is no genus-five quadratic sign cover for the maximal-elliptic candidate in the 86-point problem for genus seven over F₂₅. The [previous reduction](../genus7-f25-genus5-sign-54-required/) showed that this sign cover would have exactly 54 rational points. The exact enumeration here rules out that last possibility. Together with the [genus-four exclusion](../genus7-f25-genus4-cubic-lift-exclusion/), this leaves only sign genera six and seven for the maximal-elliptic candidate. The separate ordinary candidate is not excluded. The overall bound remains **84–86**.

## Exhaustive result

| Degree-four line bundle | Normalized sections after the first two point-count checks | Representatives after symmetry reduction | Passing smoothness, the third count and low-degree branch counts | Oriented pairs of rational total branch places tested | Surviving possibilities |
|---|---:|---:|---:|---:|---:|
| 4O | 2,662,380 | 55,719 | 17,301 | 11,677,890 | 0 |
| 3O+P, P=(−1,0) | 2,630,252 | 164,750 | 51,485 | 34,751,294 | 0 |

These are section, representative and branch-option counts, not counts of pairwise nonisomorphic curves. An alternate check omits translations from the symmetry reduction and uses different reciprocity relations. It tests 274,676 sign-cover representatives at the lift stage, against 68,786 in the main run, and finds zero surviving lifts.

## Counting and symmetry

Take the maximal elliptic base E:y²=x³+1. The [previous setup](../genus7-f25-genus5-sign-54-required/) gives the two degree-four line-bundle classes up to base automorphisms, lists each eight-dimensional squared-section basis, and fixes **two rational total branch places** of the cubic. The sign cover has eight degrees of simple ramification. We keep only the 54-point case from the earlier arithmetic sieve; initially match N₁ and N₂ and the rational simple-branch count. Both twists are covered, since at most one can have 54 points. For N₂ the new code evaluates one member of each of the 270 degree-two Frobenius orbits on E, and counts a rational base point over F₆₂₅ as split unless the section vanishes there. Packed four-digit sums compute the same exact quadratic characters as direct field arithmetic.

To reduce the enumeration, take the least projectively normalized coefficient vector among a finite set of transformations. For the 4O case use translations by the four rational 2-torsion points, the six automorphisms fixing O, and the order-two coefficient Frobenius. For 3O+P use only the two O-fixing automorphisms preserving P, with the same translations and Frobenius. Base automorphisms preserve existence of the cubic lift, and the coefficient Frobenius preserves the question by transporting all equations over F₂₅.

For a 2-torsion translation Q, carry a squared section back to its original line-bundle space by applying f(T+Q) and multiplying by h(T)², where the divisor of h is the translated line-bundle divisor minus the original one. For 4O, take h=(x−x(Q))² when Q≠O. For 3O+P and Q=P, take h=x−x(P). For 3O+P and nonzero Q≠P, take h=(x−x(Q))y/(x−x(P)); here the zeros of y are the three nonzero 2-torsion places and the pole is 3O. The coefficient matrices are recovered from rational evaluations and checked at all available ordinary rational evaluation places. For each retained representative, count the distinct projectively normalized images and verify that the orbit-size sum equals the number of sign-cover sections before the symmetry check. After taking representatives, run the prior smoothness, degree-three extension count and branch checks.

## Why all lifts are ruled out

If N₁(D)=54 and both total branch places are rational, the fiber count N₁(D)=54+3u forces u=0: **every** other rational base place that splits in the sign cover has trivial cubic residue log. Use the [same tame-symbol reciprocity test](../genus7-f25-genus4-cubic-lift-exclusion/) as before. For w²=f and g in the degree-four line-bundle space, retain g when g²−f has eight distinct rational zeros. Then H=(g+w)/(g−w) has rationally supported divisor. At each possible pair of split rational places selected for total branch, a retained H that is a unit at both selected lifts must satisfy

    log₃ H(P₁) + ε log₃ H(P₂) = 0  in F₃,   ε ∈ {1,−1}.

There is no unramified term because u=0. The two choices cover orientations up to global inversion. Every pair and orientation violates at least one retained relation, so no cover with the required rational counts can lift. This uses only necessary conditions; completeness of the list of reciprocity relations is not assumed.

## Replay

Run `bash replay.sh` on x86-64 with a C++20 compiler, OpenMP, Python 3 with SymPy, and curl. The script fetches the earlier exact-arithmetic helpers at pinned commits. AVX-512 VBMI makes the first field scan practical. Set `OMP_NUM_THREADS` if needed. `bash replay.sh --double` also runs the larger no-translation check with the alternate relation sample, comparing against `alternate.csv`. This exclusion has not been reviewed externally.
