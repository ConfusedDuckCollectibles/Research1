# The genus-four sign-cover branch is impossible in the 86-point problem

**Result.** The maximal-elliptic candidate for a genus-seven curve with 86 points over F₂₅ cannot have a genus-four quadratic sign cover. This removes the entire degree-three total-ramification branch of the maximal-elliptic candidate. It does **not** exclude its sign genera five through seven or the separate ordinary candidate, and the bound for the maximum stays **84–86**.

The [previous sign-cover census](../genus7-f25-genus4-sign-cover-census/) gives a complete list of 37,278 normalized sections for this branch under the necessary arithmetic tests. A sign cover describes the parity of the permutation of three sheets but does not give the cubic itself. Here, we use Weil reciprocity to rule out every proposed lift, without computing a Jacobian group or constructing the cubic explicitly.

| F₂₅ points on sign cover | Normalized sections | Split degree-three places tested across sections | Rational triples with orientations tested across sections | Surviving options |
|---:|---:|---:|---:|---:|
| 50 | 29,556 | 77,585,184 | 0 | 0 |
| 53 | 6,912 | 18,155,916 | 0 | 0 |
| 56 | 792 | 2,072,034 | 9,999,288 | 0 |
| 59 | 18 | 47,034 | 263,088 | 0 |

These are normalized-section and branch-option counts, not counts up to isomorphism.

## Reduction to a sparse residue pattern

Write E for the elliptic base (36 rational points), C for the cubic (hypothetically 86 rational points), D for the quadratic sign cover, and X for the S₃ Galois closure. The [earlier reduction](../genus7-f25-86-cubic-cover/) shows that the three units of total ramification here must be three rational base places or one place of degree three, and that each of them splits in D. For rational base places, let u be the number with unramified cubic Frobenius a 3-cycle and r the number of total branch places. An unramified identity, transposition, and 3-cycle contribute respectively (3,2), (1,0), and (0,2) points to (C,D); simple and total inertia contribute (2,1) and (1,2). Subtracting and summing gives

    N₁(D) − 86 + 36 = 3u + 2r.

In particular the rational branch pattern needs u=0 at N₁(D)=56 and u=1 at 59. For the degree-three branch pattern, u=0,1,2,3 at N₁(D)=50,53,56,59, respectively.

Since F₂₅ contains the cube roots of unity, write the cyclic extension X/D as adjoining a cube root of a rational function A on D. Its Kummer class is anti-invariant under the sign involution σ. To see this, let z³=A and let τ(z)=ζz. A lift of σ conjugates τ to its inverse, so σ(z) lies in the inverse eigenspace and σ(A)A is a cube in the function field of D. At a chosen point over each rational split base place that is not a total branch place, write f_P for the cubic residue log of the unit of A. It is zero precisely when that Frobenius is trivial, and it is the negative of the log at the other point of the pair. The vector of these logs therefore has exactly u nonzero coordinates. At each designated total branch place, the valuation e_P of A modulo 3 is 1 or 2 at one lift and its negative at the other. Reversing all e_P and f_P is the same extension with inverse generator, so three rational places have four orientations and a single cubic place needs only one.

## Reciprocity relations

In each atlas entry, write D using a square root w of a section of L², where deg L=3. For each section g of L, consider the rational function on D

    H = (g+w)/(g−w).

Its conjugate is H⁻¹. Retain g only if the degree-six section g²−w² has six distinct rational zeros on E. All its zeros are then simple, including possible zeros at the supports of L, since the zero divisor has degree exactly six. The divisor of H is supported over those rational zeros; at a split pair its coefficients are +1 for a numerator zero or −1 for a denominator zero, with the opposite coefficient in the conjugate lift. At a ramified point of D/E the two orders are equal. Ratios and zeros at supports of L are evaluated in the local frame of L; the matching frames at infinity and P are the ones used in the atlas.

Use the [tame-symbol form of Weil reciprocity](https://www.math.wustl.edu/~matkerr/Reciprocity.pdf) for the pair (A,H), taking residue norms to the base field before taking the cubic log. For rows on which H is a unit at each designated total branch place, this gives

    Σ v_P(H) f_P = Σ e_Q log₃(N κ(Q)/F₂₅ (H(Q)))       in F₃.

The sum on the left takes one lift of each unramified rational split base place, and the sum on the right one lift of each selected total place. The two terms from the two lifts of each pair are equal, so a common factor of 2 cancels. At unramified lifts divisible valuations of A have no effect modulo cubes, and the tame-symbol sign is a cube. At a degree-three place the cubic log after norm is equivalently read off from raising in F₁₅₆₂₅ to the power 5208. We may discard rows involving rational total places where H has a zero or pole; this weakens the test but does not invalidate exclusion.

The degree-three test walks all 5,280 degree-three places of E by Frobenius orbits, rejecting nonsplit or ramified fibers of D/E. A retained H has no zero or pole there. For N₁(D)=50 or 53, the packed checker compares successive right-hand-side logs to the syndromes of, respectively, the zero vector or all possible signed one-coordinate vectors; the signatures are exact base-4 encodings of ternary rows, not probabilistic hashes. At 56 or 59 the direct checker instead inverts a full-rank rational valuation matrix and tests the support size of the recovered vector. For the rational total pattern it checks u=0 directly at 56, and solves each disjoint-row system at 59, verifying full column rank in every case. Rows are used only as necessary conditions, so the test does not need an assumption that every solution of the linear system would lift.

## Reproduce

Run `bash replay.sh` (requires curl, Python 3 with SymPy, and a C++20 compiler). It fetches the prior atlas source at a pinned commit, regenerates all 37,278 rows, and checks the two branch patterns against the expected zero survivors. The optional `--double` uses a different set of reciprocity relations for the first two rows of the table and reverses the relation order and pivot selection for the last two. This is a computational exclusion based on the cited reductions; it has not been reviewed externally.
