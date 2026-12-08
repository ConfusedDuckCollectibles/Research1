# Linear complements for 16-point binary tiles

Write (Aoplus B=G) if the addition map (A	imes B	o G) is bijective. A *linear tile* is a tile with a subspace as one tiling complement. The word *kernel* of a code (Csubseteqmathbb F_2^n) below means its translation kernel (M(C)={v:C+v=C}), not the null space of an arbitrarily chosen matrix describing (C).

## 1. Statements and relation to existing work

**Theorem 1.** If (|T|=16) and (Toplus A=mathbb F_2^d), then (T) admits a linear-subspace tiling complement.

In particular, among 16-point binary sets the properties of being spectral, tiling, and tiling with a subspace are equivalent. A subspace complement gives a spectrum by pulling back the characters of the quotient. The converse from spectral to tile is [Kadowaki, Corollary 7.1](https://arxiv.org/html/2610.24022).

**Theorem 2.** If (Toplus A=mathbb F_2^{10}), (|T|=16), and (T) has affine span of dimension ten, then (A) also has a linear-subspace tiling complement.

Theorem 1 uses the perfect-code quotient reduction of [Ferguson and Iosevich, Proposition 5.1](https://arxiv.org/html/2610.30712), whose stated conclusion assumes affine dimension at most nine and checks 374 perfect-code records. Here the syndrome certificate is checked for every class, removing that affine-dimension restriction. The catalogue and its completeness are due to [Östergård and Pottonen](https://arxiv.org/abs/0806.2513v3), and the relation between perfect codes and tilings is classical; see [Cohen, Litsyn, Vardy, and Zémor](https://doi.org/10.1137/S0895480195280137). The kernel-containment question was studied by [Heden](https://doi.org/10.1016/j.disc.2007.11.037), who gives a counterexample in a longer length. We claim the computational statement only at length 15 and take no position on the priority of an unpublished observation. Theorem 2 treats only the stated tiling-partner case; neither theorem settles the dimension-ten tile-to-spectral problem.

## 2. Reduction to a perfect code

Translate (T) to contain zero and write (V=operatorname{span}(T)). Since the (T)-summand of a point of (V) lies in (V), (Toplus(Acap V)=V). Let (H:mathbb F_2^{15}	o V) send the coordinate unit vectors to the fifteen nonzero points of (T); it maps the radius-one ball (S={0,e_1,dots,e_{15}}) bijectively onto (T). Put (C=H^{-1}(Acap V)). To decompose an arbitrary (xinmathbb F_2^{15}), write (H(x)=t+a) in the given tiling. There is a unique (sin S) with (H(s)=t), and (x-sin C). The same uniqueness proves (Soplus C=mathbb F_2^{15}). Thus (C) is a binary one-error-correcting perfect code. Its translation kernel (M) contains (ker H).

The following finite lemma is proved by the computations described in §4:

> For every length-15 perfect binary code (C), there is a linear map (q:mathbb F_2^{15}	omathbb F_2^4) annihilating (M(C)) and mapping (S) bijectively to (mathbb F_2^4).

Since (q) annihilates (ker H), it factors through (V) as (ar qcirc H). The restriction of (ar q) to (T) is bijective. Consequently (Topluskerar q=V). Extending (ar q) linearly to the full space gives a subgroup complement there too. Translating (T) back does not change the fact that the subgroup complements it. This proves Theorem 1.

## 3. The full-rank 16-point partner of a 64-point tile

In Theorem 2, (V=mathbb F_2^{10}), so (dimker H=5). The canonical quotient of a perfect code by its translation kernel has two factors (S/M) and (C/M). Indeed, equivalence modulo (M) preserves the (S)-summand of the decomposition, since (C) is (M)-periodic and the decompositions before quotienting are unique. Consequently (S/M) has sixteen distinct elements and the factors tile the quotient. Translating (C) first, as in the computations, only translates (C/M).

For all catalogue records with (dim Mge 5), an additional certificate gives a subspace (L) complementing (C/M) in (mathbb F_2^{15}/M). Identify (mathbb F_2^{10}) with (mathbb F_2^{15}/ker H). The original (A) is the full inverse image of (C/M) under the projection onto (mathbb F_2^{15}/M). Choose a linear lift of (L) that projects bijectively onto (L) (lift a basis), **not** the full inverse image of (L). This lift complements (A): the unique quotient decomposition fixes the lift summand and leaves a unique point in the inverse image of (C/M). This proves Theorem 2.

## 4. Exact finite verification

The input is the 5,983 representatives in `anc/perfect15` of arXiv:0806.2513v3, with the SHA-256 pinned in the replay script. Its hexadecimal word encoding has physical bit 3 unused; dropping that bit gives the fifteen binary coordinates. The direct kernel extraction verifies every radius-one tiling sum on each record. It then tests translation by each word of the translated code containing zero. A second extraction computes the Walsh spectrum of the indicator; a translation is a period exactly when its sign is (+1) throughout the Fourier support. The resulting kernels agree on all 5,983 records. Code translation leaves the kernel unchanged and coordinate permutations preserve (S), so one representative per published equivalence class suffices.

For each kernel (M), the certificate search finds a 4-space (Qsubseteq M^perp) in which the fifteen nonzero words have Hamming weight eight. The verifier checks (Q)'s size, closure, weights and annihilation of the whole kernel. It also extracts four independent rows and explicitly checks that all sixteen points of (S) have distinct four-bit syndromes. This last check gives the desired linear map (q) directly. The search cap cannot lead to a positive certificate; the verification requires one valid row for each input record exactly once.

For the second check, each of the 1,596 records of kernel dimension at least five is reduced to explicit coordinates in (mathbb F_2^{15}/M). The two quotient factors tile by direct testing. The search supplies a frequency subgroup of the correct size for each factor. The checker forms that subgroup's annihilator by direct enumeration and verifies the unique-tiling property using the exact XOR sum set and its cardinality. The source input is not redistributed.

These programs verify finite certificates independently of the searches; the mathematical reductions and prior-art comparison have not undergone external peer review.
