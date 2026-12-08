# Four fibers over the Colle base always have a common spectrum

**Computer-assisted theorem for one fixed base tile, not externally peer reviewed.** The [dimension-eleven binary Fuglede construction initiated by Arthur Collé](https://mathematics.distributed.systems/problems/open-fuglede-spectral-tiling.html) uses a 16-point quadratic base tile B in an eight-dimensional space. Its eight fibers are tiling complements of B. Reducing the auxiliary space from three to two dimensions would give a 64-point tile in the outstanding dimension ten. We rule out **every** counterexample of that form over this B, not just the choices of four fibers in the published example.

## Statement

Let H = F₂⁸, W = F₂² and let B ⊂ H be the integer-encoded set in [data.hpp](data.hpp), from the cited construction. Choose any four sets C_w ⊂ H with C_w ⊕ B = H, where ⊕ means every element has exactly one such sum. Then

```text
A = ⋃_{w ∈ W} C_w × {w}
```

has a **linear** spectrum U × W* in H* × W*, where U is a four-dimensional subspace of H*. The statement allows repeated fibers and independent translations, and transfers to affine copies of the base. It does not assert anything about arbitrary tilings in F₂¹⁰ or about fibers over a different base.

## Why a common zero subspace proves the theorem

Let Z(C) be the set of nonzero frequencies at which the integer Walsh sum of C is zero. If U minus zero is contained in all four Z(C_w), then for u ≠ u' the characters on A with H*-parts u and u' are orthogonal fiber by fiber. For u = u', different W*-parts are orthogonal because every fiber has exactly 16 points. This gives 16 × 4 = 64 pairwise orthogonal characters for 64 points. The annihilator of U × W* is also a linear tiling complement of A: the square character matrix has mutually orthogonal columns, so two distinct observed points cannot have the same character evaluations. The 64 points of A consequently occupy distinct cosets of that annihilator.

The question is therefore whether any four masks from this specific base can fail to contain the same punctured four-space. It suffices to test inclusion-minimal masks: every discarded mask contains a retained one, and a witness for four smaller masks works for the four larger ones.

## Exhaustive coverage

1. **Complements.** Translate each complement to contain 0; translation leaves all Fourier zeros unchanged. Each possible point x of a complement covers the 16 positions B+x. Anchor B itself as one block. Recursively choose an uncovered position and branch over all still-disjoint blocks that cover it. This is exhaustive because a legal complement covers the chosen position with exactly one block. The C++ exact-cover search enumerates **12,096** anchored complements, yielding **1,788** distinct nonzero Walsh-zero masks. The independent Python replay chooses different pivots and uses a fast Walsh transform instead of direct sums. It agrees on the full inclusion-minimal catalogue: **606** masks.
2. **Four-spaces.** In a fixed basis of H*, every four-space appears once in reduced row echelon form. The programs enumerate all **200,787** four-spaces through pivot positions and free bits. A punctured row space gives a list of 15 candidate zeros. For each space we store the set of minimal masks containing all 15.
3. **Symmetries.** Write high and low bit blocks as (x,y), so B is y = f(x). We generate primal linear transformations from invertible maps D of x preserving the linear relations among the six vectors of the polar form p(a,b) = f(a+b)+f(a)+f(b). The induced invertible output map E obeys E p(a,b) = p(Da,Db). Thus f(Dx)+E f(x) is linear in x and provides the lower-left block of a transformation preserving B. The 16 additional shears add a function p(w,Dx); each maps B to a translate. Dual actions preserve the mask catalogue. The replay checks each corresponding primal action literally on the 16 points of B. The **3,072** actions give **32** first-mask orbits.
4. **Four-way intersection.** Fix three masks. For each candidate four-space common to those three, OR in the list of all masks containing that space. A fourth mask is covered exactly when it has a common witness with the first three. One run uses a stabilizer to reduce the second mask and checks **2,929,074,336** ordered quartet occurrences. The second, simpler replay does not reduce the second mask by symmetry. Once the first mask is normalized, it checks the remaining three distinct masks in sorted order: **1,175,190,720** quartet occurrences. There are no misses. Repeated masks cannot cause a miss, since any subset of at most three distinct masks can be enlarged to four distinct masks. The absolute counts differ because the two traversals identify different symmetries and repeated occurrences.

The symmetry argument in the simpler replay needs only coverage of the first mask by explicitly witnessed affine actions, not a claim that these are all automorphisms. Every candidate set and zero mask is over the two-element field; the coverage computation uses only exact integer and bit operations.

## Replay and scope

Run `bash run.sh` with Python 3.10 or later and a C++20 compiler with OpenMP. [Reference results](results.txt) summarize both paths. The only imported mathematical input in the source bundle is the 16 coordinates of the public base tile; no external implementation is bundled.

This closes one deceptively broad compression route to the dimension-ten problem. It does not rule out a different 16-point base, a different factor size, or a non-fibered configuration. For context, [Ferguson and Iosevich](https://arxiv.org/abs/2610.30712) prove the tile-to-spectral direction through dimension nine, while [Fan and Kadir](https://arxiv.org/abs/2609.00087) constructed counterexamples in higher dimensions. AI-assisted proof development and computation; no independent external review is claimed.
