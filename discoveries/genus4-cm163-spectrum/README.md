# An exact genus-four obstruction over 260,941 prime fields

Let E have complex multiplication by the maximal order of discriminant −163. We computed exact Schottky coefficients for **all 11,438 principal polarizations on E⁴**. Exactly **139** are decomposable; none of the other **11,299** is a Jacobian in characteristic zero. In the corresponding finite-field problem, for primes p≤10¹² with m=floor(2√p) and 4p−m²=163, the Weil–Serre bound improves by two at **260,941 of 261,041** primes. The remaining 100 primes are listed explicitly with every geometric Jacobian candidate in the pure isogeny type. We do not conclude rational descent, or give exact curve maxima at those primes. Computer assisted; not externally peer reviewed.

The upper bound at the nonexceptional primes is **Nₚ(4) ≤ p+4m−1**; the standard Weil–Serre bound is p+4m+1. Under 10⁶ there are 541 eligible primes, of which 443 sharpen. The 100 candidates are already all present below 10⁹; this project **does not claim** that no additional exceptions exist beyond 10¹² or that every one of these 260,941 improvements is individually new.

## Modular form and integral CM periods

Use the elliptic curve [26569.a2](https://www.lmfdb.org/EllipticCurve/Q/26569/a/2), y²+y=x³−2174420x+1234136692. Its invariant differential η has c₄=104372160 and Δ=−163³. Its invariant j=−262537412640768000 is the CM value for w=(1+√−163)/2, whose ideal class number is one; the only reduced form is (1,1,41). These identities are checked in [verify.py](verify.py). Put O=Z[w] and K=Q(w). All endomorphisms are defined over K, since their action on invariant differentials is faithful and has eigenvalues in K.

We use the same level-one Schottky form S and algebraic normalization as in the [discriminant −43 proof](../genus4-f101-interval/exact176/):

    S(Z) = 16 sum(theta_even^16) − (sum(theta_even^8))^2
    s_H = S(Z) (c₄/E₄(w))^8 / det(B₁)^8,     Z = B₁⁻¹B₂.

Here B₁,B₂ are the exact symplectic period blocks before multiplying by the elliptic period. The identity c₄=(2π/Ω)⁴E₄(w) gives the Hodge normalization. The weight-eight section has integral Fourier expansion (by the difference of the two rank-16 even unimodular theta series, up to a power of two), and the integral q-expansion principle applies. The good polarized product and η give s_H integral away from 163. At 163 use u⁴=163 and set x=u²X, y+1/2=u³Y; the new coefficients are −13340 and 185801u²/4 and the new discriminant is −1. Because η=u⁻¹η′ for the good differential η′, the old coefficient is u³² times the integral coefficient in that good differential basis. The product polarization extends too. Therefore s_H=a+bw has **integer a and b**. A certified complex ball isolating both integer coordinates determines the exact value.

## Polarizations, signs and exceptions

[Schiemann's catalogue](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-163/) supplies the complete rank-four classification (mass 6150955/1152). The rank-two and rank-three counts and masses are independently reconciled with their catalogue automorphism orders. The possible decompositions are elliptic times one of 111 threefolds, or an unordered pair from the seven indecomposable surfaces, giving 111+28=139. Unique product decomposition and the fact that all decomposable fourfolds have S=0 identify all 139 exact zeros. Schottky's criterion then excludes every characteristic-zero indecomposable Jacobian in this product family.

The pairing and symplectic basis computations are exact integer arithmetic. The two complete scans choose different bases, and normalize with separately bounded elliptic q-series and elliptic theta formulas. Both use rigorous FLINT interval evaluations and agree at all 11,438 labels. An unsquared-theta replay agrees on the first 1,143 labels; direct Gaussian sums with a separate certified tail bound agree at 12 labels spread across the catalogue. The complete coefficient table is included as [deterministically compressed data](coefficients.tsv.gz).

At a good split prime, ordinary reduction preserves the maximal CM endomorphism ring. On E⁴ the same self-adjoint idempotents characterize decompositions before and after specialization. By [the finite-characteristic Schottky theorem](https://arxiv.org/abs/2004.08315), an indecomposable specialization is a geometric Jacobian iff the coefficient vanishes after reducing w at that place. This appendix tests primes satisfying the trace condition, not every good split prime of K.

To cover the full trillion-scale search, take the balanced product of the eligible primes and compute its remainders modulo all distinct norms a²+ab+41b² after removing common content (a unit at the tested primes). The gcd with each norm identifies exactly the candidate prime divisors, and both residue roots are then checked. This avoids having to factor all norms outside the tested range. An independent direct Python residue calculation verifies every sub-million field; an independent C++ deterministic primality scan verifies the full prime roster and reproduces the output table from the exceptions file.

Defect zero forces a pure ordinary trace −m elliptic fourth power: shift all four real Weil roots by m+1, and use the positive integral product and their sum of four. The maximal Frobenius order is O and its class number is one, so every candidate is covered. Defect one is excluded for every field in the cohort: a shift now has sum five, and the only positive, monic irreducible possibilities with trace one greater than degree up to degree four are X−2 and X²−3X+1. The other factors are X−1; in either case the [Howe–Lauter resultant-one obstruction](https://arxiv.org/abs/1202.6308) applies. The small exact trace enumeration is included.

## Replay

Python 3, NumPy, SymPy, and python-flint 0.9.0. Download the three author-published catalogues:

```sh
src=https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-163
curl -fLsS "$src/dim4.gz" | gzip -dc > catalogue.txt
curl -fLsS "$src/dim3.gz" | gzip -dc > dim3.txt
curl -fLsS "$src/dim2" -o dim2.txt
sha256sum -c inputs.sha256

# Use the included exact coefficient certificate:
gzip -dc coefficients.tsv.gz > part2.out
python spectrum.py --single-preview --limit 1000000000000
python verify.py
g++ -O3 -std=c++20 verify_bounds.cpp -o verify_bounds
./verify_bounds max-type-exceptions.txt > roster.csv
cmp roster.csv bounds.csv

# Or regenerate both complete interval certificates:
OPENBLAS_NUM_THREADS=1 python fast.py 2 --workers 8 > part2.out
OPENBLAS_NUM_THREADS=1 python fast.py 3 --workers 8 > part3.out
python spectrum.py --limit 1000000000000
```

The generated complete CSV's SHA-256 is `4ded0e86bb4a9590b7195162d9313e6f21cc5078bf038ddd2532eb596e65d614`. The 100 [exception rows](max-type-exceptions.txt), each showing labels and residue roots as label@root, are included; an exception means the geometric Schottky obstruction does not apply, **not** a curve was found attaining the bound.

For the auxiliary direct-theta check, run `OPENBLAS_NUM_THREADS=1 python manual.py 2 4 1 35 180 410 1350 2500 4999 6500 8120 9000 11111 11438`. Compare the first three columns against the same labels in the space-separated coefficient table. The output includes different basis choices and convergence parameters after those columns.
