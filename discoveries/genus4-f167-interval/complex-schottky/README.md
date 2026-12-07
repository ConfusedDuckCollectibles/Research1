# The 26 remaining F167 candidates are non-Jacobians over C

The [polarization catalogue](../polarization-catalogue/) leaves 26 possible principally polarized fourfolds for a curve with 266 points over F167. **None of the corresponding complex CM lifts is a Jacobian.** This does **not** rule out a Jacobian after reduction modulo 167; vanishing only after reduction is now the remaining possibility. No complex absolute-value bound transfers to a finite field. The exact F167 maximum is still 265 or 266.

## Complex certificate

For each of the 26 binary Hermitian lattices and each of the two CM sign choices up to complex conjugation, use the trace alternating pairing with inverse-different generator. The program produces a unimodular symplectic basis exactly over Q, uses both archimedean embeddings of K to form a four-dimensional period matrix, then bounds the Schottky expression with Arb complex balls.

With theta constants `θ_m` indexed by the 136 even characteristics in genus four, the classical Schottky form is proportional to

    J = 16 Σ θ_m^16 − (Σ θ_m^8)^2.

An indecomposable Jacobian has J=0. We evaluate the weight-zero ratio `J/(Σ θ_m^8)^2`; the denominator is nonzero in all 52 cases by the same calculation. This ratio is convenient for comparing different symplectic bases, not a declaration that its denominator stays nonzero modulo 167.

The first evaluator uses second-order theta sums and the duplication identities. The second evaluates the level-one theta constants directly by restricting integer vectors to parity classes and attaching the characteristic phases. They use two disjoint searches for exact symplectic bases. The finite-sum error follows from a rational certified lower bound λ for the least eigenvalue of the imaginary part. For a Gaussian exponent no smaller than `a|n|²` (`a=πλ/2` for the second-order grouping or `πλ/4` for direct parity), a tail beyond the cube `[-L,L]^4` is bounded by

    8 exp(−a(L+1)^2)/(1−exp(−a(2L+3))) × (1+2 exp(−a)/(1−exp(−3a)))^3.

Each computed complex box includes rounding and this tail. Every pair of method intervals overlaps and their absolute values are bounded below by 0.0000076.

## What would close the finite-field case

What matters is the Hodge-normalized Schottky section in characteristic 167, evaluated on the actual algebraic lift or by a finite-field theta-isogeny calculation. One path is to use the catalogue's prime-to-167 isogenies from simple genus-two products to transport Hodge differentials. The two source genus-two determinants can be normalized using their nonvanishing weight-ten cusp forms at good reduction. That gives a scale which is a 167-adic unit, but computing the exact algebraic Schottky values and reducing them remains to be done. A complex numerical ratio, even a certified one, does not complete this step.

## Replay

From this directory with Python, python-flint 0.9.0, NumPy and SymPy:

```sh
export OPENBLAS_NUM_THREADS=1
PYTHONPATH=../polarization-catalogue python certify_complex.py ../polarization-catalogue/survivors.json > addition.log
PYTHONPATH=../polarization-catalogue python certify_complex_direct.py ../polarization-catalogue/survivors.json > direct.log
python compare_complex.py addition.log direct.log
```

This is computer-assisted and has not been externally peer reviewed.
