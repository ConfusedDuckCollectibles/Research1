# 26 principally polarized candidates for a 266-point curve over F167

The last 266-point Weil type contains **74 principally polarized abelian-fourfold classes over F167**. The [automorphism restriction](../automorphisms/) excludes 48 of them, leaving **exactly 26 polarized candidates** for a Jacobian with 266 points. This is an exact candidate catalogue, not a claim that any candidate is a Jacobian. The genus-four maximum is still 265 or 266.

## Classification with two computations and a mass check

Use the reduction to positive unimodular binary Hermitian lattices over the quartic CM field in the [mass calculation](../polarization-mass/). A Frobenius-equivariant polarized isomorphism is precisely an isometry of its Hermitian lattice.

| Local determinant signs | Group order 2 | Order 4 | Order 8 | Order 20 | Total | Exact mass |
|---|---:|---:|---:|---:|---:|---:|
| ++ | 14 | 20 | 4 | 0 | 38 | 25/2 |
| −− | 12 | 20 | 0 | 4 | 36 | 56/5 |
| Both | 26 | 40 | 4 | 4 | 74 | 237/10 |

The primary Hecke calculation constructs a representative from each global genus and uses automorphism orbits in its neighbor enumeration. The second starts from explicitly constructed lattices and exhaustively considers neighbor lines rather than quotienting by automorphisms. Both use exact number-field arithmetic and isometry checks and report the same histogram in each genus. Each final list exhausts the independently calculated rational genus mass; a missing class would add positive reciprocal automorphism order. The prior PARI calculation independently verifies the number-field inputs to that mass. See [Kirschmer’s classification and mass framework](https://www.math.rwth-aachen.de/~Markus.Kirschmer/papers/herm.pdf).

The code publishes the two primary basis lists and the surviving 26 explicit lattice/Gram pairs. The parser independently checks that each survivor is stable under multiplication by the two order generators, that the Hermitian pairing is integral, and that the alternating trace pairing is unimodular for both choices of real-place signs. The certificate also gives a prime-to-167 isogeny from the square of an abelian surface, and a smaller gluing isogeny from the product of the two saturated orthogonal coordinate lines. On these coordinates the kernel types occur with multiplicities eight each for (5,5) and (5,5,5,5), nine for (5,5,25,25), and one for (25,25,25,25). These are exact exhibited kernels, not minima over all choices of two factors. These are starting points for a finite-field Schottky test, which is not part of this catalogue.

## Independent check of the simple surface

The four 217-point genus-two curves used as simple factors in the point-count analysis have distinct absolute Igusa triples modulo 167:

    (111, 10, 83)     (66, 48, 77)     (124, 76, 56)     (147, 85, 124)

The triples agree between normalized sextic transvectants and a separate symmetric root-difference calculation over F_(167^5). All four occur upon reducing Kohel’s [Echidna Igusa-LIX record](https://www.i2m.univ-amu.fr/perso/david.kohel/dbs/index.html) for the CM field of discriminant 35525. The two archived quartic orbits reduce with two and four roots over F167, respectively. This is a cross-check on the genus-two CM input, not a reconstruction of any genus-four curve or identification of the two extra triples with the target Frobenius type.

## Replay

The raw logs are included so replaying their exact arithmetic checks does not require Julia. Regenerating the logs uses Julia 1.11.7 and Hecke 0.41.4. The offline parser uses Python, SymPy and NumPy.

```sh
julia scan-fixed.jl 1 > scan-genus1.log
julia scan-fixed.jl 2 > scan-genus2.log
julia seed-scan.jl > seed.log
python check_counts.py
python catalogue.py scan-genus1.log scan-genus2.log --emit survivors.json
```

For the CM cross-check, fetch the public record and verify its checksum before reducing it:

```sh
curl -fLsS https://www.i2m.univ-amu.fr/perso/david.kohel/dbs/files/IgusaLIX.tgz -o IgusaLIX.tgz
tar xOf IgusaLIX.tgz dbs/IgusaLIX/00000005/igusa.000077.00001421.dbz | bzip2 -dc > Igusa35525.txt
printf '%s  Igusa35525.txt\n' 9b74031db75ef5390e402e895dcc491144e15e4ea355926f5b2cfe0fcfa928ca | sha256sum -c -
python igusa.py
python igusa_independent.py
```

The catalogue is computer-assisted and not externally peer reviewed.
