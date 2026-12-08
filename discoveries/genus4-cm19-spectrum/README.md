# Which fields attain the genus-four Serre limits at discriminant −19?

For a prime power q, put m = floor(2 sqrt(q)). If m²−4q = −19:

- **No genus-four curve attains the upper Serre bound.** The maximum is at most q+4m−1, two points below the Serre bound.
- **Exactly one field attains the lower bound:** F₇₈₁₂₅. The explicit curve below has 75,890 points there.

This does not compute the exact maximum. For example, over F₇₈₁₂₅ the upper bound improves from 80,362 to **80,360**, but we do not claim a curve with 80,360 points.

The key is the last case, in characteristic five. Its polarized abelian variety is geometrically a Jacobian, but the sign needed for the upper bound does not descend to a curve. The opposite sign does. A model in characteristic five for the latter is the smooth projective normalization of

    y² = 2(x³+3x+2)
    z² = 2(x³−x²−1).

[Proof and scope](THEOREM.md) · [Exact value and reduction table](spectrum19.json)

## Check the computation

Use Python 3 with NumPy, SymPy, and python-flint 0.9.0. Retrieve Schiemann's catalogue from Everett Howe:

```sh
curl -fLsS https://ewhowe.com/misctext/disc-19dim4.txt -o catalogue.txt
printf '%s\n' '07141fbf76554b8f69b86d38c8ec8338245de371e1c36525e283863181d0fe89  catalogue.txt' | sha256sum -c
OPENBLAS_NUM_THREADS=1 python certify.py 1 4 > exact1.out
OPENBLAS_NUM_THREADS=1 python certify.py 2 4 > exact2.out
python spectrum19.py
python direct_cover_gate.py
python elliptic_witness.py
python opposite_twist.py
```

The exact Igusa values are independently recovered by two complex-ball computations using different symplectic bases and theta sums. The residue and prime-power sieve uses exact integer arithmetic. The non-descent check uses two separate elliptic-cover counts over F5 and F25. The catalogue is not redistributed.

This result was prepared with AI assistance and has not been externally peer reviewed.
