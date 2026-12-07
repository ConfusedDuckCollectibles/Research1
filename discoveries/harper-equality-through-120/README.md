# A single collision argument beyond the eleven-weight Harper bound

We exclude equality in the hypercube bandwidth lower bound for every
dimension **10 through 120** using one argument and two finite arithmetic
replays. In particular, the same proof that rules out 526 as the largest
of eleven weights also rules out the respective bandwidth endpoints for
12 through 120 weights. It does not prove the unrestricted conjecture or
determine the exact minimum in those dimensions. The original asymptotic
Erdős question is separate.

Write H(n) for the hypercube bandwidth. The result is that positive
integers with distinct subset sums need a largest weight at least H(n)+1
in this range. By [Malek's threshold rounding](https://github.com/Aafimalek/novel-discoveries/tree/785f76b1/nine-separated-subset-sums/verification/uniform-harper-threshold)
(also [Schubr, Theorem 1](https://doi.org/10.5281/zenodo.24803361)),
the same bound applies to reals whose subset sums are pairwise separated
by at least one. The integer proof does not depend on rounding.

Read [the common proof](PROOF.md). Both checks use Python's standard library:

```sh
python verify.py 10 120
python independent.py 10 120
```

The first computes the lexicographic shadow by recursion and propagates
section-count constraints. The second independently computes shadows by
skipping lexicographic blocks and verifies the decisive two counts by
their adjacent inequalities. The arithmetic has been checked for the
stated finite range. This is AI-assisted work and has not been externally
peer reviewed.
