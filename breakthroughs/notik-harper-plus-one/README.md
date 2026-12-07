# Notik’s Harper-plus-one conjecture

**Result: the Harper bandwidth bound cannot be attained for any number
of weights n ≥ 6.** This settles Esther Notik’s stated conjecture for
unit-separated real subset sums.

Choose n positive numbers so that the sums of all their different
subsets are at least one apart. Make the largest chosen number as
small as possible. The hypercube bandwidth gives a lower bound H(n).
Notik asked whether that largest number must be at least H(n)+1.
The answer is **yes, for every n ≥ 6**.

The new part excludes equality for integers in every dimension
n ≥ 10. A fixed pattern of ten-bit suffixes transfers to all larger
cubes and forces two different subsets to have the same sum if
equality holds. This is an induction, not a finite scan over dimensions.
Malek’s threshold-rounding theorem gives the real statement, using
earlier results for dimensions 6–9. See [the full proof](PROOF.md).

This does not determine the exact minimum in every dimension, answer
whether the real and integer optima always agree, or settle the
original asymptotic Erdős distinct subset-sums problem.

## Verify

Python 3 with no third-party dependencies:

```sh
python check_certificate.py
python independent.py
```

The first replay checks the 16 boundary words and their **same-layer**
properties, the hypotheses needed to lift them by arbitrary prefixes.
The second uses a separate implementation that builds complete cube
neighborhoods explicitly and validates the certificate in its base
dimension and the first four lifts. It is a cross-check, not the reason
the proof holds for all dimensions: that step is proved in §5 of the
write-up. [The replay output](REPLAY.txt) is included.

Sources: [Notik, §7 item 4](https://arxiv.org/abs/2611.17360);
[Harper](https://doi.org/10.1016/S0021-9800(66)80059-5);
[Costa and Della Fiore](https://arxiv.org/abs/2609.27941);
[Malek’s uniform threshold rounding](https://github.com/Aafimalek/novel-discoveries/tree/785f76b1/nine-separated-subset-sums/verification/uniform-harper-threshold);
[Schubr’s proof of that reduction and nine-weight descent](https://doi.org/10.5281/zenodo.24803361).
This result supersedes the same repository’s [finite-dimensional
certificate](../../discoveries/harper-equality-through-120/).

Developed and checked with OpenAI AI assistance. No external peer review
or formal proof-assistant verification has occurred.
