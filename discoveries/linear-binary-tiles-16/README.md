# Every 16-point binary tile has a linear complement

**Result.** Let (T) be a 16-point subset of a finite-dimensional vector space over (mathbb F_2). If translates of (T) partition the space, then one can choose the translation vectors to be a linear subspace.

In plain language: if a 16-point pattern can fill a binary grid exactly, it can fill it with a particularly regular set of shifts. This holds no matter how many dimensions the grid has. The result also makes the 16-point tiling and Fourier-orthogonality conditions equivalent, using the already established reverse implication.

This is a computer-assisted result on a fixed cardinality, **not** a solution to the full Fuglede conjecture. The proof depends on the complete published classification of length-15 perfect binary codes. See [the proof](PROOF.md) for the precise statements, the input, and the scope relative to prior work.

## Reproduce

Run from this folder with Bash, curl, GNU sha256sum, a C++17 compiler, and Python 3.10 or later:

```sh
bash reproduce.sh
```

To choose a different work directory, pass it as the first argument. The script downloads the original 62 MB data file from arXiv if absent, pins its SHA-256, and independently extracts all 5,983 translation kernels both by testing translations and by computing Walsh support. It generates a 4-bit syndrome certificate for each kernel and checks each result without using the certificate search. A second check verifies both quotient factors for the 1,596 codes with kernel dimension at least five, which supports the additional dimension-ten statement in the proof.

The third-party code catalogue is not bundled. `certificates.sha256` pins the generated output. All tests use integer arithmetic.

**Status:** Research1 discovery, December 8, 2026. AI-assisted research and verification; not independently peer reviewed. No claim of priority over unpublished work.
