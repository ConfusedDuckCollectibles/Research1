# Every 64-point binary tile in dimension ten is spectral

Start with 64 points in the 1,024-point binary cube. Suppose copies made by
adding binary vectors fill the cube without gaps or overlaps. Then the original
64 points admit 64 mutually orthogonal binary Fourier characters. This
computer-assisted result concerns one direction of the finite Fuglede problem,
for one cardinality. It does not settle the 32-point case or the general
conjecture.

[Proof and domain coverage](proof.md) · [Replay instructions](#replay)

## Replay

Use Linux with GNU g++ (C++20 and libstdc++), Python 3.10 or newer, curl and
sha256sum. In a Python environment install `pynauty==2.8.8.1` for the rank-nine
step. The code calls nauty to find symmetries and proposed equivalences, then
checks the coordinate permutations explicitly. The public code input
`perfect15` is fetched from the classification's arXiv ancillary files and
SHA-256 checked, not redistributed here.

```sh
bash graph8/replay.sh
bash rank9/replay.sh
```

These are complete enumerations, not randomized tests. Runtime depends on
hardware; allocate several minutes or longer. Both scripts generate scratch
files alongside their sources. Do not run with Python assertions disabled.
For rank ten, replay the two computations accompanying
[Theorem 2 of the 16-point note](https://github.com/ConfusedDuckCollectibles/Research1/tree/223c2c720c98fde3c9d2b92bd02cc445a205cfc2/discoveries/linear-binary-tiles-16).
For the rank-nine positive witnesses, a search cutoff is not treated as proof
that a spectrum does not exist. Any instance not closed by a verified witness
must go through the explicit equivalence and exact cover checks.

**Status:** Research1 computer-assisted proof, prepared with AI assistance.
The code and proof reductions are open for independent audit; the result has not
been externally peer reviewed. No priority claim is made.
