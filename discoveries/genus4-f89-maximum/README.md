# The genus-four maximum over F89 is 160

A curve with 160 rational points was known. The [published bounds](https://arxiv.org/abs/1108.5393) left open whether 161 or 162 was possible. This computer-assisted proof rules out both. It has not been externally peer reviewed.

- [Proof](THEOREM.md): the arithmetic classification and exhaustive cover checks.
- [The last candidate](SCHOTTKY89.md): exact Schottky–Igusa evaluation, with two finite-field implementations.
- [Expected counts and sample check](EXPECTED.md).
- [Replay](verify.sh): run `bash verify.sh` with Python 3, NumPy, SymPy, and a C++17 compiler for x86-64 with AVX2. The cover scans write atomic checkpoints and can resume. `bash verify.sh --core-only` checks the algebraic core without running the large cover scans. The optional complex diagnostic uses mpmath.

The 160-point witness is credited to the authors of the published lower bound. This does not settle the corresponding maximum over other fields.
