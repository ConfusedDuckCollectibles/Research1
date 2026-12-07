# Exactly 118 points: the genus-four maximum over F61

[Howe’s published bounds](https://arxiv.org/abs/1108.5393) left two possibilities: 118 or 119. A curve with 118 points was already known. This computer-assisted result rules out 119. It is not externally peer reviewed and does not settle the corresponding problem over other fields.

- [Mathematical argument](THEOREM.md): why only two cases remain, and which objects each exhaustive search checks.
- [Replay](verify.sh): repeat the checks locally with a C++17 compiler on x86-64 with AVX2, and Python 3 with NumPy and SymPy.
- [Expected results](EXPECTED.md): counts and cross-checks, including the 2012 witness.

Run `bash verify.sh` from this folder. Cubic scans checkpoint by base and coefficient shard, so interrupted runs can resume. No network access is required after installing dependencies. Generated files remain local.
