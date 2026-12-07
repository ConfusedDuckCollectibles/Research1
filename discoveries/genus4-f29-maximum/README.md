# 67 is the maximum over F₂₉

A curve with 67 points was already known. This computer-assisted result rules out 68, the only higher count allowed by the published bound.

- [Proof and scope](THEOREM.md)
- Reproduce: `bash verify.sh` with a C++17 compiler, Python 3, NumPy, and SymPy.
- Independent checks: distinct implementations agree on the elliptic and genus-two cover scans. A separate rational-polynomial checker verifies all 64 Hermitian certificates.
- Status: reproducible preprint; not externally peer reviewed. The known 67-point witness is credited to Everett Howe.

## Replay correction

The C++ sextic scanner now retains the square class of a removed common linear factor when evaluating at a different zero. This lowers two intermediate point counts from 66 to 64. The independently implemented verifier already included that factor. The candidate counts, largest count (66), exclusion of 68, and theorem are unchanged.
