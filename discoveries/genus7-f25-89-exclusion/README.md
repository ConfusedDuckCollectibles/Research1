# No genus-seven curve over F₂₅ has 89 points

**New upper bound: 84 ≤ N₂₅(7) ≤ 88.** The [published table](https://manypoints.org/Details.aspx?g=7&q=25) lists 84–92, with an explicit 84-point curve by Everett Howe. The [preceding result in this repo](../square-field-defect-six/) lowered the upper bound to 89. This note rules out 89. It does **not** determine the maximum or construct a curve with 88 points.

The proof translates the 89-point question into a finite classification of possible Jacobians, then counts all sections in a small number of linear systems. It avoids having to classify singularities or test each curve for irreducibility: the point counts themselves rule out every candidate.

- [Proof and counting method](proof.md)
- Run `bash replay.sh` on a machine with Python 3, NumPy, a C++17 compiler, curl and sha256sum. It retrieves Schiemann's pinned catalogs directly from their maintainer, validates the integral lattice witnesses, and runs two implementations of the finite-field count.
- [C++ replay output](sections.out): no final candidates.

AI-assisted research, not externally peer reviewed. This is an upper-bound improvement, not an exact maximum.
