# The largest genus-six point count over 𝔽₂₅ is 80

The [manYPoints table](https://manypoints.org/Details.aspx?g=6&q=25) records a curve with 80 rational points and an upper bound of 82. We exclude both 81 and 82, so the exact maximum is **80**.

The main new step is ruling out the last candidate for 81 points. Its Jacobian would need to join two pieces along their entire 5-torsion subgroup on the elliptic side. The pieces disagree on how the finer, 5-power Frobenius and Verschiebung operators act there over 𝔽₂₅, so they cannot be joined in the required way.

- [Proof, with all candidates and references](proof.md)
- `python check.py` checks the arithmetic of the enumeration in two independent ways (Sturm and Hermite, using SymPy). It is not a formal check of the geometric arguments.

The 80-point construction is due to [Motoko Qiu Kawakita](https://manypoints.org/upload/kawakita.pdf), Table 2. The upper-bound proof is an AI-assisted Research1 result and has not been externally peer reviewed.
