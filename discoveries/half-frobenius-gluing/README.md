# A degree bound for gluing a maximal Frobenius factor

The genus-five and genus-six point-count proofs over 𝔽₂₅ led to a simpler argument that works over **every square finite field**, including at the characteristic prime. If a principally polarized abelian variety has a factor on which full-field Frobenius is the negative square root of the field size, the order of the subgroup joining it to the remaining factor divides the value of the remaining real Weil polynomial at that endpoint.

For curves over square fields, this rules out a point count exactly five below the Weil bound in every genus at least six. At six below the bound in genus at least seven, it leaves just one possible real Weil polynomial. For genus seven over 𝔽₂₅ this improves the [documented upper bound](https://manypoints.org/Details.aspx?g=7&q=25) from 92 to 90, and the same proof improves the [genus-seven upper bound over 𝔽₁₆](https://manypoints.org/Details.aspx?g=7&q=16) from 69 to 67. Neither maximum is determined here. A [follow-up proof](../square-field-defect-six/) rules out the remaining defect-six case and improves both bounds further.

- [Proof and scope](proof.md)
- `python check.py` reproduces the finite polynomial screen with exact Sturm and Hermite tests (requires SymPy). The geometric arguments are not formally verified.

This is an AI-assisted Research1 result and has not been externally peer reviewed.
