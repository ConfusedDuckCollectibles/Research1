# The largest genus-five point count over 𝔽₂₅ is 71

The [manYPoints table](https://manypoints.org/Details.aspx?g=5&q=25) lists a genus-five curve with 71 points and an upper bound of 72. It singles out one remaining candidate for a 72-point curve. We rule out that candidate and give a check of the other possible polynomials, obtaining **N₂₅(5) = 71**.

The key is that the one-dimensional part of the candidate Jacobian must fit into the other four dimensions through a shared finite subgroup. The finite-field Frobenius operator forces that subgroup to be smaller than the real Weil polynomial alone suggests. Consequently, the hypothetical curve would have to map at most two-to-one onto a curve with 32 points. It could then have at most 64 points, a contradiction.

- [Proof and references](proof.md)
- Arithmetic replay: run `python independent.py` (Python standard library) or `python check.py` (requires SymPy). The first uses discriminants and AM–GM; the second uses exact Sturm root counting. The programs check the polynomial enumeration, not the geometric argument.

The 71-point construction is prior work of Dose, Lido, Mercuri and Stirpe. The exclusion of 72 is an AI-assisted Research1 result and has not been externally peer reviewed.
