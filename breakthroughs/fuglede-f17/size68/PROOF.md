# No 68-point spectral set in \(\mathbb F_{17}^3\)

**Theorem.** No two 68-element subsets in the paired copies of \(\mathbb F_{17}^3\) form a spectral pair.

[Structure](STRUCTURE.md) limits both plane occupancies to twelve and all affine line occupancies to four. It leaves four exhaustive cases, after defining a member to be high if it has an actual plane of size ten or eleven in the no-12 branch.

| Case | Exact proof |
|---|---|
| An actual 12-plane on either side | [Ninth-moment energy and the rich-fibre determinant](ACTUAL12-NINTH-GRAM.md). Both possible caps of the opposite member are handled without misreading the marked quotient as a global cap. |
| Both caps ≤11 and both high | [K10 charts](NEITHER-RICH-K10-REDUCTION.md), [cycle exclusion](NEITHER-RICH-CYCLE-TOMOGRAPHY.md), then [11/11](NEITHER-RICH-BOTH11.md), [11/10](NEITHER-RICH-MIXED11-10.md), [10/10](NEITHER-RICH-BOTH10.md). |
| Both caps ≤11 and exactly one high | [High-mate ninth moments](NEITHER-RICH-ONE-HIGH.md), [Q15 continuation](NEITHER-RICH-ONE-HIGH-Q15-M9.md), [Gram saturation](NEITHER-RICH-ONE-HIGH-GRAM.md), and [the finite fibre-jet obstruction](NEITHER-RICH-ONE-HIGH-JET-CLOSURE.md). |
| Both globally cap≤9 | [Projective second energies and both-low closure](NEITHER-RICH-BOTH-LOW.md), using [the low-pencil moment theorem](NEITHER-RICH-MOMENTS.md) and the [weighted cap-nine K11 exclusion](WEIGHTED-K11-CAP9.md). |

These alternatives cover every putative pair. All finite checks referenced in the technical notes have reproducible sources and explicit coverage; start with the [module replay index](../REPRODUCE.md). This size cannot tile either because \(68\nmid17^3\). It is one input to the [full grid theorem](../PROOF.md).

The [complete size-68 audit](SIZE68-INDEPENDENT-AUDIT.md) gives the scope of the independent arithmetic, reciprocal, determinant and atlas checks and links the separate earlier high-branch audits.
