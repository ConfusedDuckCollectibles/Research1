# No defect-six curves in genus at least seven over square fields

A curve is six below the Weil bound when it has six fewer rational points than the Weil bound permits. Our previous half-field Frobenius argument left one possible isogeny class of Jacobians for this count. A calculation with the image of the curve on an abelian surface now rules out that final class, in every characteristic.

For genus seven this gives **63 ≤ N₁₆(7) ≤ 65** and **84 ≤ N₂₅(7) ≤ 89**. The published table bounds were [69 over the field of 16 elements](https://manypoints.org/Details.aspx?g=7&q=16) and [92 over the field of 25 elements](https://manypoints.org/Details.aspx?g=7&q=25). Neither maximum is settled. At 89 points over the field of 25 elements, only the real Weil polynomial `(t+9)^7` remains.

- [Proof and assumptions](proof.md)
- The predecessor's [exact coefficient replay](../half-frobenius-gluing/check.py) gives the defect-four through defect-seven candidates; the proof here supplies the missing geometric exclusions.

AI-assisted work; not externally peer reviewed. The image calculation uses the classical Matsusaka–Morikawa construction and the ordinary descent step uses Howe–Lauter. The contribution is their application with the half-field gluing bound to these point counts.
