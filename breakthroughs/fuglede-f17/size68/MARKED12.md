# Size 68: exact marked 12-plane row domains

This is a necessary marked-row gate on a hypothetical spectral pair, after STRUCTURE.md (plane cap 12 and its planar direction atlas) and BOOLEAN-K11.md. It makes no claim that these local charts lift to a compatible K10 projection or to a spectral pair.

Any actual 12-point section has exactly ten directions. Its eight missing directions constitute the whole exceptional pencil of the opposite Boolean K10 projection. STRUCTURE.md gives exactly three possible projective masks, 131391, 131543, 131943, where bit 17 means infinity and bit s means finite slope s. The independent replay treats exactly those three masks. For each fixed mask including vertical, represent the section by a graph over a 12-element x-domain; there are 6,188 possible domains in 25 affine orbits. Transforming both coordinates by a common nonzero scale (plus separate translations) preserves the slope mask and normalizes x to the minimum mask in its affine orbit and the first y to zero. The fixed-increasing-x recursion respects all allowed pair slopes and rejects the fifth point on any line. This gives 1, 4, 6 labelled normalized charts, respectively, matching the preceding MRV atlas. They are not claimed to be distinct modulo all automorphisms of the respective fixed direction masks.

For each chart and each missing finite slope s, the projection along s is the 12-element set of y−sx values. At infinity the projection is the x-domain. To encode its one-dimensional affine orbit, take the smallest bitmask among all affine images of that **12-element set**, then complement within the 17-bit mask. These numbers therefore encode five-element omitted sets but correspond to normalization of the 12-element domains (do not instead minimize the complement).

| Missing mask | Types of marked row domains per chart |
|---|---|
| 131391 | All eight marks are 116740. |
| 131543 | Four are 115720 and four are 122944. |
| 131943 | Four each of one of three type pairs: {122944,126976}, {115456,123136}, {116744,123008}. |

The full labelled table and original exact charts are in the transcript. Every chart is a positive planar control: it has 12 points, no five collinear, and all ten allowed directions realized. The code directly checks directions and each projected domain. This is a finite chart replay, not a spectral existence test.

## Using the mark as a reciprocal gate

Let \(P\subset E\) be an actual 12-point section normal to \(\alpha\) in a putative spectral pair; let \(\bar A\) be the injective projection along \(\alpha\). Identify the tangent pair-direction line of \(P\) with the line of profile normals of \(\bar A\); in usual dual coordinates one rotates the finite normal \((-s,1)\) to the direction \((1,s)\) to match labels. All exceptional normals \(\beta\) of \(\bar A\) in this pencil are missing pair directions of \(P\).

If a \(\beta\)-row of \(\bar A\) has size 12, its inverse image is an actual 12-point section \(R\subset A\) normal to \(\beta\), because \(\beta\) annihilates the projection axis \(\alpha\) and the projection is injective. The quotient of the tangent plane of R along \(\alpha\) is an affine line, and its 12-element image is exactly that row. Thus the known row mask of \(\bar A\) must lie among these eight types. It also identifies the possible reciprocal missing-mask orbit of the original \(R\): 116740 forces 131391; 115720 forces 131543; 122944 allows 131543 or 131943; the other five types force 131943.

Since \(\beta\) is nonuniform in \(A\), projection of E along \(\beta\) is also injective. Its K10 projection has a rich row given by the image of \(P\) (because \(\alpha\) annihilates \(\beta\)). In coordinates of the original \(P\), this row domain is exactly the chart's marked 12-domain for direction \(\beta\), not an arbitrary one of the eight. Suppose a computation has an actual list of Boolean K10 candidate arrays. One may reject candidates violating the first row-domain requirement and correlate a surviving marked row on one side with the required labelled 12-domain on the other; the only gauges needed on a row are affine bijections of that line. This implication requires a second rich section on the opposite side. It does not itself force any exceptional profile to peak at 12, nor rule out a K10 projection under smaller cap.

Replay: strip the fences from MARKED12-INDEPENDENT.js, run Node, and compare with MARKED12-INDEPENDENT-EXPECTED.json. All files are private.
