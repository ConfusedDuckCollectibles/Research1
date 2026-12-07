# Expected replay results

The 118-point witness has 116 affine points. Its genus is four.

- Real-Weil enumeration: 11 candidates, nine with an integral resultant-one exclusion.
- Genus-two bases: four odd (89,3593) models and one even (92,3516) model.
- Double covers: 28,153,210 normalized functions per base. Exact Taylor verification gives these counts, where the gate is an upper bound on the number of rational points and the last column is the number of 119-point covers.

| Base | Gate | Branch degree two | Maximum among gated branch-two covers | 119 |
|---|---:|---:|---:|---:|
| Odd 1 | 32,831 | 0 | – | 0 |
| Odd 2 | 32,762 | 2 | 116 | 0 |
| Odd 3 | 32,532 | 2 | 114 | 0 |
| Odd 4 | 32,784 | 2 | 116 | 0 |
| Even | 103,807 | 22 | 118 | 0 |

The direct C++ and independent Taylor implementations agree. `audit120.py` is a regression for a common-linear-factor local-unit error that otherwise counts a specific 118-point cover incorrectly.

The cubic check applies to elliptic bases (a,b)=(2,0),(3,24),(6,8). Each base has 42,233,350 split settings and 858,672,906 stable projective settings, with zero totals equal to 119 in either group. The second stable implementation reverses the projective basis order and counts in 61-bit planes instead of accumulating unsigned-byte root counts. Both use the same explicitly constructed geometric fiber matrices; this is computational cross-checking, not a separate proof of geometric coverage. The direct scalar split implementation agrees with the shifted-table implementation. A separate Python incidence count checks all 62 projective points in each of the 74 fibers on small exhaustive charts and samples of the larger ones.
