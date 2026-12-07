# Replay checkpoints

- Weil types: two at 161, both excluded by reduced resultant one; one at 162.
- Genus-four Hermitian matrix overcounts, determinants 1, 2, 4, 8: 55, 1,445, 13,571, 52,061.
- No unchecked graph in sectors 1–3. In sector 4 the short-vector screen leaves 5,376 graph settings before saturated isometries. The remaining two representatives have 384 and 192 graph settings, respectively. The 384 each force a genus-two quotient; the 192 are a single orbit because their stabilizer is just ±I in a group of order 384.
- Each of the three elliptic bases: zero 162-point hits in 16,020 shards for each chart. Counts are 11,293,603,380 functions for O(3O) and 11,292,177,600 for O(2O+Q).
- Each of the six genus-two bases: zero 162-point hits in 186 shards and 126,910,442 functions. The gated branch-degree-two counts in model order are 2, 7, 0, 10, 0, 8.
- Both Schottky programs: 8,192 nonzero evaluations out of 8,192.
- Optional numerical diagnostic: all 16 normalized theta constants agree with direct complex summation; this is a check of phases, not a substitute for the finite-field computation.

For an independent elliptic gate sample, compile `smoke-elliptic89.cpp` as `smoke-elliptic89`, then run `python elliptic89-sample.py`. This compares the direct point matrix with the accelerated gate at target 130, on six complete shards of 704,969 settings each. Expected hit counts in printed order: 3,862; 2,580; 3,900; 2,394; 3,711; 2,410.
