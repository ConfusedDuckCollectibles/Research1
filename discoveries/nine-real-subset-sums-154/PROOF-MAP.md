# Proof map for the candidate lower bound of 154

This stage assumes the [verified lower bound of 153](../nine-real-subset-sums-153/),
the [published integer optimum and upper example of 161](https://doi.org/10.1090/S0025-5718-02-01460-6),
and the [real optimum through eight weights](https://arxiv.org/abs/2611.17360).
The main rank-profile reduction is described in the proof of 153. Assume
153 <= M < 154. At the original 16 Harper cuts the full-range gap lemmas
give q <= 152 for the largest-weight window, so the slack ranges from zero
to four. If the lower endpoint already includes the largest coordinate and
slack is four, the upper endpoint cannot be in the lower prefix's neighborhood.
This is the same no-last-bit-entry argument as for 153 with the cap increased
by one.

Three implementation changes are important:

1. [Extra Harper cuts](MORE-CUTS.md) give rank-span limits through 31 more
   prefixes. The checker propagates those bounds over all cube arcs at once
   using one precomputed upper and lower transfer table per coordinate. It
   bounds profiles from the original 16 cuts; it does not assume additional
   masks are exactly identified.
2. A native exact binary-mask routine builds pair compatibility. An already
   nested sequence remains nested after merging with another exactly when
   adjacent cross-sequence pairs satisfy the subset relation. Equal sizes imply
   equality of masks. The merge covers every pair of states; Python checks
   a deterministic sampling of pair decisions against the original predicate.
   State ordering and raw compatibility are not accepted from discovery files.
3. For two individually admissible row systems A and B, a reflected pair
   contradiction exists in their pointwise maximum precisely when at least
   one cross combination violates the threshold. The two orientations are
   obtained by scanning reflected indices. The compressed scan checks only
   columns whose maximum across eligible other states could exceed the
   threshold, and checks a deterministic sampling of pivots against the
   original dense max calculation.

Any complete proof must pass solver-free replay over all 201 root states.
All closure proofs use exactly checked nonnegative rational multipliers.
The native code does integer mask comparisons only. The independent checker
uses Python and NumPy for integer rank logic, and either fractions or integer
common denominators for certificate arithmetic. The public entry point rechecks every shard by default. The optional
`--resume` switch trusts matching success logs from your previous local run.

For a final complete archive, build the helper with 'c++ -O3 -std=c++17
compatible.cc -o compatible', place all 201 transcript files in 'transcripts/',
and run 'OPENBLAS_NUM_THREADS=1 python replay.py --integer'. The checker explicitly refuses optimized Python, which disables the
assertions that enforce its exact arithmetic checks.

Optional exact speedup: compile 'c++ -O3 -std=c++17 -shared -fPIC
rank154_native.cc -o rank154_native.so', then add '--native-kernel'.
This accelerates two exact operations only: integer rank-bound propagation
and the maximum integer RHS per algebraic difference. It checks 110 selected
full dense-row tables against the Python path at startup; the pure Python
path remains available. The C++ and Python updates reach the same closure under monotone decreases of upper bounds and increases of lower
bounds, or detect the same impossible interval. No floating-point solver
is involved in either checker.
