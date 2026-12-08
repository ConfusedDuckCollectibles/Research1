# How the checks fit together

1. The supplied source archive and all ten upstream Python modules have
   pinned bytes. Preamble checks rerun the exact large-mass comparison,
   capped-stage tail and the original small-quotient comparison.
2. A separate trial-division implementation recovers the integer
   comparison for every length below 9880. It does not import the
   original checker.
3. The 100 height groups were rechecked from clean numerical starts,
   in bounded batches. One hard group, indexed 55, uses the selected
   four-quarter route; fresh serial and quarter-parallel replays
   agreed on its exact charge. The other selected group comparisons
   agreed with the original rational bounds.
4. The complete selected chain is also checked independently for exact
   endpoint coverage, receiver support, and strict charge-versus-reserve
   arithmetic. This last audit is not a replacement for replaying
   the analytic-budget witnesses.

The replay is exact in its accepted comparisons, but it is not a
proof-assistant formalization or external peer review.
