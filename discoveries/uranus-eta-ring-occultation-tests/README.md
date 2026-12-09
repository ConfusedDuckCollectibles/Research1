# Uranus’s η ring: a candidate wobble survives some tests, but not others

A [December 2026 preprint by Hahn, Hedman and French](https://arxiv.org/abs/2612.10011v1) identified a roughly **310-metre radial ripple** in Uranus’s η ring. If real and driven by the planet, this could be used to study Uranus’s interior. We independently fit the public table, tested predictions against later observations, and checked how often a search across all six rings can find a peak this strong by chance.

**Bottom line:** A model fit to Earth-based observations before 1995 predicted the ring’s measured position better than a constant baseline on all five later observing dates. But the significance of the peak depended strongly on how measurements from the same date were handled. This merits a targeted test with new data, not a detection claim.

## What we reproduced

The [version 1 ancillary table](https://arxiv.org/src/2612.10011v1/anc/datafile5.txt) has 65 η-ring rows on 25 dates, including 3 Voyager 2 rows. That agrees with the annotation in Figure 3 (65 rows); the abstract instead describes 61 ground-based and 3 Voyager observations. We analyzed every published η row, including the 62 ground-based rows, without assuming which row the abstract might have omitted. Multiple rows can share a date or an occultation. All 6 rings together have 432 rows.

Fitting a floating mean and sine/cosine at azimuthal wavenumber 17 gave the best η-mode speed near the paper’s reported speed, **1232.04163°/day**, and an amplitude of **0.310 km**. Evaluating at the speed annotated in Figure 3 (1232.04169°/day) gives 0.31150 km. The period search and the cross-check use independent least-squares and orthogonal-projection implementations.

## Historical prediction

Holding fixed the reported wavenumber/sign, we refit pattern speed, amplitude, offset and phase using only each training subset. The speed search was ±0.5°/day around the resonance at the ring center predicted by the paper’s gravity equations, rather than a tight window around the observed candidate. In the 1995 split, widening that search to ±1°/day made no difference.

| Train → test | Pattern picked in training | Test RMS vs constant |
| --- | ---: | ---: |
| Earth before 1990 → later Earth, 10 dates | 1231.96869°/day | 0.463 vs 0.343 km |
| Earth before 1995 → later Earth, 5 dates | 1232.04160°/day | 0.274 vs 0.351 km |
| Earth before 2025 → 2025 Earth, 1 date | 1232.04153°/day | 0.390 vs 0.418 km |
| All Earth → Voyager 2, 1 grouped date | 1232.04163°/day | 0.157 vs 0.286 km |

On the five dates after the 1995 cutoff, mean squared prediction error was 39% lower if every row counts equally, or 49% lower if every date counts equally. [The held-out table](chronology-results.txt) shows the errors for each date. The earlier 1990 cutoff instead selects an alias with worse predictive performance. These are **retrospective** tests of a wavenumber chosen using the full dataset; the cutoffs are sensitivity checks, not independently registered confirmations. The processed residuals themselves are inherited from the authors’ analysis and can share upstream fitted corrections.

## Search across all rings

At each tested speed we fit a constant plus sine and cosine and rank improvements using the usual normalized two-parameter fit statistic. We searched all 6 rings and all 50 nonzero signed wavenumbers from −25 to +25. For each simulated null draw, we multiplied centered residuals by a random sign shared by **all rows from a date**, including across rings, and repeated the entire search. This retains the relationships between measurements on a date in each draw and makes an unusually high maximum the benchmark. The exceedance rate is reported as (exceedances + 1)/(draws + 1).

| Analysis | Was η, m = −17 the strongest overall? | All-ring null exceedance rate at the η, m = −17 peak |
| --- | --- | ---: |
| ±0.5°/day; each row equally weighted | Yes | 2.8% (111/3999 raw) |
| ±1°/day; each row equally weighted | Yes | 4.4% (87/1999) |
| ±0.5°/day; finer speed grid (0.000125°/day) | Yes | 2.8% (55/1999) |
| ±0.5°/day; each date given equal total weight | Yes | 14.0% (279/1999) |
| Same date weights; normalize each ring by number of dates, not rows | Yes | 8.65% (172/1999) |
| ±0.5°/day; separate intercept on every date | No | 100% (3999/3999) |

The last check discards the mean residual on each date and fits only variations within dates. At the published candidate speed the within-date fit still explains about 31% of the remaining squared variation, but other trial speeds and wavenumbers did better; the best m = −17 peak was not unusual even within that one ring and mode (59% of null draws after the add-one correction). Demeaning within each date retains 60% of the global model’s predicted squared variation; it can remove genuine signal when a date provides little longitude coverage. Its weaker result does not prove the pattern is an instrumental artifact.

These are approximate calibrations under grouped sign symmetry and independent dates, not probabilities that the hypothesis is false. The shared-intercept variants center the residuals using an estimated mean before sign flips. The data’s geometry and parent ring-model errors may break these assumptions. The normalized statistic is a rank score in the weighted and correlated analyses: no theoretical F-distribution p-values are used. The trials account for our prescribed speed/wavenumber/ring scans, not every choice made in selecting this candidate or designing sensitivity analyses. We did not try to reconstruct the authors’ composite ranking rule.

**Next decisive test:** Fix a range of pattern speed and phase and a date-level analysis rule before collecting or opening new occultation measurements. Test predictions on multiple dates and enough distinct ring longitudes to separate a coherent ripple from date-level offsets. Even if the ripple holds up, identifying its physical origin is a separate question.

## Replay

Requires Python 3, NumPy and SciPy. Run `python replay.py` in this directory to download the public arXiv v1 data table, verify its SHA-256 and rerun the tests; pass `--data /path/to/datafile5.txt` to reuse a copy. `--fast` runs the chronology and one shorter Monte Carlo sanity check, not the main tail estimates. The full simulations take longer. The included [chronology results](chronology-results.txt) and [search results](search-results.txt) use seed 299762. The fit sequence, data source and exact window choices are explicit in the scripts. The original table is not mirrored in this repository.
