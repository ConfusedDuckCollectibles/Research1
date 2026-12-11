# An IceCube limits archive extends past its evaluated grid

The machine-readable companion to a [December 2026 neutrino study](https://arxiv.org/abs/2612.17079) contains reported exclusion ranges that extend beyond the largest coupling actually fitted. In the current IceCube, fitted-source results, this affects **296 of the 1,057 nonempty exclusion rows**. This is a reproducibility and data-use finding, not a new neutrino measurement.

## A direct example

At a mediator mass of 10⁻³⁰ eV in the le_lmu model, the [limits file](https://github.com/mbustama/nu-new-interactions-cosmic/blob/7d00118c6c37d6ee04110d80ead6fcf418683724/data/limits.json) reports log₁₀ coupling from **−32 to −2** as excluded and labels **−2** the highest coupling computed. The corresponding [raw likelihood grid](https://github.com/mbustama/nu-new-interactions-cosmic/blob/7d00118c6c37d6ee04110d80ead6fcf418683724/data/chi2/le_lmu__ultralight__icecube_mese_flavor_spectrum__fitted.json) has finite values only from **−32 to −28.5**; every entry above that is null. The reported upper endpoint is 26.5 decades beyond the last fitted value at that mass. This is not a 26.5-decade change in a physical coupling bound.

The [plotting reader](https://github.com/mbustama/nu-new-interactions-cosmic/blob/7d00118c6c37d6ee04110d80ead6fcf418683724/plotting/limits.py) deliberately holds the endpoint value outside the sampled grid. That reproduces the extension in this example. Carrying that display convention into an interval file without marking it as extrapolation makes it easy to mistake a drawn region for a computed fit. The original paper and companion also flag theory regions where they make no claim; that separate warning should still be applied.

| Inputs | Source flavor | Mass/model rows | Upper metadata exceeds finite grid | Exclusion extends beyond finite grid |
|---|---|---:|---:|---:|
| Current IceCube | Fitted | 1,624 | 526 | 296 |
| Current IceCube | Fixed pion decay | 1,624 | 526 | 296 |
| Eight-telescope forecast | Fitted | 1,624 | 526 | 306 |
| Eight-telescope forecast | Fixed pion decay | 1,624 | 526 | 306 |

These are counts of archive rows, not independent observations. The check joins every row to its source grid at the same mass, accounts for the archive's six-significant-digit rounding, and checks which entries contain finite likelihood values. A second implementation reproduced the table.

## Safe use and replay

Intersect the reported intervals with the contiguous finite-grid support and the authors' stated model domain before treating them as grid-supported. Label points outside that intersection **not evaluated by this release**, not allowed or excluded. This conservative edit can omit legitimate extrapolations or some one-sided limits that lie below the lowest scan point. It does not recompute the likelihoods, test the transport physics, or invalidate the paper's main comparison with earlier models.

With Python 3 and a copy of the [pinned companion release](https://github.com/mbustama/nu-new-interactions-cosmic/tree/7d00118c6c37d6ee04110d80ead6fcf418683724):

```sh
python bound-audit.py /path/to/companion/data --write clipped.json
python crosscheck.py /path/to/companion/data
```

The output is an audit overlay, not an authoritative replacement archive. [Exact output](results.txt) is included; original data stay in the authors' repository under their CC BY 4.0 license. AI-assisted; not externally peer reviewed.
