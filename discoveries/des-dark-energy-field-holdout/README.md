# Can evolving dark energy beat a survey offset on unseen supernova fields?

**Result.** With DESI's DR2 galaxy-and-forest distance measurements and the recalibrated DES-Dovekie supernova data, a standard constant-dark-energy model given one adjustable brightness offset between DES and the outside nearby surveys predicted held-out DES sky regions about as well as a model with evolving dark energy and no offset. The constant model's total held-out score was slightly better (1.44 in chi-square units), but the winner changed by sky region. This is a late-time predictive comparison, **not** a finding that dark energy is constant or an explanation of the signal in combined CMB analyses.

## Predicting sky regions rather than re-fitting them

We hold out each of the four DES field families (C, E, S, X) in turn, keeping all 197 outside-survey supernovae and the 13 DESI DR2 BAO measurements in each training set. Composite field names in the released metadata fall within one family. The four tests cover all 1,623 DES objects once. We fit identical flat-background geometry and a free overall candle magnitude and BAO ruler scale in all variants:

- **Constant + step:** dark energy is constant, and outside surveys share one free magnitude offset relative to DES (defined by survey identity, not a redshift cut).
- **Evolving:** a two-parameter CPL dark-energy history, with no offset.
- **Evolving + step:** both mechanisms are allowed.

Lower is better. No held-out measurements are used to estimate the cosmology or step for that fold. We score with the conditional Gaussian likelihood using the released cross-covariance between training and test objects; the log determinant is identical across models in each test. A second calculation subtracts the training SN chi-square from the full SN chi-square at the same fitted parameters and gives the same scores.

| Held-out family | Objects | Constant + step | Evolving | Evolving + step |
|---|---:|---:|---:|---:|
| C | 580 | 472.245 | 475.675 | 476.911 |
| E | 283 | 306.536 | 305.029 | 307.109 |
| S | 240 | 221.758 | 222.414 | 222.000 |
| X | 520 | 427.397 | 426.260 | 427.402 |
| Total | 1,623 | 1,427.936 | 1,429.380 | 1,433.422 |

These totals are predictive scores, not an independent-sample test statistic. The training sets overlap, and the same instrument was used for all four held-out families. The released catalogue standardization and covariance were not retrained inside the folds. The analysis cannot tell whether the offset represents photometry, supernova populations, selection, or something else. It does not predict an independent low-redshift anchor. We did not include CMB, lensing, or an absolute-distance calibration.

## Which parts of the recalibration changed the apparent signal?

Match by survey and object ID: 1,718 objects occur in both releases (1,532 DES and 186 outside DES), all with identical tabulated redshifts in both frames. The new release's anonymized distance rows join uniquely to its metadata on survey, both redshifts, and distance modulus. Subset each **covariance** matrix, not the precision matrix; use the released covariance for the original sample plus its stated diagonal statistical variance, and invert the recalibrated release's statistical-plus-systematic precision before subsetting.

At a fixed object list, the best-fit advantage of evolving over constant dark energy without an offset fell from **12.19 to 7.37** in chi-square units. With a shared outside-survey offset allowed in both models, it fell from **2.09 to 1.15**. The best-fit constant-model offset in the recalibrated matched sample was **+0.0338 mag** (outside surveys look fainter), not a directly measured zero-point error.

For the no-offset comparison, replace nearby outside-survey distances, DES distances, and the covariance separately, then in every combination. The effects depend on the order: replacing DES distances alone changes the advantage by −0.60 with the old covariance and outside distances, but by −6.65 with the new covariance and old outside distances. Averaging marginal contributions over all six replacement orders yields:

| Replaced release component | Contribution to evolving-model advantage |
|---|---:|
| Outside-survey distances | −2.355 |
| DES distances | −3.400 |
| Covariance | +0.937 |
| Total change | −4.819 |

This is an accounting decomposition of the two published likelihood inputs, not a causal decomposition of instrument calibration. The high-redshift DES distance updates mattered at least as much as the outside-survey updates in this test. That finding is compatible with a relatively simple fitted step absorbing much of the final in-sample preference: which input changes the preference and which nuisance model mimics it are distinct questions.

## Replay and context

Run `bash run.sh` with Python, NumPy, pandas, SciPy, and curl. It fetches data only from pinned revisions and checks SHA-256 hashes. Matched results are independently reproduced with both analytic nuisance profiling plus Gauss-Legendre distance integration and explicit joint least squares plus cumulative Simpson integration. The field comparison was independently refitted with joint least squares; both implementations also check the conditional precision identity in every model and fold.

- [DES-Dovekie reanalysis and likelihood products](https://doi.org/10.1093/mnras/stag632), [original DES supernova release](https://arxiv.org/abs/2401.02929), [public DES metadata](https://github.com/des-science/DES-SN5YR/tree/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT).
- [DESI DR2 BAO measurements](https://arxiv.org/abs/2503.14738), [pinned measurement vector and covariance](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2).
- Prior work already studied [dropping nearby objects](https://doi.org/10.1093/mnras/stag1868), [fitting brightness offsets](https://doi.org/10.1093/mnras/stag615), and [an alternative preliminary anchor](https://arxiv.org/abs/2606.18374). This audit instead compares prediction on held-out DES fields and swaps matched release inputs.
