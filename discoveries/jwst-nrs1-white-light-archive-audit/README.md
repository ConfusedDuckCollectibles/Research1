# One wavelength channel dominates nine archived JWST white-light curves

In nine public JWST/NIRSpec G395H bright-object visits across six stars, a single extracted channel near **3.018 µm** dominates the archive's NRS1 white-light time series. The channel has a data-quality value of zero in the extracted spectra we checked. Omitting it from the sum restores an ordinary positive flux scale in all checked segments. This is an audit of particular archive products, not a new measurement of an exoplanet atmosphere or a finding about published reductions.

## What we checked

The affected inputs are public MAST `WHTLT` and `X1DINTS` products, retrieved December 1, 2026. The spectral products inspected here use pipeline 3.0.0 and calibration context `jwst_1584.pmap`. The nine visits are four for K2-18 and one each for HAT-P-14, WASP-107, GJ 3090, TOI-270 and HAT-P-1. We checked all 16,205 rows of their white-light files, and time-matched 7,874 NRS1 extracted integrations across the first segment of each visit and the two remaining segments of K2-18 2372:5. This is a targeted sample, not an estimate of how common the problem is.

- Across the nine full files, 44.2–61.8% of NRS1 sums are negative. Simultaneous NRS2 sums have no negative values. Two K2-18 G235H visits also have no negative sums on either detector.
- In each of the eleven checked spectral segments, the channel with largest robust variability is also the channel with largest median reported uncertainty. Its observed median wavelength is 3.01802–3.01865 µm, depending on visit. Its 5th–95th percentile flux span is at least 43 million times the median spectral-channel span. Its correlation with the matching archive broadband time series exceeds 0.99999999997.
- Re-summing all finite extracted samples approximately reconstructs each archived broadband series. Removing just that one channel restores the stable scale without fitting any transit. See [the results](results.json) for the full before-and-after numbers and reconstruction residuals.

## Where the signal enters the archive products

We traced the commissioning visit HAT-P-14 (1118:5, first NRS1 science segment) through the **same 391 integration numbers** in `rateints`, `calints`, `crfints` and `x1dints`. The extracted integration IDs and mid-exposure barycentric timestamps agree with all four products’ timing tables. The large broadband contribution is explained by a single sample location in each integration: slit-cutout index `(x,y)=(231,17)`, detector index `(1007,981)`, zero-based in the science array convention. It is not the same as the wavelength-bin index in all visits.

- Before the stage-2 products, its 5th–95th percentile science interval is −0.800 to +0.652 DN/s. After stage 2, it is −0.03453 to +0.02610 MJy. The calibrated read-noise variance divided by upstream read-noise variance is about 0.00227 there, versus about 5.9×10⁻²² at the two neighboring column positions in the same row. This compares the ratios between stages, not the absolute variance in unlike units.
- Stage 2 assigns `UNRELIABLE_FLAT` to that location in all 391 integrations. Both the science values and the full DQ words are unchanged from `calints` to the archived `crfints` after outlier detection. The extracted channel’s DQ is zero in all these integrations. The extracted flux minus the single calibrated pixel, converted from MJy to Jy, has a 5th–95th percentile of about 0.0553–0.0562 Jy, while the pixel itself varies by tens of thousands of Jy. The calibrated value therefore accounts for effectively the whole pathological channel, even though the extraction's reported statistical error is very large.
- This traces the amplification to the interval between the archived first- and second-stage products and verifies that the amplified pixel reaches the channel and its unweighted sum. It does not determine which internal calibration-operation path or reference entry causes the amplification. We localized the exact detector pixel only for HAT-P-14, not for all targets.

## Prior evidence and limits

[STScI's June 2025 working-group notes](https://outerspace.stsci.edu/spaces/JTEWG/pages/326042351/2025-06-11%2BTSO%2BCT%2BWG%2BMeeting%2BNotes) already identify bad pixels producing negative NRS1 archive white-light curves. The added result here is a hash-pinned nine-visit case series for a later operational build, and a pixel-level attribution across the staged products for one visit. See also the [operational calibration build](https://jwst-docs.stsci.edu/jwst-science-calibration-pipeline/jwst-operations-pipeline-build-information), [known BOTS issues](https://jwst-docs.stsci.edu/known-issues/nirspec-known-issues/nirspec-bots-known-issues), [data-quality bit definitions](https://jwst-pipeline.readthedocs.io/en/latest/jwst/references_general/references_general.html), and [white-light summation algorithm](https://jwst-pipeline.readthedocs.io/en/latest/jwst/white_light/description.html). Target visit identifiers came from [STScI's observation inventory](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html) and the [MAST public API](https://mast.stsci.edu/api/v0/_services.html).

Use these checks as quality control before fitting the named archive products. Dropping one channel is a diagnostic in these data, not a universal wavelength mask or a replacement for a calibrated spectral extraction and uncertainty model. We have not shown that any published scientific inference used or was affected by these specific archive sums.

## Replay

Use Python 3.12, NumPy 2.3.5 and Astropy 8.0.3 (the versions used here; newer versions may also work).

```sh
python replay.py --mode white --download
python replay.py --mode spectra --download
python replay.py --mode all --download
```

The first command needs only small ECSV files. The second downloads about 1.4 GB of spectra; the last adds about 1.2 GB for the upstream cross-check. Files are fetched from MAST by the public product IDs in [the manifest](manifest.json); no telescope files are redistributed here. The replay fails on changed checksums, which can happen after reprocessing. The saved results are for the pinned snapshots. The repository analysis and code were produced with AI assistance and are not peer reviewed.
