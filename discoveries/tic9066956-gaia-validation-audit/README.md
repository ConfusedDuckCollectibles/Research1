# TIC 9066956: a repeatable transit, but not a 39-Jupiter-mass Gaia bound

[Velardo and Conzo’s preprint](https://arxiv.org/html/2612.10001v1) finds a 17-hour transit-like signal. We recover its coherence in the published timings and in an independent fit of the public sector-92 light curve. Two stronger statements need qualification: the specific Gaia radial-velocity mass bound does not follow from the catalog error, and the archived individual timings do not reproduce the preprint’s expanded timing fit.

## The Gaia catalog uses a different error model

The [ESA catalog record](https://gea.esac.esa.int/archive/) for Gaia DR4 source `2432763248476007296` explicitly reports **method 2**, 30 transits, and an external apparent RVS magnitude of **13.344896**. The raw cross-correlation error is 2.068170 km/s; applying Gaia’s calibration floor and factor of 1.3 reproduces the catalog’s 2.692560 km/s error.

The preprint reverses the [method-1 median-error formula](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html) to infer an 11.76 km/s epoch dispersion and a 16.6 km/s semi-amplitude ceiling. In method 2, the uncertainty comes instead from the shape of the combined cross-correlation peak. It does **not** measure the scatter of the transit velocities. The reported **39 Jupiter-mass** ceiling therefore does not follow from that calculation. Nor is an unset automated double-line flag an independent exclusion: [Gaia documents](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) that double-line detection is run only through external RVS magnitude 12. This does not rule out useful information in the spectra or in a new fit to the epoch velocities.

The astrometric limits also concern motion of the [center of light](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_overview.html), which can vanish for an equal-light, equal-mass pair. The longest tabulated orbit is 2.068 au (23 mas at the paper’s adopted distance), whereas the direct contrast curve starts at 118 mas (projected 10.6 au). These are different observables, not a continuous exclusion of all interior stellar companions.

## The nominal probabilities still pass the stated cutoffs

Re-summing the [archived scenario table](https://zenodo.org/records/24902148) gives **98.859%** for a planet on the target and **99.956%** for a planet on any host. Both numbers can be correct; they answer different questions. The target false-positive probability is **1.1405%**, of which **96.15%** is the model scenario where a planet transits an unresolved bound secondary. Multiplying only that scenario’s unnormalized weight by **1.3328**, leaving all other weights untouched and renormalizing, reaches the 1.5% target-validation cutoff. This is a sensitivity check, not evidence favoring a new prior or proof of a secondary. The nominal model still passes; the spread over Monte Carlo reruns does not capture this model uncertainty.

## The timing archive is older than the headline fit

The [public individual timing table](ttv_catalog.csv) has **30 events spanning 5.139 years**, none from sector 92. Weighted fits reproduce the deposit’s older result: a period derivative of **+58.26 ± 155.80 ms/year** and linear-minus-quadratic BIC of **−3.261**. The preprint quotes a later fit to 31 events: **+174.0 ± 98.5 ms/year** and **−0.31**. The archived file cannot replay that later fit. Separately, the six *sector-averaged* times in the paper reproduce an RMS of **0.697 minutes** and reduced chi-square **0.338**, consistent with a steady period.

For a separate check, we downloaded the [sector 92 QLP light curve](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast%3AHLSP%2Fqlp%2Fs0092%2F0000%2F0000%2F0906%2F6956%2Fhlsp_qlp_tess_ffi_s0092-0000000009066956_tess_v01_llc.fits). Using the published ephemeris, a simple exposure-integrated transit shape and a local linear baseline in each of 30 usable windows, the three detrended flux columns give fixed-epoch depths of **3,856–4,598 ppm**. For the default detrended flux, omitting any one window gives **4,040–4,985 ppm**. This supports the sector-level signal; it is not a remeasurement of the paper’s individual timing point or a new formal detection significance.

### Reproduce

Run `python3 audit.py` with NumPy. For the independent sector-92 check, save the linked MAST FITS as `qlp-mast.fits` and run `python3 qlp_check.py`. The [catalog query](gaia_catalog_query.adql) pins the Gaia field names and source ID. The scenario and timing CSVs are credited to Velardo and Conzo’s [CC BY 4.0 validation dataset](https://zenodo.org/records/24902148); the spectroscopic record comes from ESA’s Gaia mission and DPAC. See [results.txt](results.txt) and [qlp-results.txt](qlp-results.txt).
