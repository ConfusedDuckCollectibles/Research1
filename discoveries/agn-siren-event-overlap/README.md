# Three shared events in a combined gravitational-wave expansion-rate estimate

The 13 gravitational-wave events with proposed active-galaxy hosts in [Kumar & Torres-Orjuela, arXiv:2607.03672v2](https://arxiv.org/abs/2607.03672v2) are **not an independent sample** of the 15 dark sirens in [Bom et al., arXiv:2404.16092v2](https://arxiv.org/abs/2404.16092v2). Three mergers appear in both Table 1s under the identities below. The published description combines the AGN result with Bom's dark-plus-bright result and reports 3.5% statistical precision. It does not describe removing the shared events or jointly modeling their gravitational-wave data.

| AGN Table 1 | Bom Table 1 | Identity |
|---|---|---|
| GW190412_053044 | GW190412 | [GWOSC](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190412/v4/) |
| GW230922_020344 | S230922g | [GWOSC](https://gwosc.org/eventapi/html/GWTC-4.1/GW230922_020344/v2/) |
| GW231206_233901 | S231206cc | [GWOSC](https://gwosc.org/eventapi/html/GWTC-4.1/GW231206_233901/v2/) |

The two black-hole samples contain 25 unique mergers, not 28. The separately named neutron-star event GW170817 is not included in these counts. Different galaxy information or different gravitational-wave reductions are not independent observations of the same detector signal. For a shared event, a joint model uses one gravitational-wave likelihood and combines the galaxy information conditional on the same latent host and distance; it does not multiply two separately marginalized posteriors as independent observations. An alternative is to publish and combine the event-level likelihoods after dropping each shared event from one of the two analyses. The event list alone does not yield a corrected uncertainty, and it does not imply a particular shift in the central value.

## Independent checks on the first-stage evidence

The [companion association analysis](https://arxiv.org/abs/2607.03674v1) reports a log evidence ratio of +17.35 for its no-environmental-correction, EM-constrained model for GW190412, the strongest association. This likelihood also fixes the candidate host's cosmological redshift, so it is **not strictly a sky-only change**, despite the column label.

For a sky-only comparison to an isotropic sky prior using the same map and unchanged non-sky priors, a normalized counterpart-position prior gives a ratio bounded by four pi times the maximum sky posterior density. In the [public GWTC-2.1 maps](https://doi.org/10.5281/zenodo.6513631), the IMRPhenomXPHM map gives log ratio **8.575** at the proposed host and a maximum anywhere of **9.032**. The other two public waveform products have maxima **8.171** and **6.887**. The normalized sky contribution in these maps does not on its own reproduce +17.35. The paper ran different parameter-estimation models and used a fixed redshift in the EM-constrained case, so this contrast does not establish which ingredient explains the difference or that the published joint evidence is wrong. It also does not decide whether the host is real. A controlled rerun should separate sky and distance priors and compare with sky-and-time-matched background flares. [An independent flare study](https://arxiv.org/abs/2601.08286) explicitly models that background and finds GW190412 merits further investigation.

There is also a literal equation issue: Eq. (1) of the 13-event paper places an inverse on the redshift integral. Solving the standard flat-universe luminosity-distance equation for the expansion rate multiplies by that integral. At illustrative redshift 0.15 and luminosity distance 720 Mpc, the two formulas give approximately 69.2 and 3,312 km/s/Mpc, respectively. The latter does not resemble the paper's table; this check does not show which formula its code used.

## Reproduce

```sh
curl -fsSL https://arxiv.org/html/2607.03672v2 -o agn.html
curl -fsSL https://arxiv.org/html/2404.16092v2 -o bom.html
python overlap.py
curl -fsSL https://zenodo.org/api/records/6513631/files/IGWN-GWTC2p1-v2-PESkyMaps.tar.gz/content -o maps.tar.gz
tar -xzf maps.tar.gz --wildcards '*GW190412*.fits'
python independent_peak.py *GW190412*.fits
python skymap_pilot.py *GW190412*.fits
```

The overlap and independent peak scripts use standard Python. The last requires NumPy, Astropy, and astropy-healpix. The Table 1 overlap was also confirmed independently against the versions' PDFs, using the official identity records above. The FITS check uses original public data from LIGO/Virgo/KAGRA and compares two independently implemented peak calculations. No map, paper PDF, or copied table is redistributed here. See [sample outputs](replay.txt).

This is a reproducibility note, not a replacement measurement of the expansion rate or a resolution of the Hubble tension. It has not been externally reviewed.
