# Gaia BH15: the Galactic bar changes the orbit's rotation sign

**Independent model-sensitivity calculation, 8 December 2026. Not externally peer reviewed.** Gaia BH15 is the approximately 37-solar-mass dormant black hole reported in Gaia DR4. Its companion has measured motion consistent with a radial inner-Galaxy orbit. An axisymmetric Milky Way model preserves the sign of its angular momentum by construction. In publicly available rotating bar models, the same measured system commonly switches between rotating with and against the Galactic disk.

## What changes with the potential?

We used the public [Gaia binary validation table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_bh_two_body_orbit.html), source 4144158418573343744, not the single-star motion. The input is the same binary-system solution used by [Wagg, Horta et al.](https://arxiv.org/abs/2612.11680). It includes the tentative Gaia parallax correction (+0.05133 mas applied to 0.31803 mas), the systemic radial velocity, the orbital-fit covariance submatrix for sky position, parallax, proper motion and systemic velocity, and the paper's solar position and velocity. The central sample starts at `Lz = +127.9 kpc km/s`, retrograde in this right-handed frame. Its present-day angular momentum is a measured-kinematics inference, not something we changed by changing the potential.

The rows below hold the bar amplitude and pattern speed constant over a backward integration of 1 Gyr, without spiral arms. Each uses the central catalog fit plus the same 384 Gaussian draws from its reported covariance. “Sign change” means the trajectory samples the opposite sign of `Lz` at least once relative to its own starting sign. The last column is the median across the draws of each trajectory's **mean radial turning-point apocenter**, with 16th–84th percentiles. It is not the farthest instantaneous radius visited.

| Galactic potential | Clockwise pattern speed (km/s/kpc) | Draws with sign change | Mean apocenter (kpc) |
| --- | ---: | ---: | ---: |
| Hunter et al., axisymmetrized | 0 | 0/384 | 5.49 (5.39–5.70) |
| Hunter et al., rotating Sormani bar | 37.5 | 383/384 | 5.90 (5.76–6.05) |
| Sormani et al., original background and bar | 37.5 | 384/384 | 5.97 (5.65–6.23) |
| Khalil/Thomas bar shape, constant-amplitude variant | 37.0 | 384/384 | 5.97 (5.78–6.05) |

The two Sormani-shape runs use the same fitted bar density with different backgrounds, so these are not three independent observations or three unrelated models. The Khalil/Thomas bar uses a different Fourier model; this run excludes its spirals and imposed growth. The Hunter model's axisymmetric versus barred comparison isolates the nonaxisymmetric term in that implementation. For its nominal bar the central trajectory first crosses sign at a sampled lookback of **92.5 Myr**, and 302/384 draws cross by 100 Myr (367/384 by 200 Myr). Over 1 Gyr the draws spend a median **42%** of sampled time on the sign opposite to their own present-day sign. Thus this comparison is not driven only by one late excursion.

A speed/angle sensitivity is also reported in `results.txt`. In the Hunter tests from 35 to 42.5 km/s/kpc, 88–100% of the draws change sign. The 42.5 km/s/kpc, 29.5° example has a median mean apocenter of **7.16 kpc**, compared with 5.90 kpc at the 37.5 km/s/kpc, 25° setting. Both speed and angle change between those two examples; the 35, 39, and 42.5 grid holds angle at 29.5°. The three nominal barred models still give strongly radial trajectories (median eccentricities about 0.85–0.91).

## Interpretation and checks

A rotating bar torques the orbit, so present-day `Lz` need not preserve the historical sense of rotation. This makes a persistent-retrograde reading model-dependent. It does **not** mean the Gaia parallax, binary mass, or present-day motion are wrong, or that BH15 is necessarily accreted rather than born in the Milky Way. Nor does it date an actual sign reversal. Wagg and Horta et al. also use chemistry and comparison populations; we did not refit those, model the past growth of the Galaxy, marginalize over a Galaxy-model posterior, or extend a current potential back to formation. The draw fractions are conditional on the stated potentials and covariance.

The maximum relative Jacobi-invariant drift was below 2.5×10⁻⁷ in every simulation listed. An independently assembled rotating force integrated with SciPy DOP853 reproduced the central trajectory to within 4×10⁻⁶ kpc over the first 200 Myr in all tested models; 1-Gyr position error is larger in the most sensitive runs and the code reports it. We also ran the unmodified Hunter author builder and the no-spirals wrapper and verified byte-identical force-model inputs for the two potentials used.

## Replay

Use Python 3.12, NumPy, SciPy, Astropy and a built checkout of [AGAMA at commit f302756b](https://github.com/GalacticDynamics-Oxford/Agama/tree/f302756b8af2b763db58e278e30478517dc8eea3) (its example builders also import Matplotlib). The scripts fetch and hash-check the single public Gaia CSV row automatically. From a writable directory, run:

```sh
python replay.py /path/to/Agama/py sormani
python replay.py /path/to/Agama/py hunter
python alternate_bar.py /path/to/Agama/py
python short_window.py /path/to/Agama/py
```

Inputs and studies: [Gaia DR4 dormant black-hole discovery](https://arxiv.org/abs/2612.04279), [BH15 origin analysis](https://arxiv.org/abs/2612.11680), [Sormani bar](https://doi.org/10.1093/mnrasl/slac046), [Hunter potential](https://doi.org/10.1051/0004-6361/202450000), [Khalil potential](https://arxiv.org/abs/2411.12800), and [bar pattern-speed constraints](https://doi.org/10.1093/mnras/stw2819). This AI-assisted analysis uses public data and software and has not been externally peer reviewed. No upstream model code or generated potential files are redistributed here.
