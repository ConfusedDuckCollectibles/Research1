# A GW170817 curve crosses a range its printed equation cannot traverse

**The dotted equal-mass curve in Figure 3 of Lambiase et al. (2026) passes upward through 275–350 Hz. The paper's printed evolution equations, evaluated at that curve's $4.6\times 10^{-12}$ eV label, instead predict a decreasing frequency throughout that interval.** The discrepancy is between a published plot and a published approximation, not between two telescopes or between two models fit independently to the detector data.

The paper uses the neutron-star merger GW170817 to test a model with two extra gravitational modes. It reports a lower bound near the mass labeled on this curve. This audit does **not** re-estimate that observational bound. The authors might have used a different implementation or an unreported approximation in making the plot; the paper does not provide the numerical code.

## Reproduce the checks

The primary source is [Lambiase et al., Physical Review Letters 137, 231501, DOI 10.1103/2shh-sstq](https://doi.org/10.1103/2shh-sstq), published December 1, 2026. [Run the replay](replay.py) with Python, PyMuPDF, pdfplumber and SciPy. With no argument it downloads the [open publisher PDF](https://journals.aps.org/prl/pdf/10.1103/2shh-sstq); a local copy can be passed as its argument. It checks the PDF checksum, extracts the original vector under two different PDF parsers, solves for the zero crossings of the printed expression, and checks an unexpanded circular-orbit calculation by finite differences. [Numerical output](replay-output.json) is included.

### What the figure does

Page 5, Figure 3, red dotted curve: the legend identifies the equal-mode mass as $4.6\times 10^{-12}$ eV. The inset ordinate is $f^{-8/3}$, so a declining ordinate is a rising frequency. The source vector crosses 275 Hz at about 1056.79 seconds on its plotted clock, 300 Hz at 1057.25 seconds and 350 Hz at 1058.07 seconds. The two vector decoders agree within one millisecond here. These are plot coordinates, not detector-measured crossing times.

### What the printed equations do

For the equal-mass ghostful benchmark the two Yukawa strengths are $-4/3$ and $+1/3$. In Eqs. (6)–(8) this gives a net conservative coefficient of $-2/3$. The additional radiation channels are both off below $m/h \simeq 1112$ Hz, where $f$ is the gravitational-wave frequency in cycles per second. Thus, with the prescribed Kepler reference radius $r_{\rm K}$ and $x_0= m r_{\rm K}/(\hbar c)$, the printed chirp-rate ratio is

```text
R_printed = 1 − (2/3) exp(−x₀) (1 + x₀ + 2x₀²).
```

Using 2.73 solar masses for the total binary mass, a representative value from [the LIGO/Virgo source-properties analysis](https://dcc.ligo.org/public/0150/P1800061/010/GW170817_SourceProperties.pdf), the factor is negative between about **249 and 604 Hz**. At 300 Hz it is **−0.0302**, so it predicts a downward chirp there. The sign is not sensitive to a few percent change in the total mass, and the interval is inside the frequency band used in the LIGO/Virgo analysis. An arbitrary shift of coalescence time cannot change the sign. A solution of this continuous autonomous equation starting below the interval cannot cross its lower equilibrium and keep rising as the published vector does.

### Why the first-order expansion can fail

The printed factor is the correct **first-order** conservative correction when the Yukawa contribution is small. At the benchmark and frequency above, the formal correction is larger than the leading rate it corrects. One can see the consequence without changing the potential: at the same leading weak-field, circular, radiation-closed level, keep the full radial dependence of the stated Yukawa potential. Define $A(x)=1-e^{-x}(1+x)$, $g(x)=x^2e^{-x}$, with $x=m r/(\hbar c)$ at the unexpanded circular radius $r$. Force balance is $r^3=r_{\rm K}^3 A(x)$. Using the circular binding energy $E=V+rV'/2$ and the quadrupolar flux gives

```text
R_unexpanded = A(x)^(5/3) [1 − g(x)/(3 A(x))] / [A(x) + g(x)].
```

This is positive for any positive $x$: $e^x>1+x+x^2/2$ implies $0<g/A<2$ and the denominator is positive. At 300 Hz it gives **+0.1221** and a circular separation of about **52 km**, rather than the Kepler reference of about **74 km**. Direct numerical derivatives of the literal potential agree with the analytic rate. The unexpanded Newtonian calculation is a sign check, not a waveform model: in this example it traverses 275–350 Hz in about 0.62 s, versus 1.28 s in the plotted trace, for a fiducial chirp mass of 1.188 solar masses.

## Limits and next step

The inconsistency does not establish which equations the authors' plotting code used. Neither it nor the unexpanded Newtonian example provides a revised mass exclusion, accounts for relativistic or tidal effects, or compares waveforms with detector noise. The useful follow-up is to specify the actual evolution used for Figure 3 and reproduce the benchmark with a controlled waveform model and a detector-data likelihood. The audit addresses the equal-mass plot only; it is not a general claim about fourth-order gravity.
