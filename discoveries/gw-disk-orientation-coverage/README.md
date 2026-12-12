# How much of a black-hole disk can the gravitational-wave distance test see?

At **100 Schwarzschild radii**, the optimistic 1%-distance-uncertainty contour in [Uronen, Janquart & Hannuksela, Figure 2](https://arxiv.org/abs/2612.16611v1) clears their detection threshold for about **60% of viewing angles if the angle itself is uniform**, or **42% of directions if the orbital velocity points isotropically**. The maximum reach for a favorable angle is not the radius at which most directions are detectable.

## What the figure shows

The proposed test compares a gravitational wave's inferred effective distance with the distance predicted for its host. A merger near the host's central black hole can give different answers because the central black hole's gravity and the orbit's motion change the signal. The paper's optimistic contour marks where the disk hypothesis is favored by a factor of at least 100 under its assumptions. We asked how much of the angle range is actually shaded at a fixed radius, without changing the paper's evidence calculation.

| Radius, in Schwarzschild radii | Fraction if angle is uniform | Fraction if velocity directions are isotropic |
|--:|--:|--:|
| 10 | 90% | 85% |
| 20 | 84% | 76% |
| 50 | 73% | 60% |
| 75 | 67% | 50% |
| 100 | 60% | 42% |
| 150 | 48% | 28% |

At 100 radii the unshaded interval runs from approximately 46° to 117°. On an isotropic sky there is more weight near a sideways view than at either pole. Applying that weighting moves the radius where the detectable fraction falls through one-half from approximately **144 to 76 Schwarzschild radii**. This is the threshold in the displayed contour, not a detector forecast.

The effect has a physical reason. In the preprint's equations (1)–(3), orbital motion toward the observer can cancel the gravitational and transverse Doppler redshifts. A range of viewing angles thus gives a small distance mismatch even for an orbit inside the disk. The figure's two shaded caps show that a sufficiently large mismatch of either sign can pass the test.

The paper notes that wider inclination ranges and selection need further study. As illustrations, if radius is uniform in log radius from 3.2 to 100 and directions are isotropic, this contour covers about **75%**; if radius is uniform over the same interval, it covers about **62%**. Neither distribution is a population model. We do not know the orientation or radius distribution *among detected and successfully localized lenses*, so this does not estimate their real discovery rate, invalidate favorable detections, or re-estimate the Bayes factors.

## Reproduce

Download [the version 1 PDF](https://arxiv.org/pdf/2612.16611v1). PDF SHA-256: `f0bb9ade9d21745b99e21ed50db0c806ee4ce01ef676300c9e36c56eb469dce5`. The original figure is not redistributed here.

Requires Python with PyMuPDF, NumPy, SciPy, and Pillow:

```sh
python3 contour.py 2612.16611v1.pdf
pdftoppm -f 3 -l 3 -r 119 -singlefile -png 2612.16611v1.pdf fig2
python3 contour.py 2612.16611v1.pdf --rendered fig2.png --method chroma
```

We calibrated the native embedded image against the 10 and 100 radius ticks and 0 and π angle limits. A narrow median across columns removes the plotted reference lines. The largest white interval on each column is the unshaded gap. If its endpoints are a and b radians, the detected fractions are 1 − (b − a)/π under uniform angle and 1 + (cos b − cos a)/2 under isotropic directions. The latter follows because the cosine of the angle is uniform for a random direction on a sphere. An independent PDF renderer with a separate color threshold recovers 60.1% and 42.0% at 100 radii, compared with 60.4% and 42.3% from the native embedded bitmap. Shifting the native axes by up to two pixels leaves the estimates at 59.9–60.8% and 41.7–42.9%. These pixel checks measure extraction sensitivity only; they do not quantify precision of the underlying simulations.

Independent AI-assisted reproducibility note, not peer reviewed. It uses the public figure of a preprint, not the unpublished evidence samples or detector data.
