# The observing gap behind a radio transient's predicted return

**ASKAP/DART J1832−0911 is a source of unusually slow radio pulses. The published prediction that it should brighten again by July 2027 uses a 73-day gap between two observations. Both the published figures and the released telescope data put those observations 37.6 days apart.** Using the shorter gap changes the prediction's arithmetic and exposes a gap in the evidence for the proposed orbital clock. It does not identify the object.

## Reproducing the dates

| Pulse | ASKAP observation | UTC at peak radio sample |
|---|---|---|
| P24 | SB58753 | February 7, 2024, 04:38 |
| P25 | SB60091 | March 15, 2024, 18:55 |

- Start with the [original article, Sections 3.1 and 4.2 and Table 1](https://doi.org/10.1017/pasa.2026.10266). Its [public code](https://github.com/CsanadHorvath/J1832-0911_binary/tree/8223bfa55e6bd46f301b6748f02bf202176f25ab) supplies the order of the ASKAP observations. In that order, the 24 light-curve files contain 87 pulsed slices. Walking the slices and taking the brightest sample independently identifies P24 and P25. The difference is **37.5954 days**. The exact choice of peak, fitted component, or centre affects the result by minutes, not weeks.
- Separately, recover the plotted Gaussian centres from the vector figures in the [arXiv source package](https://arxiv.org/abs/2609.11068). Match their folded phases and pulse labels in Figure 2 to points in Figure 3, then read the vertical time axis. This gives **37.60 days**, after rounding. The original discovery [released an additional timing dataset](https://doi.org/10.5281/zenodo.15228816); it does not independently measure a binary orbit.

## What changes

1. Under the paper's assumption that a feature moved at least 150 seconds in pulse phase over this gap, the inferred minimum drift is **3.99 seconds per day**, not 2.05. Dividing the 2,656-second spin period by that minimum gives a **conditional upper limit of about 666 days for one turn of the beat phase**, not 1,296 days. Repeating the paper's calculation from the February 2024 bright epoch points to late 2025, not mid-2027. This is a correction to the calculation, not a new prediction that the source actually brightened then.
2. The paper's **3.51 seconds/day** upper limit, based on not seeing a return during the published follow-up, is below that corrected minimum. The follow-up's 30 post-bright observing windows cover about **1.66 days of actual exposure**, spread across the subsequent year and a half. Even an idealized bright episode as wide as the February–March 2024 run can fall entirely between the visits. For example, a **330-day beat** puts the first repeated window at MJD 60673.89–60715.11, between the July/August 2024 and 2025 observations. A **610-day beat** puts the next bright window beyond all visits in Table 1. These are counterexamples to using the published nondetections by themselves to bound the drift. They are not fits to the light curve or evidence that either beat is real. We do not assess unpublished or other observing campaigns.
3. A separate fit check found 210 Gaussian components in Figure 2, but only 209 assigned to a component family in Figure 3. In the published fit code the unassigned P79 component stays in the regression with its intercept implicitly fixed to zero. Reading that point from the vector figure and including it reproduces the reported 2,656.25325-second value to a few microseconds. Fitting only the 209 plotted and labelled components gives 2,656.25363 seconds. This small difference does not explain the calendar discrepancy and does not provide an independent orbital period.

The 150-second minimum is itself conditional on a recurring, steadily drifting feature and can fail if the emission changes mode. A spectroscopic orbital clock, or sustained high-cadence radio coverage of the phase drift and rebrightening, would better distinguish an asynchronous white-dwarf binary from a changing magnetar. This audit is not peer reviewed. It was prepared with AI assistance from the authors' public data, figures, and code; no third-party arrays or figures are redistributed.

## Replay

Install Python 3 with NumPy 2, SciPy, and PyMuPDF. From this directory:

```sh
curl -fL https://arxiv.org/src/2609.11068v1 -o paper.tar.gz
tar -xf paper.tar.gz main.tex figures/period_fit.pdf figures/multi_fit.pdf
cp figures/period_fit.pdf period.pdf
mkdir -p inputs
while read -r id; do
  curl -fL "https://raw.githubusercontent.com/CsanadHorvath/J1832-0911_binary/8223bfa55e6bd46f301b6748f02bf202176f25ab/timeseries/SB${id}.pkl" -o "inputs/SB${id}.pkl"
done < ids.txt
sha256sum -c public-inputs.sha256
python rawdates.py
python audit.py
python missing.py
python cadence.py
```

The scripts use an allowlisted array reader rather than executing any of the authors' code. The vector replay was checked against SHA-256 `9211422186740c99caa844ab2cae2319d1232a0957464743f599c8817040b421` (Figure 3) and `969eccd01360bd46db6655425c1fb4794e6971a6b1b3946aa8d5c24f25a47d52` (Figure 2). Use the pinned author commit and compare those hashes if the official figure version changes.
