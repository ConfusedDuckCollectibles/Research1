# The Super-Kamiokande curve in a solar dark-matter preprint is not an observed limit as documented

The description and equations in [Bhattacharya and Ray, arXiv:2612.15658v1](https://arxiv.org/html/2612.15658v1) do not specify an observed Super-Kamiokande solar-direction event count or likelihood. The preprint has a potentially useful search idea: a dark-matter particle absorbed in the Sun could emit a neutrino toward Earth. We checked a narrower question: does the published method establish the claim that Super-Kamiokande looked for that signal and saw no statistically significant excess?

## What the construction actually uses

- Equations (3)–(4) apply a solar angular cut to a [published atmospheric-neutrino flux](https://arxiv.org/abs/1510.08127), then compute expected background events from a water cross section, fiducial volume, and an adopted ten-year exposure.
- Equation (5) computes expected signal events. Equation (6) evaluates a Poisson **upper tail under the background-only model**, with a threshold formed from the predicted signal plus predicted background. There is no observed solar-window tally in this statistic. This is a prospective background-rejection calculation; by itself it is neither an observed absence of excess nor a measured one-sided upper limit on the signal.
- The preprint’s separate IceCube discussion recasts already published data limits. The point here concerns Super-Kamiokande only, and is not a reanalysis or criticism of the [IceCube DeepCore observation](https://arxiv.org/abs/2111.09970).

## A reproducible limiting case

With no background, the smallest integer count in Eq. (6)'s upper tail satisfying its threshold is **one**. With zero *observed* events and zero background, a standard one-sided 90% Poisson upper limit instead solves exp(−s)=0.10, or **2.303 expected signal events**. Those answer different questions. For one expected background event and one observed event, the same constructions give a threshold of three total events versus a one-sided upper limit of 2.890 signal events. These examples describe counting conventions, not the backgrounds or limit at any particular dark-matter mass.

**What would resolve the provenance:** provide the observed Super-Kamiokande solar-direction counts or detector likelihood with its selection, or label that curve as projected sensitivity. This audit does not infer a corrected cross-section curve, rule out the proposed mechanism, or alter the separate IceCube result. It is an AI-assisted reproducibility note, not externally peer reviewed.

Run `python3 check.py` for the setup-independent examples. No data files or figures are redistributed.
