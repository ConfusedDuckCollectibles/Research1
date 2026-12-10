# What the 45% red king crab figure measures

**The original estimate is a measure of fit, not a share of the decline.** We replayed the archived Bayesian fit cited by the [2026 Arctic Report Card, p. 4](https://www.agu.org/-/media/arc/files/arc_2026-ocean-acidification.pdf#page=4). The report says acidification explains approximately 45% of the decline in young red king crabs. The [underlying study](https://doi.org/10.1139/cjfas-2024-0173) instead reports a Bayesian R² of 0.45 for 2000–2023: how much variation its fitted model accounts for in **log recruits per spawner**, not what fraction of a drop in the number of young crabs was caused by acidification. The original researchers describe acidification as a plausible contributor. This check does not dispute that.

## What the saved fit shows

- From all 4,000 saved post-warmup draws, the mean Bayesian R² is **0.447655** (equal-tail interval **0.043270–0.673733**), reproducing the study's rounded result. We independently reconstructed the spline design from the saved untransformed basis and checked the variance calculation in base R and Python.
- The ordinary meaning of a share of decline needs a time contrast. As a sensitivity check on the *model's own productivity scale*, we compared the averages of 2000–2005 and 2018–2023. The observed log-productivity drop is **0.878**; the median fitted drop is **0.936** (95% posterior interval **−0.385 to 1.780**). Dividing fitted by observed gives **107%**, with a range of about **−44% to 203%**. Other window lengths produce different ratios. That ratio is illustrative only: neither it nor R² estimates the causal contribution to the real decline.
- In a separate rolling-origin diagnostic, a linear time trend and linear modeled pH predicted similarly (log-productivity RMSE **0.708** vs **0.712** for 2000–2023). Adding linear pH to a prior-year outcome plus time model increased RMSE from **0.692** to **0.769** over this window but modestly reduced it over 2010–2023. Modeled pH's correlation with calendar year was **−0.982** over 2000–2023. These simpler retrospective models are not the published Bayesian model; they show why distinguishing the pH effect from other changes over time needs new evidence. They do not establish that pH is unimportant or that a time trend is the mechanism.

An estimated contribution to the decline would require an explicit counterfactual trajectory without acidification and evidence separating pH from other changes, ideally with direct bottom-water data at juvenile habitats. The checks do not rerun the regional ocean model, measure acidity, or test the biological mechanism.

## Replay

Base R 4.5 and Python 3.12 are enough for the saved-fit replay. No Bayesian sampler or archived model packages are needed. The link is a single approximately 19 MB file within the authors' [release archive](https://doi.org/10.5281/zenodo.14278330). Run from this folder:

```sh
curl -fL https://raw.githubusercontent.com/mikelitzow/acid.BBRKC.recruitment/aefe2715817432c3ff3758f1a943f32df7ddb525/output/brms_ph_model5_2000.rds -o small-fit.rds
echo '5ba5b7d2c36caee4564a4387be57dba65dbaf27c2c44c71e8991082024d45d4d  small-fit.rds' | sha256sum -c -
Rscript replay.R small-fit.rds predictions.csv
python3 check.py predictions.csv
```

For the optional rolling diagnostic, install NumPy, pandas and SciPy, then obtain these three small public tables from the authors' later commit. Checks against the fitted object's 2000–2023 table agree to within 10⁻¹⁴ for both the reconstructed outcome and exposure.

```sh
base=https://raw.githubusercontent.com/mikelitzow/acid.BBRKC.recruitment/fa7103477bdb6b70f1b4f82dadba4a397902815a
curl -fL "$base/data/_23_0a_recruit_mfem_out_2023.csv" -o recruit.csv
curl -fL "$base/data/pH_annual_values_2023.csv" -o main-pH_annual_values_2023.csv
curl -fL "$base/output/dfa_trend.csv" -o main-dfa_trend.csv
python3 pilot.py predictions.csv
```

This is an AI-assisted reproducibility and interpretation check, not a new causal result or a peer-reviewed research paper. The authors' files are linked, not redistributed.
