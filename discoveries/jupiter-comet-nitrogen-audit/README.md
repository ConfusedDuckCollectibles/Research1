# Counting the comet's nitrogen after Shoemaker–Levy 9

**A published scenario in which Jupiter's hydrogen cyanide inventory grew fivefold cannot reproduce the paper's own isotope inputs if the extra nitrogen came only from Jupiter and the two reservoirs later survived in the same proportion.** Even the most favorable combination inside the printed input ranges would require **107%** of the original nitrogen to have come from the comet. This is a check on the retrospective mass balance, not a challenge to the ALMA measurements.

## What the paper measured

[Lefour et al., Astronomy & Astrophysics 710, A343](https://doi.org/10.1051/0004-6361/202659264) estimated a nitrogen isotope ratio of 245 ± 29 in hydrogen cyanide (HCN) measured in 2017. The paper compares it with 434.8 ± 56.7 for Jupiter and 140 ± 4 as a proxy from other comets. In [sections 5.1.3 and 5.2](https://arxiv.org/html/2606.13238v1), it defines the early enhancement factor as growth in **total** HCN, then gives initial comet fractions of about 50–80% for threefold growth or 60–90% for fivefold growth. The impactor itself was not sampled; the nitrogen ratio for other comets is a model input, not a direct measurement of Shoemaker–Levy 9.

Using both nitrogen isotopes, the central input ratios imply about **36.9%** comet-derived nitrogen in the **2017** HCN under the paper's two-reservoir, no-isotope-fractionation model. This agrees broadly with the paper's rounded 40% estimate. The issue arises in the next step, when the analysis works back to the 1994 impact.

## What conservation requires

Define the original HCN nitrogen inventory as 1 and its comet share as $f_0$. Let $n$ be the ratio of the total early post-production inventory to the original inventory. If the comet stock stays unchanged while additional Jovian nitrogen enters HCN, the comet share after growth is $f_0/n$. Later losses that leave the two reservoirs in the same proportion do not change that share. Therefore, on this reading:

```text
original comet fraction = total growth factor × later comet fraction
```

If early losses remove some comet material but no additional comet nitrogen enters HCN, the right-hand side is a lower bound instead.

| Total early HCN growth | Initial comet fraction implied by central inputs | Range from the printed input box, before imposing 100% | Physical part of that range |
|---|---:|---:|---:|
| 3× | 110.7% | 64.3–158.9% | 64.3–100% |
| 5× | 184.5% | 107.1–264.9% | none |

The mixing fraction is monotone in each input over these ranges, so the box extremes occur at corners. The box is not a confidence interval or a distribution for the actual comet. The threefold case can work for some inputs, and those feasible cases imply a majority comet contribution **under the stated simplifying assumptions**. It does not reproduce the quoted range on this reading. The fivefold scenario has no physical solution anywhere in that box. Even taking the paper’s rounded 20% lower end at face value gives 100% initially, not 60–90%. The central inputs permit total growth of at most **2.71×**; the most favorable corner permits **4.67×**.

Applying $n$ to the **Jovian reservoir only**, rather than to total HCN, would instead give the original fraction $n p/(1-p+n p)$ for later comet fraction $p$. That alternative gives about 45–77% for (n=3) and 58–85% for (n=5) in the same box, close to the paper's rounded examples. This does not establish what calculation the authors used. The two definitions are not interchangeable: those coefficients correspond to only about **1.73× and 2.02× growth of total HCN**, respectively, at the central mixture.

## What remains possible

The result does not rule out a predominantly cometary contribution. Several assumptions could change the comparison: the real comet ratio could differ from the proxy, the observed latitude and pressure range need not represent the global inventory, or the two source reservoirs could have different retention histories. At the central ratios and 5× total growth, comet-derived nitrogen would need to survive at least **2.34 times** as well as Jovian nitrogen after the early peak, even if the original inventory were 100% cometary. This is a requirement in that alternative model, not evidence that such different retention occurred. A different alternative, equal later retention but conversion of other comet compounds into HCN during early growth, would require at least **21.1% of the newly added HCN nitrogen** to be comet-derived at 5× total growth and the same central inputs.

For example, two conserved inventories with 3× early growth and the same final total can reproduce the same 2017 isotope ratio starting from either **40% or 80%** comet nitrogen, if each source reservoir has a different retention rate. The executable replay gives both witness inventories. A later isotope-ratio change by itself would therefore not distinguish isotope-selective chemistry from changing contributions of material carried by different atmospheric flows.

Earlier measurements of the HCN inventory also do not all agree: [Lellouch et al.](https://www.sciencedirect.com/science/article/pii/S0019103506001886) found at least threefold growth by 2000, whereas [Griffith et al.](https://www.sciencedirect.com/science/article/abs/pii/S0019103504000673) reported 1995 and 2000 inventories comparable to those measured soon after impact. This audit does not choose a growth history, reprocess the spectra, or infer a replacement comet fraction.

## Reproduce

```sh
python3 replay.py
node check.mjs replay-output.json
```

[Python replay](replay.py) uses exact rational arithmetic and checks distinct heavy- and light-isotope balance methods. [JavaScript check](check.mjs) forward-mixes individual isotope counts and independently inverts the ratios. [Recorded output](replay-output.json) contains the parameter bounds and both illustrative histories. Only public aggregate values are used.
