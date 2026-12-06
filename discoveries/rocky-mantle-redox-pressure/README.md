# Does extra pressure always favor ferric iron in a deep magma ocean?

**Not in both of the published model fits.** Replaying the equations of [Tian et al., *The Oxygen Fugacity Gradient of Rocky Worlds*, v1](https://arxiv.org/html/2612.06151v1), the authors' preferred fit predicts that pressure's local effect changes sign at about **363 GPa** for (T=4218) K. Their older fit still predicts a strong increase. This is a sensitivity of extrapolated equations, not evidence that any planet's mantle actually reverses its behavior.

## Test

For the balanced reaction `3 FeO → 2 FeO₁.₅ + Fe`, the isothermal derivative of `log10(K₃)` is `−ΔV₃/(RT ln 10)`, with `ΔV₃=2(V_FeO₁.₅−V_FeO)+V_Fe−V_FeO`. The simulated silicate cells contain two Fe atoms; the factor of two in the first term therefore cancels the cell-to-per-iron division. The current preprint's Tables 2–3 provide each volume. The limits of a fixed-temperature step are 363 and 432 GPa, obtained by replaying its structural equations for its rounded four- and five-Earth-mass examples in Figure 6 (core fraction 0.3). Hold temperature at the latter example's derived basal temperature of 4217.64 K, rather than conflating pressure with the changing adiabat.

| Table 3 fit | Reaction volume at 432.49 GPa (cm³/mol) | Pressure-only change in log10(K₃), 363.04 to 432.49 GPa |
|---|---:|---:|
| Zh24, preferred | +0.03535 | −0.01618 |
| D20, earlier | −1.64091 | +1.35120 |

For the same surface temperature and pressure, the model sets `K₃=x²(1+x)` and makes surface log fugacity proportional to `4 log10(x)` plus a fixed offset. The elasticity between that log fugacity and `log10(K₃)` lies between (4/3) and (2) for all positive (x). The pressure step alone therefore changes surface log fugacity by **−0.032 to −0.022** in one fit and **+1.80 to +2.70** in the other, without choosing an arbitrary starting ferric fraction.

## Verify

With Python 3 and NumPy, SciPy and SymPy installed, run:

```sh
python check.py
```

The program differentiates the printed EOS primitive symbolically and checks it using direct pressure quadrature. It independently brackets the high-pressure inverse using an alternate expression and bisection, and tests the slope via a finite difference of the integrated pressure contribution. It contains no external runtime data or author code.

## Scope

[Zhang et al.'s experiments](https://doi.org/10.1126/sciadv.adp1752) investigated 38–71 GPa; the tested 363–432 GPa step is well outside that range. [Deng et al.'s calculations](https://doi.org/10.1038/s41467-020-15757-0) also concerned markedly lower pressures. The slope difference does not validate either extrapolation, refit the synthetic population, overturn the preprint's reported mantle gradient, or predict an observed atmosphere. It shows why an isothermal, monotone pressure explanation should not be assigned to the entire high-mass trend without separating it from temperature and EOS extrapolation. AI-assisted independent calculation; not externally peer reviewed.
