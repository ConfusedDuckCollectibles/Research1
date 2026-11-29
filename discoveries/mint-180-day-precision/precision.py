#!/usr/bin/env python3
"""Run with Python 3.11+. Inputs are printed trial aggregates, not patient data."""
from decimal import Decimal as D, localcontext
from math import sqrt, exp, log, ceil
import json

N = 4266
mint_n = 3504
mint_deaths = 376 + 353
death_cap = mint_deaths + N - mint_n
center, lower, upper = 1.08, 1.05, 1.11
z95 = 1.959963984540054
# Widen each rounded endpoint outward by half a reporting unit.
w = log(upper / lower)
w_round = log(1.115 / 1.045)
b_max = log(1.085)

def min_width(d):
    return 4 * z95 / sqrt(d)

assert N < 66**2 and death_cap < 39**2
# ln(223/209) < (223-209)/209, and z95 > 1.95.
# Compare rational bounds without trusting the logarithm or floating-point:
assert 14 * 66 * 10 < 209 * 78
# 2*1.95/39 = .10 > .085 > log(1.085).
assert 2 * 195 * 1000 > 85 * 39 * 100
# chi-square(1) 95th quantile > 3.8; even the looser bound ln(1.085)<.085:
assert death_cap * 85**2 * 10 < 38 * 4 * 1000**2

with localcontext() as ctx:
    ctx.prec = 60
    ratio = (D(223) / D(209)).ln()
    bound = D(4) * D(str(z95)) / D(N).sqrt()
    assert ratio < bound

rr = (376 / 1749) / (353 / 1755)
rr_se = sqrt(1/376 - 1/1749 + 1/353 - 1/1755)

print(json.dumps({
    "reported_population": N,
    "conditional_event_ceiling": death_cap,
    "printed_log_interval_width": w,
    "max_log_width_allowing_rounding": w_round,
    "min_log_width_even_if_every_enrolled_participant_died": min_width(N),
    "min_log_width_at_event_ceiling": min_width(death_cap),
    "min_events_implied_by_most_generous_rounding": ceil((4*z95/w_round)**2),
    "min_events_implied_without_rounding": ceil((4*z95/w)**2),
    "largest_possible_lower_Wald_limit_at_ceiling": exp(b_max - 2*z95/sqrt(death_cap)),
    "largest_possible_LR_statistic_against_HR_1_at_ceiling": death_cap*b_max*b_max/4,
    "mint_only_crude_death_risk_ratio": rr,
    "mint_only_crude_risk_ratio_Wald_95": [rr*exp(-z95*rr_se), rr*exp(z95*rr_se)]
}, indent=2))
