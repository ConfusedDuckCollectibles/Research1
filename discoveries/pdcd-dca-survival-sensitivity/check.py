"""Replay an aggregate comparison; no patient-level inputs."""
from csv import DictReader
from fractions import Fraction
from math import comb, isclose
from pathlib import Path


def exact_tail(events_t, total, time_t, time_c, ratio=Fraction(1)):
    x = Fraction(ratio) * time_t
    p = x / (x + time_c)
    return sum(comb(total, k) * p**k * (1-p)**(total-k)
               for k in range(events_t + 1))


def ratio_at_tail(events_t, total, time_t, time_c, alpha):
    """Find the rate ratio for which Pr(DCA deaths <= observed) = alpha."""
    low, high = Fraction(0), Fraction(1)
    while exact_tail(events_t, total, time_t, time_c, high) > alpha:
        high *= 2
    for _ in range(55):
        mid = (low + high) / 2
        if exact_tail(events_t, total, time_t, time_c, mid) > alpha:
            low = mid
        else:
            high = mid
    return float((low + high) / 2)


if __name__ == "__main__":
    data = Path(__file__).with_name("aggregate.csv")
    print("row  rate ratio  one-sided p  exact 95% upper bound")
    with data.open() as f:
        for row in DictReader(f):
            dt, dc = (int(row[k]) for k in ("dca_deaths", "control_deaths"))
            tt, tc = (Fraction(row[k]) for k in ("dca_person_years", "control_person_years"))
            rr = float(Fraction(dt, dc) * tc/tt)
            if row["with_replacement"] == "yes":
                print(f'{row["analysis"]:4} {rr:10.4f}  suppressed (controls can be reused)')
                continue
            p = float(exact_tail(dt, dt+dc, tt, tc))
            up = ratio_at_tail(dt, dt+dc, tt, tc, Fraction(1,40))
            if row["analysis"] == "Main":
                assert isclose(p, 0.02617248105610865)
                assert isclose(up, 1.0192780385952482)
                gam = 1 / ratio_at_tail(dt, dt+dc, tt, tc, Fraction(1,20))
                assert isclose(gam, 1.33323660218231)
            print(f'{row["analysis"]:4} {rr:10.4f} {p:13.4f} {up:23.4f}')
    print(f"Main historical/treated background rate multiplier at one-sided p=.05: {gam:.6f}")
