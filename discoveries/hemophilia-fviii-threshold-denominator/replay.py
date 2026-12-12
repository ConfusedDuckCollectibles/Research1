"""Exact aggregate replay of ASH oral abstract 601 (no individual data)."""
from fractions import Fraction

def rounds(k, n, tenths):
    # e.g. 227 denotes printed 22.7%; one half-unit endpoints.
    return (2 * tenths - 1) * n <= 2000 * k < (2 * tenths + 1) * n

def possibilities(n, tenths):
    return [k for k in range(n + 1) if rounds(k, n, tenths)]

def pct(k, n):
    return f"{100 * k / n:.1f}%"

N, POS, TESTNEG, MISS = 808, 645, 529, 120
NEG = N - POS
flag = POS - TESTNEG
assert possibilities(POS, 180) == [flag]
assert rounds(MISS, TESTNEG, 227)
detected, = possibilities(flag, 353)
high_pos, = possibilities(POS, 250)
assert high_pos == detected + MISS
assert rounds(detected, high_pos, 255)
neg_flag, = possibilities(NEG, 55)
neg_high, = possibilities(NEG, 172)
total_high = high_pos + neg_high

# Method 1: Fréchet bounds on the unreported two-by-two overlap.
bounds = max(0, neg_flag + neg_high - NEG), min(neg_flag, neg_high)
lo, hi = (detected + k for k in bounds)

# Method 2: independently enumerate feasible cells for both genotype groups.
pos_cells = set()
for n_flag in range(POS + 1):
    if POS - n_flag != TESTNEG or not rounds(n_flag, POS, 180):
        continue
    for tp in range(n_flag + 1):
        if rounds(tp, n_flag, 353) and rounds(tp + MISS, POS, 250):
            if rounds(tp, tp + MISS, 255):
                pos_cells.add((tp, n_flag - tp, MISS, TESTNEG - MISS))
assert pos_cells == {(41, 75, 120, 409)}

counts = set()
for tp in range(NEG + 1):
    for fp in range(NEG - tp + 1):
        if not rounds(tp + fp, NEG, 55):
            continue
        for fn in range(NEG - tp - fp + 1):
            if rounds(tp + fn, NEG, 172):
                counts.add((next(iter(pos_cells))[0] + tp, high_pos + tp + fn))
assert counts == {(x, total_high) for x in range(lo, hi + 1)}
ratios = [Fraction(x, n) for x, n in counts]
assert (min(ratios), max(ratios)) == (Fraction(lo, total_high), Fraction(hi, total_high))

print(f"Genotype-positive table: {sorted(pos_cells)}")
print(f"High scores among FVIII >=40%: {MISS}/{TESTNEG} ({pct(MISS, TESTNEG)})")
print(f"Missed among high scorers: {MISS}/{high_pos} ({pct(MISS, high_pos)})")
print(f"Pooled sensitivity: {lo}–{hi}/{total_high} ({pct(lo, total_high)}–{pct(hi, total_high)})")
print(f"Pooled missed fraction: {total_high-hi}–{total_high-lo}/{total_high} "
      f"({pct(total_high-hi, total_high)}–{pct(total_high-lo, total_high)})")
