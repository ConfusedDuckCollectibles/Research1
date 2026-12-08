"""Check the published Howe–Lauter 71-point genus-four example."""
def mul(a, b):
    raw = 0
    for j in range(5):
        if b & (1 << j):
            raw ^= a << j
    for j in range(8, 4, -1):
        if raw & (1 << j):
            raw ^= 37 << (j - 5)
    return raw

def pw(a, e):
    t = 1
    for _ in range(e):
        t = mul(a, t)
    return t

r = 2
as_count = [0] * 32
for z in range(32):
    as_count[mul(z,z)^z] += 1
base = poles = points = 1  # The origin at infinity: a simple pole, one point.
for x in range(32):
    x2 = mul(x,x)
    f = mul(pw(r,14),x2)^mul(pw(r,24),x)^pw(r,18)
    for y in range(32):
        if mul(y,y)^mul(x,y) != mul(x2,x)^x:
            continue
        base += 1
        if x == r:
            assert f and x  # x-r is a uniformizer (derivative in y is x).
            poles += 1
            points += 1
        else:
            points += as_count[mul(f,pw(x^r,30))]
# Three simple poles give different degree 6, hence genus 4 over a genus-one base.
assert (base,poles,points) == (44,3,71)
print("Base points: 44; rational simple poles: 3; genus 4; cover points: 71.")
