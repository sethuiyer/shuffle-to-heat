from fractions import Fraction as Q
from pathlib import Path
from math import factorial, ceil
from decimal import Decimal, getcontext
getcontext().prec = 40

if not __debug__:
    raise RuntimeError("Run without -O to enable histogram checks.")


def ln(x):
    """Enclose ln(x) by widening a correctly rounded 40-digit decimal by 1e-38."""
    d = Decimal(x.numerator) / Decimal(x.denominator)
    assert Q(d) == x
    v = Q(d.ln())
    assert 0 <= v < 9
    return (v - Q(1, 10 ** 38), v + Q(1, 10 ** 38))

def sub(a, b):
    return (a[0] - b[1], a[1] - b[0])

def mul(a, k):
    assert k >= 0
    return (a[0] * k, a[1] * k)

# The histograms start at T = D. Both window endpoints are nonintegral.
for m in [22, 23]:
    h = list(map(int, Path(__file__).with_name(f'hist{m}.txt').read_text().split()))
    D = m * (m * m - 1) // 6
    assert len(h) == D + 1 and sum(h) == factorial(m) and (h == h[::-1]) and (min(h) >= 0)
    j = 5
    x = Q(m * (m * m - 1), 4 * j)
    Y = x / j
    lo, hi = (ceil(x - Y / 2), ceil(x + Y / 2))
    assert (x - Y / 2).denominator > 1 and (x + Y / 2).denominator > 1
    a = [0] + [Q(n * sum(h[-D % n::n]), factorial(m)) for n in range(1, hi)]
    L = [(0, 0)] + [ln(n) for n in range(1, hi)]
    W = [mul(l, k) for l, k in zip(L, a)]
    # Solve W * a = a log and Lambda * 1 = log in increasing divisor order.
    for n in range(1, hi):
        for t in range(2 * n, hi, n):
            W[t] = sub(W[t], mul(W[n], a[t // n]))
            L[t] = sub(L[t], L[n])
    terms = [mul(sub(W[n], L[n]), (x / n) ** (2 * j)) for n in range(lo, hi)]
    # Test all four endpoint ratios since the denominator is positive.
    vals = [sum(c) / d / Y for c in zip(*terms) for d in ln(x)]
    lower = int(min(vals) * 10 ** 16) - 1
    upper = int(max(vals) * 10 ** 16) + 1
    expected = {22: (834302783033, 834302783035), 23: (-10542090054555, -10542090054553)}
    if (lower, upper) != expected[m]:
        raise ArithmeticError(f'Unexpected enclosure for m={m}')
    print(f'm={m}, n={lo}..{hi - 1}, F in [{lower}, {upper}] x 10^-16')
