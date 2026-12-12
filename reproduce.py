"""Generate the TikZ panels and finite-sample tables. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import erf, exp, factorial, fsum, gcd, isclose, log, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def histogram(m):
    # Each base-2**bits digit stores one coefficient of the subset permanent.
    bits = factorial(m).bit_length()
    layer = {0: 1}
    full = (1 << m) - 1
    for weight in range(m):
        nxt = {}
        for used, poly in layer.items():
            free = full ^ used
            while free:
                bit = free & -free
                free -= bit
                dest = used | bit
                term = poly << (bits * weight * bit.bit_length())
                nxt[dest] = nxt.get(dest, 0) + term
        layer = nxt
    packed = layer[full]
    counts = []
    while packed:
        counts.append(packed & ((1 << bits) - 1))
        packed >>= bits
    return counts


def mangoldt(limit):
    values = [0.0] * (limit + 1)
    prime = bytearray([1]) * (limit + 1)
    for p in range(2, limit + 1):
        if prime[p]:
            for n in range(p + p, limit + 1, p):
                prime[n] = 0
            power = p
            while power <= limit:
                values[power] = log(p)
                power *= p
    return values


def extract(a):
    w = [0.0] + [a[n] * log(n) for n in range(1, len(a))]
    for d in range(2, len(a)):
        for n in range(2 * d, len(a), d):
            w[n] -= w[d] * a[n // d]
    return w


# P_v has normal standard deviation v; the paper's critical profile uses v=lambda/3.
PHI = [sum(gcd(k, n) == 1 for k in range(1, n + 1)) for n in range(121)]
TIMES = (1e-4, 1e-2, 1e-1)


def heat(v, s):
    assert v >= sqrt(2 * min(TIMES))
    return (2 / pi) * fsum(PHI[n] / n**2 * exp(-2 * (pi * v * n)**2)
                            * sin(2 * pi * n * s) for n in range(1, len(PHI)))


def table():
    rows, errors = [], []
    for m in (8, 12, 16):
        c = histogram(m)
        total = factorial(m)
        N = m * (m * m - 1) // 4
        assert sum(c) == total and len(c) == 4 * N // 3 + 1
        assert sum((t - N)**2 * n for t, n in enumerate(c)) * 9 * (m - 1) == N**2 * total
        assert c[2*N//3:] == c[:2*N//3-1:-1]
        if m == 8:
            direct = Counter(sum(i * a for i, a in enumerate(p))
                             for p in permutations(range(1, m + 1)))
            assert direct == Counter(dict(enumerate(c)))
        a = [0.0] + [d * sum(c[d::d]) / total for d in range(1, N + 1)]
        w = extract(a)
        lam = mangoldt(N)
        assert all(isclose(x, y, abs_tol=1e-12) for x, y in zip(extract([1.0]*(N+1)), lam))
        if m == 12:
            assert isclose(w[4], (1 - (20/924)**2)*log(2), abs_tol=1e-13)
        j = 3
        x = Fraction(N, j)
        grid = []
        for i in range(501):
            s = Fraction(i, 500)
            lo, hi = x * (1 - s/j), x * (1 + s/j)
            indices = range(int(lo) + 1, int(hi) + 1)
            factor = j*j / (N*log(x))
            raw = factor * fsum(w[n] for n in indices)
            centered = factor * fsum(w[n] - lam[n] for n in indices)
            target = heat(j/(3*sqrt(m)), float(s))
            grid.append((float(s), raw, centered, target))
            if i not in (125, 375):
                continue
            def edge(z):
                return heat(float(z)/(3*sqrt(m-1)), float(z))
            prediction = (edge(N/lo) - edge(N/hi))/2
            rows.append(f'{m} & ${s}$ & {int(lo)+1}--{int(hi)} & ${raw:.5f}$ & ${centered:.5f}$ & ${prediction:.5f}$' + r' \\')
        def rmse(column):
            return sqrt(fsum((row[column]-row[3])**2 for row in grid)/len(grid))
        errors.append(f'{m} & ${j/sqrt(m):.4f}$ & ${rmse(1):.5f}$ & ${rmse(2):.5f}$' + r' \\')
        if m == 16:
            lines = []
            for column, style in enumerate(('rustplot', 'tealplot', 'blueplot'), 1):
                coords = '\n'.join(f'({row[0]:.3f},{row[column]:.7f})' for row in grid)
                lines.append(r'\draw[' + style + '] plot coordinates {\n' + coords + '\n};')
            (ROOT / 'finite.tex').write_text('\n'.join(lines) + '\n')
            print('Finite panel range:', min(min(r[1:]) for r in grid), max(max(r[1:]) for r in grid))
    (ROOT / 'errors.tex').write_text('\n'.join(errors) + '\n')
    print('\n'.join(errors))
    (ROOT / 'sample.tex').write_text('\n'.join(rows) + '\n')
    print('\n'.join(rows))


def curves(name, xmin, xmax, functions):
    lines = []
    for style, fun in functions:
        points = []
        for i in range(501):
            x = xmin + (xmax-xmin)*i/500
            points.append(f'({x:.5f},{fun(x):.7f})')
        lines.append(r'\draw[' + style + '] plot coordinates {\n' + '\n'.join(points) + '\n};')
    (ROOT / name).write_text('\n'.join(lines) + '\n')


if __name__ == '__main__':
    table()
    styles = ('tealplot', 'blueplot', 'rustplot')
    curves('heat.tex', 0, 1, [(style, lambda s, t=t: heat(sqrt(2*t), s))
                              for style, t in zip(styles, TIMES)])
    curves('boundary.tex', -5, 5, [(style, lambda z, b=b: 0.5*(erf((z+b)/sqrt(2)) + erf((z-b)/sqrt(2))))
                                    for style, b in zip(styles, (0, 1.5, 3))])
    for t in TIMES:
        v = sqrt(2*t)
        assert abs(heat(v, 0.25) + heat(v, 0.75)) < 1e-13
        assert all(abs(heat(v, s)) < 1e-13 for s in (0, 0.5, 1))
        assert all(heat(v, i/500) > 0 for i in range(1, 250))
    print('Exact permutation checks and heat symmetries passed.')
