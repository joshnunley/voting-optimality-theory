"""Bounds for unrestricted scores and exact rational covers for approval sets."""

import csv
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor, prod
from pathlib import Path
from random import Random

getcontext().prec = 150


def decimal(q):
    return D(q.numerator) / D(q.denominator)


def root(x, n):
    return D(x) ** (D(1) / n)


def bound(n, j):
    # Solve k ((k+n+1)/n)^n = J. Keep the real solution and
    # both adjacent integers even if the optimizer uses a single one.
    lo, hi = D(0), D(j)
    for _ in range(1050):
        t = (lo + hi) / 2
        if t * ((t + n + 1) / n) ** n < j:
            lo = t
        else:
            hi = t
    p = n / (hi + n + 1)
    k = int(hi)
    if (k + 1) * (k + 2 + n) ** n == j * n**n:
        k += 1
    gamma = D(n + 1) / n

    def z(l):
        return D(1) / (l + 1)

    def b(l):
        return l / root((l + 1) ** n, n + 1)

    slope = (z(k) - z(k + 1)) / (b(k + 1) - b(k))
    u = (j * (slope / gamma) ** n - b(k)) / (b(k + 1) - b(k))
    u = min(D(1), max(D(0), u))
    base = (1 - u) * b(k) + u * b(k + 1)
    h = gamma * root(base / j, n)
    cost = (1 - u) * z(k) + u * z(k + 1) + base * root(base / j, n)
    debit = base * root(base / j, n) / n
    level = cost + debit
    assert abs(min(z(l) + h * b(l) for l in range(max(0, k - 3), k + 5)) - level) < D(
        "1e-110"
    )
    pure = min(z(l) * (1 + l * root(D(l) / j, n)) for l in (k, k + 1))
    return k, u, p, cost, pure, h, level


def cover(n, l, volume, count):
    """Compressed cover. Each yielded pair has multiplicity and side measures."""
    x = root(decimal(l * volume / count), n)
    a = max(1, int(root(l, n + 2)))
    while (a + 1) ** (n + 2) <= l:
        a += 1
    while a ** (n + 2) > l:
        a -= 1
    m = l // (a**n) - 1
    d = l - m * a**n
    lengths = (volume,) + (Q(1),) * (n - 1)
    dims = []
    for rounding in [floor, ceil]:
        dims.append(tuple(rounding(a * decimal(y) / x) for y in lengths))
    low, high = [prod(size) for size in dims]
    assert min(dims[0]) >= a
    wanted = Q(m * a**n * count, l)
    assert m * low <= wanted <= m * high
    large = round((wanted - m * low) / (high - low)) if high > low else 0
    left = count
    for size, copies in zip(dims, (m - large, large)):
        if copies:
            number = copies * prod(size)
            yield number, tuple(a * y / z for y, z in zip(lengths, size))
            left -= number
    width = floor(1 / x)
    strips = width ** (n - 1)
    small, extra = divmod(left, d)
    for layer_size, layers in [(small, d - extra), (small + 1, extra)]:
        if not layers:
            continue
        columns, rem = divmod(layer_size, strips)
        assert columns > 0
        for pieces, total in [(columns, strips - rem), (columns + 1, rem)]:
            if total:
                yield (
                    layers * total * pieces,
                    (volume / pieces,) + (Q(1, width),) * (n - 1),
                )


def verify_design(n, k):
    # Center k* as close as possible to k+1/2 with integer J.
    mid = Q(2 * k + 1, 2)
    j = round(mid * ((mid + n + 1) / n) ** n)
    low, u, p, minimum, pure, _h, level = bound(n, j)
    assert low == k and 0 < u < 1
    assert level <= 1 / D(4 * n + 2)
    rate = Q(u).limit_denominator(10**32)
    b0 = D(k) / root((k + 1) ** n, n + 1)
    b1 = D(k + 1) / root((k + 2) ** n, n + 1)
    v = decimal(rate)
    count1 = round(j * v * b1 / ((1 - v) * b0 + v * b1))
    cost = Q(0)
    min_mean, max_mean = 1, 0
    for l, size, count in [(k, 1 - rate, j - count1), (k + 1, rate, count1)]:
        boxes = list(cover(n, l, size, count))
        assert sum(how for how, _ in boxes) == count
        assert sum(how * prod(sides) for how, sides in boxes) == size * l
        cost += size / (l + 1)
        for how, sides in boxes:
            mean = sum(sides) / n
            min_mean = min(min_mean, mean)
            max_mean = max(max_mean, mean)
            cost += Q(how, l + 1) * prod(sides) * mean
    # Sufficient for the posterior comparison with every nonunanimous name.
    assert (1 + (k + 1) * min_mean) / (k + 2) > max_mean
    assert decimal(cost) >= minimum - D("1e-110")
    # Exact comparison with each integer optimum, radical removed.
    better = all((cost * (l + 1) - 1) ** n * j < l ** (n + 1) for l in (k, k + 1))
    assert better == (decimal(cost) < pure)
    return [
        n,
        j + 1,
        k,
        float(u),
        float(p),
        str(1 - minimum),
        str(1 - decimal(cost)),
        float((pure - minimum) / p**3),
        float((decimal(cost) - minimum) / p**3),
        int(better),
    ]


def test_cyclic():
    cases = 0
    for n in range(1, 5):
        for a in (1, 2, 3):
            dims = tuple(a + i + 1 for i in range(n))
            digits = list(product(*(range(d) for d in dims)))
            for z in digits:
                active = sum(
                    all((zi - vi) % d < a for zi, vi, d in zip(z, v, dims))
                    for v in digits
                )
                assert active == a**n
                cases += 1
    print(cases, "covered cells")


def lottery(t, lam, h, level, n):
    c = 2 * level
    alpha = n / (n + 1)

    def inverse(y):
        if y <= 0:
            return 0
        if h * (y / (1 - c)) ** alpha >= c * (y / (1 - c)):
            return y / (1 - c)
        lo, hi = y, y / (1 - c)
        for _ in range(50):
            x = (lo + hi) / 2
            if x - h * x**alpha < y:
                lo = x
            else:
                hi = x
        return (lo + hi) / 2

    a = lam + n * c
    hi = a * max(t)
    lo = hi - 1
    for _ in range(55):
        w = (hi + lo) / 2
        if sum(inverse(a * y - w) for y in t) > 1:
            lo = w
        else:
            hi = w
    # All other names have zero total and are below the cutoff.
    assert hi > 0
    return [inverse(a * y - hi) for y in t]


def check_lotteries():
    trials = 0
    rng = Random(147933)
    for n in (1, 2, 3, 5, 9):
        k = 60 * n
        j = round((k + 0.4) * ((k + 0.4 + n + 1) / n) ** n)
        _, _, _, _, _, h, level = bound(n, j)
        h, level = float(h), float(level)
        assert level < 1 / (4 * n + 2)
        c = 2 * level
        for lam in (0, 0.25, 2, 10):
            for _ in range(5):
                t = [0.5 + rng.random() / 2 for _ in range(48)]
                weights = lottery(t, lam, h, level, n)
                assert abs(sum(weights) - 1) < 1e-11
                functions = [min(c * x, h * x ** (n / (n + 1))) for x in weights]
                assert (
                    sum(x * x + (1 - x) * y for x, y in zip(weights, functions))
                    >= level - 1e-11
                )
                pairs = list(zip(weights, functions, t))
                shift = sum(
                    x * ((lam + n * c) * score - x + f) for x, f, score in pairs
                )
                assert (
                    max((lam + n * c) * score - x + f - shift for x, f, score in pairs)
                    < 1e-11
                )
                trials += 1
    print(trials, "score lotteries")


def small_design():
    """A two-voter election. Integrate every pair of draws, using exact fractions."""
    n, j = 2, 146
    v = Q(6139, 14025)
    grid = [(1 - v, 3, 2, 8, 10), (v, 1, 7, 2, 33)]
    assert sum(rows * cols for _, _, _, rows, cols in grid) == j
    all_means = [(s * a / rows + Q(b, cols)) / 2 for s, a, b, rows, cols in grid]
    cost = Q(0)
    for idx, (s, a, b, rows, cols) in enumerate(grid):
        for i, h in product(range(rows), range(cols)):
            # Every other grid is ruled out by voter one.
            l = sum(
                (i - u) % rows < a and (h - w) % cols < b
                for u, w in product(range(rows), range(cols))
            )
            assert l == 6 + idx
            conditional = (1 + l * all_means[idx]) / (1 + l)
            assert conditional > max(all_means)
            cost += s * conditional / (rows * cols)
    assert cost == Q(164104379, 518364000)
    assert all(
        cost * (l + 1) <= 1 or j * (cost * (l + 1) - 1) ** 2 < l**3
        for l in range(j + 1)
    )
    k, _, _, minimum, pure, _, _ = bound(n, j)
    assert k == 6 and minimum < decimal(cost) < pure and minimum < D(1) / 3
    print("small example", float(1 - decimal(cost)), float(1 - minimum))


def main():
    small_design()
    path = Path(__file__).resolve().parents[1] / "results" / "unanimity.csv"
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "voters",
                "options",
                "lower_count",
                "upper_probability",
                "p",
                "upper_loss",
                "lower_loss",
                "fixed_excess_scaled",
                "cover_excess_scaled",
                "beats_fixed",
            ]
        )
        for n in range(1, 6):
            for k in [
                300,
                1000,
                10000,
                100000,
                300000,
                10**6,
                10**8,
                10**10,
                10**15,
                10**20,
                10**25,
            ]:
                row = verify_design(n, k)
                writer.writerow(row)
                print(n, k, *row[-3:], flush=True)
    test_cyclic()
    check_lotteries()


if __name__ == "__main__":
    main()
