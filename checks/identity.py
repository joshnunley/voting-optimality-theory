"""Checks for voting by similarity. Uses only the standard library."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, exp, fsum, pi, prod, sqrt
from statistics import NormalDist


def exchange():
    # Tables and the common shock depend on one state. No independent rows.
    population = [(0, 1), (0, 2), (2, 1), (0, 1), (1, 0), (1, 1)]
    labels = list(permutations(range(3)))
    base, weights = 0, [0, 0]
    realized = [0] * len(population)
    for s, order, other in product([-1, 1], labels, labels):
        common = [s, 2, 0]
        a = [[2 * s, -2, 3], [0, s, -2], [2, 0, -s]]
        b = [[s, 2, -1], [-1, -2 * s, 1], [3, -s, 0]]
        f = [a[z] for z in order]
        g = [b[z] for z in other]

        def utility(who, x, common=common, f=f, g=g):
            i, j = who
            return common[x] + f[i][x] + g[j][x]

        def winner(who, utility=utility):
            return max(range(3), key=lambda choice: utility(who, choice))

        x = winner((0, 0))
        base += utility((1, 1), x)
        for h, table in enumerate([f, g]):
            weights[h] += table[0][x] - table[1][x]
        for j, nominee in enumerate(population):
            y = winner(nominee)
            realized[j] += sum(utility(who, y) for who in population)
    assert min(weights) > 0
    for j, nominee in enumerate(population):
        total = sum(
            base + sum(w for w, a, b in zip(weights, who, nominee) if a == b)
            for who in population
        )
        assert realized[j] == total
    print(
        "Exchangeable tables, baseline and weights",
        [F(x, 72) for x in [base, *weights]],
    )


def moments():
    # Exhaust the perception signs and every subset of traits through degree four.
    p, rates = 4, [F(0), F(1, 3), F(4, 5), F(1)]
    signs = list(product((-1, 1), repeat=p))
    sets = [list(combinations(range(p), k)) for k in range(p + 1)]
    noise = {
        z: sum(prod((1 + a * r) / 2 for a in z) for r in rates) / len(rates)
        for z in signs
    }
    m = [sum(r**j for r in rates) / len(rates) for j in range(p + 1)]
    count = 0
    for t in signs:
        q = [F(sum(prod(t[i] for i in s) for s in block), len(block)) for block in sets]
        for k, block in enumerate(sets):
            actual = sum(
                prob
                for z, prob in noise.items()
                for s in block
                if all(t[i] == z[i] for i in s)
            ) / len(block)
            predicted = sum(comb(k, j) * m[j] * q[j] for j in range(k + 1)) / 2**k
            assert predicted == actual
            count += 1
    print(count, "exact checks of moment expansion")


def ranking(c):
    phi = NormalDist().cdf
    scale = sqrt(2 * pi)
    grid = [(i / 500, phi(i / 500)) for i in range(-5000, 5001)]
    z = [
        c
        * comb(c - 1, j - 1)
        / (500 * scale)
        * fsum(x * exp(-x * x / 2) * (1 - u) ** (j - 1) * u ** (c - j) for x, u in grid)
        for j in range(1, c + 1)
    ]
    v = [(c + 1) / 2 - j for j in range(1, c + 1)]
    assert abs(sum(z)) < 1e-12
    full = sqrt(sum(x * x for x in z) / (c - 1))
    borda = sum(x * y for x, y in zip(v, z)) / sqrt((c - 1) * sum(x * x for x in v))
    print(c, "nominees", round(full, 7), round(borda, 7))
    return round(full, 4), round(borda, 4)


if __name__ == "__main__":
    exchange()
    moments()
    assert ranking(3) == (0.8463, 0.8463)
    assert ranking(5) == (0.8937, 0.8921)
    assert ranking(10) == (0.9377, 0.9317)
