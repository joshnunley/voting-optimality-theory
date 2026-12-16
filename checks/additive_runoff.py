"""Exact finite checks for notes/additive-runoff.md. Python standard library."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product


def excess(t, d):
    w = t * (1 - t)
    return (d**2 - 1) * w**2 / (d + (d - 1) ** 2 * w)


def value(x, y):
    return x * y / (x + y)


def minimax(histories):
    """Minimize the envelope of the two affine row losses per history.

    To guarantee excess e each history requires
    1-(V+e)/x <= p <= (V+e)/y. Test every lower/upper pair.
    """
    lower = [(x, value(x, y)) for x, y in histories if x]
    upper = [(y, value(x, y)) for x, y in histories if y]
    return max(
        ((x * y - y * v - x * w) / (x + y) for x, v in lower for y, w in upper),
        default=F(0),
    )


def check_partial_orders():
    # All subsets of a fixed total order cover all finite DAGs up to relabeling.
    # Allocate the unit over every upper set, the extremal compatible utilities.
    m = 5
    edges = [(a, b) for a in range(m) for b in range(a + 1, m)]
    for bits in product((0, 1), repeat=len(edges)):
        above = [{i} for i in range(m)]
        pairs = [e for e, take in zip(edges, bits) if take]
        for a, b in pairs:
            above[b].update(above[a])
        sets = [
            {i for i, take in enumerate(mask) if take}
            for mask in product((0, 1), repeat=m)
            if any(mask) and all(mask[a] >= mask[b] for a, b in pairs)
        ]
        for a in range(m):
            for weights in [(1, 1, 1, 1, 1), (3, 1, 0, 7, 2)]:
                total = sum(weights)
                best = max(
                    F(total * (a in u) - sum(weights[b] for b in u), total * len(u))
                    for u in sets
                )
                assert best == F(
                    total - sum(weights[b] for b in above[a]), total * len(above[a])
                )
    print("Upper-set formula verified on all 1024 ordered edge subsets.")


def check_prefixes():
    for m in range(2, 7):
        for k in range(1, m + 1):
            d = min(k + 1, m - 1)
            # For each recorded prefix and A>B, enumerate all full completions.
            rank = {}
            for order in permutations(range(m)):
                if order.index(0) < order.index(1):
                    key = order[:k]
                    rank[key] = min(rank.get(key, m), 1 + order.index(0))
            for prefix, r in rank.items():
                correction = (
                    F(1, prefix.index(0) + 1) - F(1, d) if 0 in prefix else F(0)
                )
                assert F(1, r) == F(1, d) + correction

    for d in range(1, 6):
        for n in range(1, 7):
            totals = [
                {
                    sum(F(1, r * n) for r in rs) + F(0)
                    for rs in combinations_with_replacement(range(1, d + 1), size)
                }
                for size in range(n + 1)
            ]
            for i in range(n + 1):
                t = F(i, n)
                s = 1 - t
                histories = list(product(totals[i], totals[n - i]))
                p = t - t * s / (d * t + s) + t * s / (t + d * s)
                assert max(value(x, y) for x, y in histories) == t * s
                assert max(
                    max(x * (1 - p), y * p) - value(x, y) for x, y in histories
                ) == excess(t, d)
                if d <= 4 and n <= 4:
                    assert minimax(histories) == excess(t, d)
    print(
        "Prefix and fixed-pair formulas verified through six candidates and six voters."
    )


def check_advancement():
    for m in range(3, 9):
        bound = F(m - 2, 4 * (3 * m - 2))
        largest = F(0)
        for n in range(1, 2 * m + 1):
            for i in range(n + 1):
                histories = []
                for a, b in product(range(i + 1), range(n - i + 1)):
                    # Exactly when the remaining votes fit among the other m-2 names.
                    if n - a - b <= (m - 2) * min(a, b):
                        x, y = F(i + a, 2 * n), F(n - i + b, 2 * n)
                        histories.append((x, y))
                worst = minimax(histories)
                assert worst <= bound
                largest = max(largest, worst)
                if n == 2 * (m - 1) and i == n // 2:
                    assert worst == bound
        assert largest == bound
    x, y = F(1, 2), F(3, 8)
    assert x / (x + y) == F(4, 7) and value(x, y) == F(3, 14)
    print(
        "Plurality advancement verified through eight candidates, including equality."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_partial_orders()
    check_prefixes()
    check_advancement()
