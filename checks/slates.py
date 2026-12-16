"""Check many-alternative bounds and evaluate the Borda comparison (standard library)."""

import csv
from fractions import Fraction as Q
from itertools import product
from math import exp, log
from pathlib import Path


def bisect(f, a, b):
    """Increasing continuous function with root bracketed by a and b."""
    for _ in range(80):
        mid = (a + b) / 2
        if f(mid) < 0:
            a = mid
        else:
            b = mid
    return (a + b) / 2


def kl(t, q):
    return t * log(t / q) + ((1 - t) * log((1 - t) / (1 - q)) if t < 1 else 0)


def borda(h):
    """Asymptotic MMR and optimal leader probability for zero rate floor."""
    if h == 0:
        return 0.0, 1.0
    if h >= log(2):
        return 0.5, 0.0
    t = bisect(lambda t: kl(t, 0.5) - h, 0.5, 1.0)
    weight = 4 * (t - 0.5) / log(t / (1 - t)) if t < 1 else 0.0
    return t - 0.5, weight


def envelope(h):
    """Maximize t-q subject to kl(t,q) <= h by concavity in q."""
    if h == 0:
        return 0.0, 0.5, 0.5

    def value(q):
        if q == 0:
            return 0.0
        if q >= exp(-h):
            return 1 - q
        return bisect(lambda t: kl(t, q) - h, q, 1.0) - q

    a, b = 0.0, exp(-h)
    for _ in range(65):
        left = (2 * a + b) / 3
        right = (a + 2 * b) / 3
        if value(left) < value(right):
            a = left
        else:
            b = right
    q = (a + b) / 2
    return value(q), q + value(q), q


def verify_arrangements():
    for n in range(1, 10):
        for d in range(2 * n + 5, 2 * n + 25):
            k = n * (d - 1) - 1
            size = 1 + k * d**n
            p = Q(1, d)
            assert (size - 1) * p ** (n + 1) + (n + 1) * p == n
            a = 1 / (1 + (size - 1) * p**n)
            assert a == p / (n * (1 - p))
            assert (1 - p) * (1 - a) == 1 - Q(n + 1, n * d)
            assert (n + 2) * p + a + 1 / (4 * (1 - p)) <= 1 - Q(1, 24)
            for r in (Q(0), Q(1, 4), Q(3, 4), Q(99, 100)):
                beta = (r / (1 - r) + (n + 2) * p) / (1 - p)
                assert beta / n >= a
    # Enumerate every possible digit outcome against the vector labels.
    for n in (1, 2, 3):
        d = 2 * n + 5
        k = n * (d - 1) - 1
        words = list(product(range(d), repeat=n))
        choices = [
            {
                digit: {pos for pos, word in enumerate(words) if word[i] == digit}
                for digit in range(d)
            }
            for i in range(n)
        ]
        for vote in words:
            sets = [choices[i][digit] for i, digit in enumerate(vote)]
            assert all(len(row) == d ** (n - 1) for row in sets)
            full = set.intersection(*sets)
            assert len(full) * k == k
            # Count the reported welfare at every possible score level.
            # k equivalent copies per vector plus one designated option.
            totals = [sum(j in row for row in sets) for j in range(len(words))]
            assert sum(totals) == n * d ** (n - 1)
            assert 1 + k * totals.count(n) == k + 1
    # Remaining Borda positions for a triple of voters.
    for a in range(1, 200):
        size = 2 * a + 1
        last = [3 * a - j - (j + a) % size for j in range(size)]
        assert sorted(last) == list(range(size))


def main():
    verify_arrangements()
    out = Path(__file__).resolve().parents[1] / "results" / "slates.csv"
    with out.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "log2_M_over_n",
                "best",
                "leader_weight",
                "leader_only",
                "argmax_t",
                "argmax_q",
            ]
        )
        grid = sorted(
            [i / 50 for i in range(151)]
            + [1 - 10 ** (-j / 10) for j in range(18, 111)]
            + [10 ** (-j / 10) for j in range(18, 41)]
        )
        for j in grid:
            h = j * log(2)
            value, prob = borda(h)
            plain, t, q = envelope(h)
            assert 0 <= prob <= 1 + 1.0e-8 and plain >= value - 1.0e-8
            if j:
                assert t > 0.5 and q < 0.5 and abs(kl(t, q) - h) < 1.0e-8
                # Check the tangent bound independently on a grid of the lower coordinate.
                for i in range(1, 100):
                    y = i / 100.0
                    top = (
                        1
                        if y >= exp(-h)
                        else bisect(lambda z, y=y, h=h: kl(z, y) - h, y, 1.0)
                    )
                    assert top - prob * y - (1 - prob) * 0.5 <= value + 1.0e-10
                    assert top - y <= plain + 1.0e-9
            w.writerow([j, value, prob, plain, t, q])
    print("Verified 180 designs, 199 triples and 267 points on the Borda curves.")


if __name__ == "__main__":
    main()
