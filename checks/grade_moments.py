"""Exact group-size comparisons from the released integer Gram matrices."""

import csv
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def multiply(a, b):
    terms = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            terms[i + j] += x * y
    return terms


def polynomial(a, b):
    """Coefficients in increasing powers of t of det(A+t B)."""
    d = len(a)
    result = [0] * (d + 1)
    for order in permutations(range(d)):
        inversions = sum(j > l for i, j in enumerate(order) for l in order[i + 1 :])
        term = [(-1) ** inversions]
        for i, j in enumerate(order):
            term = multiply(term, [a[i][j], b[i][j]])
        result = [x + y for x, y in zip(result, term)]
    return result


def at(poly, t):
    return sum(x * t**j for j, x in enumerate(poly))


def parts(row):
    k = int(row["levels"])

    def parse(field):
        z = list(map(int, row[field].split()))
        assert len(z) == k * k
        return [z[i : i + k] for i in range(0, k * k, k)]

    m, b = parse("single"), parse("population")
    for matrix in (m, b):
        assert matrix == list(map(list, zip(*matrix)))
        for j in range(1, k + 1):
            minor = [line[:j] for line in matrix[:j]]
            assert polynomial(minor, minor)[0] > 0

    def cramer(matrix, j):
        return [
            [line[-1] if i == j else value for i, value in enumerate(line[:-1])]
            for line in matrix[:-1]
        ]

    nums = [polynomial(cramer(m, j), cramer(b, j)) for j in range(k - 1)]
    denom = polynomial(cramer(m, None), cramer(b, None))
    assert min(denom) > 0
    return polynomial(m, b), denom, nums


def verify():
    def groups(name):
        with (ROOT / "results" / f"grades-{name}.csv").open() as f:
            return list(csv.DictReader(f))

    by = {}
    for row in groups("moments"):
        key = tuple(row[k] for k in ("year", "levels", "mode"))
        by.setdefault(key, {})[row["label"]] = row
    assert len(by) == 8
    for key, pair in by.items():
        a, b, s = parts(pair["negative"])
        c, d, r = parts(pair["zero"])
        P = [x - y for x, y in zip(multiply(c, b), multiply(a, d))]
        signs = "".join("+" if v > 0 else "-" for v in P if v)
        assert signs[0] == "-" and signs[-1] == "+" and "+-" not in signs
        assert all(min(poly) > 0 for poly in s)
        first = next(j for j in range(2, 100) if at(P, j - 1) > 0)
        N = int(pair["negative"]["n"])
        assert pair["negative"]["n"] == pair["zero"]["n"]

        def no_replacement(j, N=N):
            return Q(N * (j - 1), N - j)

        assert at(P, no_replacement(first)) > 0
        for j in range(1, first):
            assert at(P, no_replacement(j)) < 0
            assert all(
                at(poly, no_replacement(j)) > 0 and at(poly, j - 1) > 0 for poly in r
            )
        print(*key, signs, "first size favoring the negative scale:", first)


if __name__ == "__main__":
    verify()
