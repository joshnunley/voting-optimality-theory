"""Verify the paired grade and runoff results from aggregate integers alone."""

import csv
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "results"


def read(name):
    with (ROOT / f"grades-{name}.csv").open(encoding="utf8") as file:
        for row in csv.DictReader(file):
            key = tuple(row[k] for k in ("year", "levels", "mode", "label"))
            yield key, row


def dot(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


def parse(row, key):
    return list(map(Q, row[key].split()))


def close(x, y):
    assert abs(Q(x) - Q(y)) <= Q(1, 10**9)


def features(rows, k):
    return [
        [int(row[t]) for t in ("above_low", "above_second", "above_third")[: k - 1]]
        for row in rows
    ]


def verify():
    cohorts = defaultdict(list)
    for key, row in read("totals"):
        assert int(row["slot"]) == len(cohorts[key]) + 1
        cohorts[key].append(row)
    stats = dict(read("summary"))
    assert len(cohorts) == 16 and cohorts.keys() == stats.keys()
    values = {}
    for key, row in read("certificates"):
        tables = cohorts[key]
        n, k = int(row["n"]), int(key[1])
        A = features(tables, k)
        y = [int(r["opinion_total"]) for r in tables]
        assert all(0 <= b <= 100 * n for b in y)
        assert all(
            n >= max(a) and a == sorted(a, reverse=True) and min(a) >= 0 for a in A
        )
        name = row["class"]
        if name == "even":
            A = [[sum(a)] for a in A]
        elif name == "double":
            A = [[sum(a) + a[0]] for a in A]
        d, w = parse(row, "increments"), parse(row, "signed_lotteries")
        if name != "free":
            assert min(d) >= 0
        assert len(w) == len(A) and sum(w) == 0 and sum(map(abs, w)) == 2
        assert sum(v != 0 for v in w) <= len(d) + 2
        projections = [dot(w, col) for col in zip(*A)]
        assert max(projections) <= 0 and (name != "free" or min(projections) == 0)
        residual = [t - dot(a, d) for t, a in zip(y, A)]
        D = Q(row["value"])
        assert max(residual) - min(residual) == dot(w, y) == n * D
        close(stats[key][name], D)
        values[key, name] = D
    assert len(values) == 64

    tables = defaultdict(list)
    for key, row in read("pairs"):
        tables[key].append(row)
    joint = {}
    for key, row in read("joint"):
        n, k = int(row["n"]), int(key[1])
        theta = parse(row, "scores")
        assert len(theta) == k * (k - 1) // 2
        D = Q(row["exact"])
        close(row["value"], D)
        joint[key] = D
        obs = tables[key]
        base = cohorts[key]
        y = [int(r["opinion_total"]) for r in base]
        A = features(base, k)
        assert len(obs) == len(y) * (len(y) - 1) // 2
        w = [Q(z["weight"]) for z in obs]
        assert sum(map(abs, w)) == 1 and sum(v != 0 for v in w) <= len(theta) + 1
        M = [parse(z, "counts") for z in obs]
        targets = [int(z["contrast"]) for z in obs]
        for (i, j), z, r, t in zip(combinations(range(len(y)), 2), obs, M, targets):
            assert i + 1 == int(z["a"]) and j + 1 == int(z["b"])
            assert y[i] - y[j] == t
            assert all(x.denominator == 1 for x in r) and sum(map(abs, r)) <= n
            for l in range(k - 1):
                # The paired table contains the separate marginal contrasts.
                cut = [int(b <= l < a) for a in range(1, k) for b in range(a)]
                assert dot(r, cut) == A[i][l] - A[j][l]
        assert all(dot(w, col) == 0 for col in zip(*M))
        assert (
            max(abs(dot(r, theta) - t) for r, t in zip(M, targets))
            == dot(w, targets)
            == n * D
        )
        assert D <= values[key, "free"]
    assert len(joint) == 16

    # Intersect the exact open intervals for the common scale on each menu.
    intervals = {3: (Q(0), Q(1000)), 4: (Q(0), Q(1000))}
    for key, rows in cohorts.items():
        year, lev, mode, label = key
        if label != "negative":
            continue
        zero = year, lev, mode, "zero"
        k = int(lev)
        n = int(stats[key]["n"])
        assert stats[key]["n"] == stats[zero]["n"] and n == int(rows[0]["n"])
        y = [int(r["opinion_total"]) for r in rows]
        assert y == [int(r["opinion_total"]) for r in cohorts[zero]]
        z = [a[0] + sum(a) for a in features(rows, k)]
        c = 30 if k == 3 else 23
        err = [t - c * s for s, t in zip(z, y)]
        close(Q(max(err) - min(err), n), stats[key]["fixed"])
        assert max(err) - min(err) < n * joint[zero]
        lo, hi = intervals[k]
        for i, j in combinations(range(len(z)), 2):
            b, t = z[i] - z[j], y[i] - y[j]
            if not b:
                assert abs(t) < n * joint[zero]
                continue
            x1, x2 = sorted((t + s * n * joint[zero]) / b for s in (-1, 1))
            lo, hi = max(lo, x1), min(hi, x2)
        assert lo < c < hi
        intervals[k] = lo, hi
    print("Verified 64 point systems and 16 joint tables with exact dual witnesses.")
    for k, (lo, hi) in intervals.items():
        print(k, "levels, common scale interval", float(lo), float(hi))


if __name__ == "__main__":
    verify()
