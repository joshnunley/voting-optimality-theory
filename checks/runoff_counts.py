"""Recompute the runoff comparisons from public pair counts, using rational arithmetic."""

import csv
from collections import defaultdict
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / "results"
KEYS = ("year", "levels", "sample", "label")
H = Q(1, 2)


def read(name):
    with (RESULTS / f"runoffs-{name}.csv").open(encoding="utf8") as file:
        return list(csv.DictReader(file))


def mean(values):
    return sum(values) / len(values)


def close(x, y):
    assert abs(float(x) - float(y)) < 1e-10, (x, y)


def calc(row):
    n, y, h, e, g, b, s = [
        int(row[k])
        for k in ("n", "wins", "higher", "equal", "wins_equal", "flips", "imbalance")
    ]
    assert (
        0 <= g <= e <= n and 0 <= h <= n - e and 0 <= b <= n - e and 0 <= y - g <= n - e
    )
    assert abs(2 * h + e - n) <= s <= n - e and (n - e - s) % 2 == 0
    assert abs(h - y + g) <= b and (h - y + g + b) % 2 == 0
    strict = Q(h, n - e) if n > e else H
    individual = (b + e * H**2) / n
    target = Q(y, n)
    u = (h + e * H) / n
    base = (u - target) ** 2
    tie = (e * H - g) / n
    shift = H + Q(3, 4) * (strict - H)
    return {
        "individual": individual,
        "mean": base,
        "product": (n * base - individual) / (n - 1),
        "tie_error": tie**2,
        "strict_error": (u - target - tie) ** 2,
        "ties": Q(e, n),
        "strict": Q(b, n),
        "split": base,
        "context": ((h + e * shift) / n - target) ** 2,
        "only_strict": (strict - target) ** 2,
        "bound": max(0, abs(target - H) - s * H / n) ** 2,
        "broad": max(0, abs(target - H) - (n - e) * H / n) ** 2,
        "individual_context": (b + (e - g) * shift**2 + g * (1 - shift) ** 2) / n,
        "unreachable": int(2 * abs(y - n * H) > n - e),
        "wrong": 0
        if (target - H) * (u - H) > 0 or target == H
        else (H if u == H else 1),
    }


def scale(rows, separate=False):
    err = []
    for r in rows:
        n = int(r["ballots" if separate else "n"])
        a, b, z = [int(r[x]) for x in ("higher", "equal", "approved_both")]
        y = Q(int(r["wins"]), int(r["answers"]) if separate else n)
        p, q = Q(a + z, n), Q(n - a - b + z, n)
        assert 0 <= z <= b
        u = H + (p - q) / 2
        v = Q(a, n - b) if b < n else H
        odds = p * (1 - q) / (p + q - 2 * p * q)
        ratio = p / (p + q)
        combined = (u + 3 * v) / 4
        table = max(0, abs(y - H) - abs(u - H))
        loose = max(0, abs(y - H) - Q(n - b, 2 * n))
        err.append(
            [(t - y) ** 2 for t in (u, v, combined, ratio, odds, (u + 3 * odds) / 4)]
            + [table**2, loose**2]
        )
    return [sqrt(mean(list(c))) for c in zip(*err)]


def deletion_checks(data, year, pairs):
    """Each deletion removes only pairs involving that candidate."""
    for field in ("split", "only_strict", "bound", "broad"):
        wins = sum(r["context"] < r[field] for r in pairs)
        gaps = []
        for c in range(1, max(int(row["second"]) for row in data) + 1):
            keep = [
                p
                for row, p in zip(data, pairs)
                if str(c) not in (row["first"], row["second"])
            ]
            first = mean([p[field] for p in keep])
            second = mean([p["context"] for p in keep])
            gaps.append(100 * (sqrt(first) - sqrt(second)))
        if field == "bound":
            assert min(gaps) > 0
        print(
            year,
            field,
            "pairs improved",
            wins,
            "deletion range",
            round(min(gaps), 3),
            round(max(gaps), 3),
            "exceptions",
            [i + 1 for i, g in enumerate(gaps) if g <= 0],
        )


def verify():
    def key(r):
        return tuple(r[k] for k in KEYS)

    groups = defaultdict(list)
    for r in read("pairs"):
        groups[key(r)].append(r)
    assert len(groups) == len(read("summary")) == 34
    losses = {}
    for row in read("summary"):
        k = key(row)
        yr, _levels, sample, label = k
        data = groups[k]
        assert (
            len(data)
            == len({(r["first"], r["second"]) for r in data})
            == (55 if yr == "2017" else 66)
        )
        assert sum(int(r["n"]) for r in data) == int(row["n"])
        pairs = [calc(r) for r in data]
        agg = {}
        for col in pairs[0]:
            v = [r[col] for r in pairs]
            agg[col] = sum(v) if col in ("wrong", "unreachable") else mean(v)
            close(
                row[col],
                sqrt(agg[col])
                if col
                in (
                    "split",
                    "context",
                    "only_strict",
                    "bound",
                    "broad",
                    "individual_context",
                )
                else agg[col],
            )
        if sample == "main" or sample.startswith("new_"):
            assert agg["context"] < agg["bound"] <= agg["mean"]
        if label == "approval":
            assert agg["context"] < agg["broad"]
            if sample.endswith("main"):
                deletion_checks(data, yr, pairs)
                print(yr, "Approval", *[round(100 * x, 3) for x in scale(data)])
        losses[k] = agg
    for mode, expected in [("main", [2, 1, 3, 2]), ("complete", [2, 2, 4, 2])]:
        for (yr, k), size in zip(
            [("2017", "3"), ("2017", "4"), ("2022", "3"), ("2022", "4")], expected
        ):
            a, b = (losses[yr, k, mode, j] for j in ("negative", "zero"))
            for term in ("mean", "product"):
                diff = b[term] - a[term]
                start = b["individual"] - a["individual"]
                assert diff > 0 and start + (size - 1) * diff > 0
                assert size == 1 or start + (size - 2) * diff < 0
            if mode == "main":
                assert a["wrong"] > b["wrong"]
    for row in read("transfer"):
        data = [r for r in read("separate") if r["year"] == row["year"]]
        assert sum(int(r["answers"]) for r in data) == int(row["answers"])
        v = scale(data, True)
        for j, col in zip(
            (0, 1, 2, 6, 7), ("split", "only_strict", "context", "bound", "broad")
        ):
            close(v[j], row[col])
        print(row["year"], "separate", *[round(100 * x, 3) for x in v])
    print(
        "34 ballot samples verified. Both group-size comparisons hold at every larger size."
    )


if __name__ == "__main__":
    verify()
