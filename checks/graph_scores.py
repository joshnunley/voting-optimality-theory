"""Compare linear and posterior tallies for common and personal edge preferences."""

import csv
from itertools import combinations, product
from pathlib import Path

import numpy as np


def signs(size, edges):
    assignments = np.array([(1, *u) for u in product((1, -1), repeat=size - 1)])
    return np.column_stack([assignments[:, i] * assignments[:, j] for i, j in edges])


def posterior(t, options, n, b):
    scores = (n * b * t) @ options.T
    w = np.exp(scores - scores.max(axis=1, keepdims=True))
    return (w / w.sum(axis=1, keepdims=True)) @ options


def compare(name, options, n, b, trials=100000, seed=11217):
    rng = np.random.default_rng(seed)
    d = options.shape[1]
    favorite = rng.integers(len(options), size=trials)
    # A common favorite uniform over distinct feature vectors. Observation noise has unit variance.
    t = b * options[favorite] + rng.standard_normal((trials, d)) / np.sqrt(n)
    h = b * posterior(t, options, n, b)
    totals = t @ options.T
    prior_score = h @ options.T
    row = np.arange(trials)
    score = totals.argmax(axis=1)

    def state(m):
        chosen = (m * totals + (1 - m) * prior_score).argmax(axis=1)
        loss0 = b * d - prior_score[row, chosen]
        loss1 = totals[row, score] - totals[row, chosen]
        return chosen, loss0, loss1

    # Optimize the empirical mixture using the derivative R1 - R0.
    lo, hi = 0.0, 1.0
    for _ in range(18):
        mid = (lo + hi) / 2
        _, u, v = state(mid)
        if u.mean() >= v.mean():
            hi = mid
        else:
            lo = mid
    mix = lo
    for m in sorted({0.0, 0.25, 0.5, 0.75, 1.0, mix}):
        winner, loss0, loss1 = state(m)
        gap = (1 - m) * (prior_score[row, winner] - prior_score[row, score]) - m * loss1
        assert gap.min() > -1.0e-10
        changed = (winner != score).sum()
        if name in ("cycle", "two_triangles") or m == 1:
            assert changed == 0
        else:
            assert changed > 0
        yield (
            name,
            n,
            b,
            trials,
            m,
            changed,
            gap.mean(),
            gap.std(ddof=1) / np.sqrt(trials),
            loss0.mean(),
            loss1.mean(),
            mix,
        )


def main():
    path = Path(__file__).resolve().parents[1] / "results" / "graph-scores.csv"
    cases = {
        "cycle": (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        "two_triangles": (5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]),
        "diamond": (4, [(0, 1), (1, 2), (1, 3), (0, 2), (0, 3)]),
        "complete": (5, list(combinations(range(5), 2))),
    }
    t = np.array([[0.29, 0.3, -0.6, 0.7, 0.8]])
    vertices = signs(*cases["diamond"])
    direction = (t + posterior(t, vertices, 2, 1)) / 2
    assert np.argmax(t @ vertices.T) == 4 and np.argmax(direction @ vertices.T) == 0
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "graph",
                "voters",
                "strength",
                "trials",
                "calibration",
                "changes",
                "mean_gain",
                "se",
                "regret_at_zero",
                "regret_at_one",
                "empirical_robust_calibration",
            ]
        )
        for j, (name, (size, edges)) in enumerate(cases.items()):
            vertices = signs(size, edges)
            for n in (2, 8, 32):
                for row in compare(name, vertices, n, 0.25, seed=2831 + 41 * j + n):
                    w.writerow(row)
                    if row[4] == 0.0:
                        print(*row)


if __name__ == "__main__":
    main()
