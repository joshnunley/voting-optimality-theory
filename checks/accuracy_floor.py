"""Check the weak- and strong-signal regret constants on two overlapping triangles."""

import csv
from math import erfc, sqrt
from pathlib import Path

import numpy as np
from graph_scores import posterior, signs

OPTIONS = signs(4, [(0, 1), (1, 2), (2, 0), (1, 3), (0, 3)])
THETA = OPTIONS[0]
GAPS = np.linalg.norm(OPTIONS[1:] - THETA, axis=1)
DELTA = GAPS.min()
NEIGHBORS = int((GAPS == DELTA).sum())
N = 600000
BATCH = 10000


def normal_draws(rng, a):
    # By sign symmetry, fix the favorite. For rare errors draw near every
    # bisector and divide by the exact proposal density relative to N(0,I).
    z = rng.standard_normal((BATCH, len(THETA)))
    if a < 1:
        return z, np.ones(BATCH)
    shifts = 0.5 * a * (OPTIONS - THETA)
    z += shifts[rng.integers(len(shifts), size=BATCH)]
    tilts = z @ shifts.T - (shifts**2).sum(axis=1) / 2
    return z, 1.0 / np.exp(tilts).mean(axis=1)


def draws(rng, a):
    for _ in range(N // BATCH):
        z, weights = normal_draws(rng, a)
        u = a * THETA + z
        mean = posterior(u, OPTIONS, 1, a)
        totals = u @ OPTIONS.T
        for c in [0.0, 0.5]:
            chosen = (c * totals + (1 - c) * a * (mean @ OPTIONS.T)).argmax(axis=1)
            informed = (a * THETA + c * z) @ OPTIONS.T
            indices = np.arange(BATCH), chosen
            loss = weights * (informed.max(axis=1) - informed[indices])
            one = weights * (totals.max(axis=1) - totals[indices])
            yield c, loss, one, weights


def main():
    rng = np.random.default_rng(216843)
    width = np.mean(
        [
            (rng.standard_normal((BATCH, len(THETA))) @ OPTIONS.T).max(axis=1).mean()
            for _ in range(100)
        ]
    )
    print("width, distance, neighbors", width, DELTA, NEIGHBORS)
    path = Path(__file__).resolve().parents[1] / "results" / "accuracy-floor.csv"
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "signal",
                "floor",
                "draws",
                "regret",
                "se",
                "leading",
                "ratio",
                "at_one",
                "weight_mean",
            ]
        )
        for a in (0.04, 0.01, 2.0, 3.0, 4.0):
            runs = list(draws(rng, a))
            for c in [0.0, 0.5]:
                loss, one, weights = (
                    np.concatenate(v) for v in zip(*(r[1:] for r in runs if r[0] == c))
                )
                if a < 1:
                    leading = (
                        a * len(THETA)
                        if c == 0
                        else width * (1 - c) ** 2 * a**2 / (2 * c)
                    )
                else:
                    p = NEIGHBORS * 0.5 * erfc(a * DELTA / (2 * sqrt(2)))
                    leading = (1 - c) * a * DELTA**2 * p / 2
                assert len(loss) == N and one.mean() < loss.mean()
                row = (
                    a,
                    c,
                    N,
                    loss.mean(),
                    loss.std(ddof=1) / sqrt(N),
                    leading,
                    loss.mean() / leading,
                    one.mean(),
                    weights.mean(),
                )
                print(*row, flush=True)
                w.writerow(row)


if __name__ == "__main__":
    main()
