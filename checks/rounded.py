"""Rounded shared scores. Exhaustive small designs and an adversarial ambiguity."""

import csv
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / "results"


def candidates(n):
    # For two main effects with all four types present, the intercept and
    # two sign columns determine the space up to sign flips and permutation.
    columns = np.array([(1, *x) for x in product((-1, 1), repeat=n - 1)])
    pairs = np.array(list(combinations(range(len(columns) - 1), 2)))
    x, y = columns[pairs[:, 0]], columns[pairs[:, 1]]
    ok = np.logical_and.reduce(
        [np.any((x == a) & (y == b), axis=1) for a, b in product((-1, 1), repeat=2)]
    )
    designs = np.stack((np.ones_like(x), x, y), axis=2)[ok]
    assert len(designs) * 8 == 4**n - 4 * 3**n + 6 * 2**n - 4
    fit = np.linalg.pinv(designs)
    proj = designs @ fit
    assert len(np.unique(np.round(proj.reshape(len(proj), -1), 9), axis=0)) == len(
        designs
    )
    # Keep one half of each symmetric projection matrix.
    high = np.triu_indices(n)
    matrix = proj[:, high[0], high[1]].copy()
    matrix[:, high[0] != high[1]] *= 2
    return designs, fit, matrix


def recover(n=8, trials=1200):
    rng = np.random.default_rng(4781206)
    designs, fit, matrix = candidates(n)
    print(f"{len(designs)} different sampled spaces at n={n}")
    high = np.triu_indices(n)
    row = np.arange(trials)
    m = 0.4
    labels = rng.integers(len(designs), size=trials)
    x = designs[labels]
    q = x.shape[2]
    for d in (1, 2, 3, 6):
        b = rng.standard_normal((trials, q, d))
        exact = x @ b
        scores = (1 - m) * b[:, 0, :] + m * exact.mean(axis=1)
        scores = np.column_stack((np.zeros(trials), scores))
        best = scores.max(axis=1)
        for bits in (0, 1, 2, 3, 4, 6, 8, 12, None):
            y = exact if bits is None else np.rint(exact * 2**bits) / 2**bits
            gram = y @ y.transpose(0, 2, 1)
            # Maximize retained energy. Strict recovery requires uniqueness.
            values = matrix @ gram[:, high[0], high[1]].T
            peak = values.max(axis=0)
            close = values >= peak - 1.0e-10
            ids = np.argmax(close, axis=0)
            unique = close.sum(axis=0) == 1
            strict = unique & (ids == labels)
            guess = fit[ids] @ y
            w = (1 - m) * guess[:, 0, :] + m * y.mean(axis=1)
            chosen = np.column_stack((np.zeros(trials), w)).argmax(axis=1)
            loss = best - scores[row, chosen]
            assert loss.min() >= -1.0e-10
            # On the true space the error must obey the least-squares bound.
            bound = np.linalg.norm(fit[labels][:, 0, :], axis=1)
            err = np.linalg.norm((y - exact).reshape(trials, -1), axis=1)
            upper = 2 * ((1 - m) * bound + m / np.sqrt(n)) * err
            assert np.all(loss[strict] <= upper[strict] + 1.0e-10)
            if bits is None:
                assert strict.all() and loss.max() < 1.0e-9
            yield (
                n,
                d,
                trials,
                "exact" if bits is None else bits,
                strict.sum(),
                (~unique).sum(),
                (ids == labels).sum(),
                (loss > 1.0e-10).sum(),
                loss.mean(),
                loss.std(ddof=1) / np.sqrt(trials),
            )


def ambiguity(repetitions=24):
    rng = np.random.default_rng(120771)
    for q in (8, 16, 32, 64, 128):
        n = 4 * q
        for trial in range(repetitions):
            xx = rng.choice([-1.0, 1.0], size=(n, q))
            xx[:, 0] = 1
            other = xx.copy()
            other[0, 1] *= -1
            sign = other[0, 1] - xx[0, 1]
            # Minimize max(abs(other[1:] @ w)) subject to other[0] @ w = 1.
            rows = np.vstack((other[1:], -other[1:]))
            res = linprog(
                np.r_[np.zeros(q), 1.0],
                A_ub=np.column_stack((rows, -np.ones(len(rows)))),
                b_ub=np.zeros(len(rows)),
                A_eq=np.r_[other[0], 0.0][None, :],
                b_eq=[1],
                bounds=(None, None),
                method="highs",
            )
            assert res.success
            w = res.x[:-1]
            changed = np.eye(q)
            changed[:, 1] -= sign * w
            s = np.linalg.svd(changed, compute_uv=False)
            gap = np.linalg.norm(other @ changed - xx, axis=1)
            assert gap[0] < 1.0e-8 and abs(gap.max() - 2 * res.fun) < 1.0e-8
            assert np.linalg.matrix_rank(xx[1:]) == q
            # The midpoint is consistent with both sets of ballots.
            yield (
                n,
                q,
                trial,
                res.fun,
                np.sqrt(q) * res.fun,
                np.linalg.norm(w),
                s[-1],
                s[0],
            )


def main():
    for name, header, data in (
        (
            "rounded",
            "voters contrasts runs fractional_bits unique_correct tied selected_correct wrong_winner mean_loss se",
            recover(),
        ),
        (
            "ambiguity",
            "voters terms trial max_error scaled_error norm_w smallest_singular largest_singular",
            ambiguity(),
        ),
    ):
        with (OUT / (name + ".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            for row in data:
                writer.writerow(row)
                if name == "rounded" and row[3] in (2, 4, 8):
                    print(*row, flush=True)


if __name__ == "__main__":
    main()
