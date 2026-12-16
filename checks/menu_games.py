"""Numerical checks of finite-menu voting. No symmetry constraints in the LP."""

import csv
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linprog


def complementary_tie(r):
    """Probability per member of a complementary pair, and an extremal list."""
    if r >= 1 / 7:
        return 1 / 3, 1 / 3, 0.0
    odds = r / (1 - r)

    def excess(x):
        b = 2 * (1 - x)

        def slope(v):
            c = 1 + b * v
            return (b * (2 - v) - 2 * c) * c - 2 * odds * (2 + b * v)

        v = brentq(slope, 0, 0.5) if slope(0) > 0 else 0.0
        u = (2 - v - 2 * odds * v / (1 + b * v)) / 6
        return 3 * u * u * (1 + b * v) - x, u, v

    x = brentq(lambda z: excess(z)[0], 1 / 3 - 1.0e-12, 11 / 32)
    _, u, v = excess(x)
    return x, u, v


def solve(scores, laws, rates, policy):
    """Each row of laws gives a list of independent distributions on ballots.

    rates is indexed by row and voter. Actions are separate variables
    for every ordered ballot profile. The comparison is to an oracle told
    each voter's law and rate in that row.
    """
    num, n, k = laws.shape
    m = scores.shape[1]
    reports = np.array(list(product(range(k), repeat=n)))
    size = len(reports)
    prob = np.ones((num, size))
    welfare = np.zeros((num, size, m))
    for i in range(n):
        p = laws[:, i, :]
        r = rates[:, i, None, None]
        prob *= p[:, reports[:, i]]
        welfare += (
            r * scores[reports[None, :, i]] + (1 - r) * (p @ scores)[:, None, :]
        ) / n
    assert np.allclose(prob.sum(axis=1), 1)
    weighted = prob[:, :, None] * welfare
    oracle = weighted.max(axis=2).sum(axis=1)
    ballots = np.array([policy(scores[row]) for row in reports])
    assert np.min(ballots) > -1.0e-10 and np.allclose(ballots.sum(axis=1), 1.0)
    actual = np.max(oracle - (weighted * ballots).sum(axis=(1, 2)))
    menu = np.column_stack((np.kron(np.eye(size), np.ones(m)), np.zeros(size)))
    result = linprog(
        np.r_[np.zeros(size * m), 1.0],
        A_ub=np.column_stack((-weighted.reshape((num, -1)), -np.ones(num))),
        b_ub=-oracle,
        A_eq=menu,
        b_eq=np.ones(size),
        bounds=(0, 1),
        method="highs",
        options={
            "dual_feasibility_tolerance": 1.0e-9,
            "primal_feasibility_tolerance": 1.0e-9,
        },
    )
    assert result.success
    return actual, result.fun


def symmetric_lists(scores, base):
    """All named assignments and candidate relabelings for lower bounds."""
    menu = {tuple(row): i for i, row in enumerate(scores)}
    for p in permutations(range(scores.shape[1])):
        idx = [menu[tuple(row)] for row in scores[:, p]]
        for pair in base:
            yield pair[:, idx]
            yield pair[::-1, idx]


def laws_and_rates(scores, base, r):
    k = len(scores)
    pool = []
    for i, j in combinations_with_replacement(range(k), 2):
        mass = np.bincount([i, j], minlength=k) / 2
        pool.append((mass, r))
        if i != j and r < 1:
            pool.append((mass, 1.0))
    rows = list(symmetric_lists(scores, base))
    rates = [[r, r]] * len(rows)
    for (p, a), (q, b) in product(pool, repeat=2):
        rows.append([p, q])
        rates.append([a, b])
    return np.array(rows), np.array(rates)


def leaders(ballots):
    total = ballots.sum(axis=0)
    return (total == total.max()) / (total == total.max()).sum()


def run():
    approval = np.array(
        [[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 1, 1], [1, 0, 1], [1, 1, 0], [1, 1, 1]]
    )
    path = Path(__file__).resolve().parents[1] / "results" / "menu-games.csv"
    total = 0
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            [
                "ballot",
                "options",
                "floor",
                "per_pair_member",
                "formula",
                "sample_max",
                "lp",
                "lists",
            ]
        )
        for r in [0, 0.01, 0.05, 0.1, 0.125, 1 / 7, 0.2, 0.5, 0.9, 1.0]:
            x, u, v = complementary_tie(r)

            def policy(ballots, x=x):
                if np.all(ballots.sum(axis=0) == 1):
                    pair = ballots[ballots.sum(axis=1) == 2][0]
                    return np.where(pair, x, 1 - 2 * x)
                return leaders(ballots)

            base = [
                np.array([[1, 0, 0, 0, 0, 0, 0], [0.5, 0, 0, 0.5, 0, 0, 0]]),
                np.array(
                    [[1 - 2 * u, u, u, 0, 0, 0, 0], [1 - 2 * v, 0, 0, 0, v, v, 0]]
                ),
            ]
            laws, rates = laws_and_rates(approval, base, r)
            actual, bound = solve(approval, laws, rates, policy)
            value = (1 - r) * x / 2
            assert abs(actual - value) < 1.0e-8 and abs(bound - value) < 1.0e-8
            total += len(laws)
            writer.writerow(["approval", 3, r, x, value, actual, bound, len(laws)])
        for m in (2, 3, 4, 5):
            for r in [0, 0.25, 0.7, 1.0]:
                scores = np.eye(m)
                base = [np.array([scores[0], np.ones(m) / m])]
                laws, rates = laws_and_rates(scores, base, r)
                actual, bound = solve(scores, laws, rates, leaders)
                value = (1 - r) * (m - 1) / (4 * m)
                assert abs(actual - value) < 1.0e-8 and abs(bound - value) < 1.0e-8
                total += len(laws)
                writer.writerow(["first", m, r, "", value, actual, bound, len(laws)])
    print(
        "26 ordered-profile LPs verified on", total, "named lists, including repeats."
    )


if __name__ == "__main__":
    run()
