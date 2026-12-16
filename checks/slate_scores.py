"""Direct calculations for continuous scores on the many-alternative designs."""

import csv
from itertools import product
from pathlib import Path

import numpy as np


def lottery(scores, beta):
    """Apply the projection rule to mean scores in each row."""
    differences = beta * (scores - scores.max(axis=1, keepdims=True))
    ordered = np.sort(differences, axis=1)[:, ::-1]
    cutoff = ((ordered.cumsum(axis=1) - 1) / np.arange(1, ordered.shape[1] + 1)).max(
        axis=1
    )
    probs = np.maximum(differences - cutoff[:, None], 0)
    assert np.allclose(probs.sum(axis=1), 1, atol=1.0e-10, rtol=0.0)
    return probs


def design(n, d):
    words = np.array(list(product(range(d), repeat=n)))
    k = n * (d - 1) - 1
    votes = np.zeros((n, d, 1 + k * len(words)))
    votes[:, :, 0] = 1
    for i in range(n):
        votes[i, :, 1:] = np.repeat(np.arange(d)[:, None] == words[:, i], k, axis=1)
    return votes


def evaluate(votes, weights, rates, beta):
    """Sum over all ballot profiles; type assignments are known by the oracle."""
    n, d, _m = votes.shape
    prior = np.einsum("ikm,ik->im", votes, weights)
    point = (
        rates[:, None, None] * votes + (1 - rates[:, None, None]) * prior[:, None, :]
    )
    profiles = np.array(list(product(range(d), repeat=n)))
    sel = np.arange(n)[:, None], profiles.T
    mass = weights[sel].prod(axis=0)
    assert abs(mass.sum() - 1) < 1.0e-10
    realized = votes[sel].mean(axis=0)
    welfare = point[sel].mean(axis=0)
    rule = lottery(realized, beta)
    return mass @ (welfare.max(axis=1) - (welfare * rule).sum(axis=1))


def run():
    rng = np.random.default_rng(15461)
    out = Path(__file__).resolve().parents[1] / "results" / "slate-scores.csv"
    tests = 0
    with out.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "voters",
                "digits",
                "options",
                "floor",
                "value",
                "direct",
                "perturbations",
                "largest_perturbed_loss",
            ]
        )
        for n, d in [(1, 7), (1, 12), (2, 9), (2, 11)]:
            exact = design(n, d)
            for r in (0.0, 0.2, 0.5, 0.9, 0.99):
                bound = (1 - r) * (1 - (n + 1) / (n * d))
                beta = (r / (1 - r) + (n + 2) / d) / (1 - 1 / d)
                value = evaluate(exact, np.full((n, d), 1 / d), np.full(n, r), beta)
                assert abs(value - bound) < 1.0e-10
                trial = []
                for j in range(32):
                    strength = 10 ** rng.uniform(-6.0, 0.0)
                    if j % 2:
                        scores = exact * (1 - strength) + strength * rng.random(
                            exact.shape
                        )
                    else:
                        scores = exact.copy()
                        scores[:, :, 0] = 1 - strength * rng.random((n, d))
                    weights = (1 - strength) / d + strength * rng.dirichlet(
                        np.ones(d), size=n
                    )
                    rates = r + (1 - r) * strength * rng.random(n)
                    loss = evaluate(scores, weights, rates, beta)
                    assert loss >= -1.0e-9 and loss <= bound + 1.0e-9
                    trial.append(loss)
                    tests += 1
                w.writerow(
                    [n, d, exact.shape[2], r, bound, value, len(trial), max(trial)]
                )
    print("20 equality tests and", tests, "perturbed score laws passed.")


if __name__ == "__main__":
    run()
