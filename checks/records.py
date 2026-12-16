"""Check one-bit welfare, hidden reliability moments and sequential compression."""

import csv
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri

OUT = Path(__file__).resolve().parents[1] / "results"
C = sqrt(2 / pi)


def density(x):
    return np.exp(-0.5 * x * x) / sqrt(2 * pi)


def gain(x, tau):
    t = x / tau
    return 2 * tau * (density(t) - density(0.0)) + x * (2 * ndtr(t) - 1)


def weights(sigma, tau):
    peak = C * C * sigma**2 * density(0) / tau

    def solution(level):
        def one(s, t, initial):
            if level >= initial:
                return 0.0

            def derivative(x):
                if x == 0:
                    return initial
                z = C * s * sqrt(x)
                return z * (2 * ndtr(z / t) - 1) / (2 * x)

            if derivative(1) >= level:
                return 1.0
            return brentq(lambda w: derivative(w) - level, 0.0, 1.0)

        return np.array([one(*item) for item in zip(sigma, tau, peak)])

    dual = brentq(lambda t: solution(t).sum() - 1, 0.0, peak.max())
    w = solution(dual)
    return w / w.sum()


def bit_check():
    rng = np.random.default_rng(4122026)
    for label, s, t in [
        ("equal", np.ones(10), np.ones(10)),
        (
            "unequal",
            np.array([2.0, 1.8, 1.5, 1.0, 0.8]),
            np.array([1.0, 1.0, 0.9, 1.0, 1.0]),
        ),
        ("hidden", np.array([0.5, 0.25, 0.125, 0.5]), np.array([0.5, 0.5, 0.5, 0.5])),
        ("identified", np.array([0.5, 0.25, 0.125, 0.5]), np.array([sqrt(0.5)] * 4)),
    ]:
        d = len(s)
        w = weights(s, t)
        u = np.sqrt(w)
        shift = C * s * u
        theory = gain(shift, t).sum()
        best_one = max(gain(C * s, t))
        assert theory >= best_one - 1e-9
        if label == "equal":
            assert np.allclose(w, 1 / d)
        # Fixed and random directions, including unbalanced thresholds.
        z = rng.standard_normal((50000, d))
        z /= np.linalg.norm(z, axis=1, keepdims=True)
        z[:500] = u
        v = rng.uniform(-5, 5, size=(len(z), 1))
        p = ndtr(-v)
        values = (
            p * gain(z * s * density(v) / p, t)
            + (1 - p) * gain(z * s * density(v) / (1 - p), t)
        ).sum(axis=1)
        assert values.max() <= theory + 1e-9
        size = 250000
        early = rng.standard_normal((size, d)) * s
        late = rng.standard_normal((size, d)) * t
        sign = np.sign((early / s) @ u)
        first_choice = np.sign(late + sign[:, None] * shift)
        improvement = ((early + late) * (first_choice - np.sign(late))).sum(axis=1)
        observed = improvement.mean()
        se = improvement.std(ddof=1) / sqrt(size)
        assert abs(observed - theory) <= 5 * se
        yield [
            label,
            d,
            size,
            " ".join(f"{x:.8g}" for x in w),
            float(theory),
            float(best_one),
            float(observed),
            float(se),
            float(C * (np.sqrt(s * s + t * t) - t).sum()),
        ]


def update(mu, probs, variance, borders):
    # Mixture of normals with the same variance from the current increment.
    sd = sqrt(variance)
    x = (borders[None, :] - mu[:, None]) / sd
    mass = np.diff(ndtr(x), axis=1)
    moment = mu[:, None] * mass - sd * np.diff(density(x), axis=1)
    out = probs @ mass
    assert np.all(out > 0) and abs(out.sum() - 1) < 1e-11
    return (probs @ moment) / out, out


def sequential():
    for label, variances in [("three", [1, 1, 1]), ("four", [1, 0.5, 1.5, 1])]:
        total = sum(variances)
        const = []
        for i in range(len(variances) - 1):
            a = sum(variances[: i + 1])
            b = total - a
            const.append(sqrt(6 * pi) / 4 * a * b / total**1.5)
        for m in [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]:
            mu = np.array([0.0])
            probs = np.array([1.0])
            current = C * sqrt(total)
            first = current
            for i, variance in enumerate(variances[:-1]):
                a = sum(variances[: i + 1])
                b = total - a
                # Continuum density proportional to (f_t F_t'')^(1/3)
                borders = ndtri(np.arange(m + 1) / m) * sqrt(3 * a * b / total)
                mu, probs = update(mu, probs, variance, borders)
                after = C * sqrt(b) + probs @ gain(mu, sqrt(b))
                assert current >= after - 1e-12
                yield [
                    label,
                    m,
                    i + 1,
                    current - after,
                    const[i],
                    m * m * (current - after) / const[i],
                ]
                current = after
            ratio = (first - current) * m * m / sum(const)
            if m == 1024:
                assert abs(ratio - 1) < 0.01
            yield [label, m, "all", first - current, sum(const), ratio]


def main():
    for name, header, rows in [
        (
            "one-bit",
            "case features trials squared_weights theory best_single simulated_gain se full_recall_gain",
            bit_check(),
        ),
        ("record-limit", "case states step loss leading_constant ratio", sequential()),
    ]:
        with (OUT / (name + ".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            for row in rows:
                writer.writerow(row)
                if name == "one-bit" or row[2] == "all":
                    print(*row, flush=True)


if __name__ == "__main__":
    main()
