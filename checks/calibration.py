"""Sharp rank calibration curve and finite lower bounds.

The ODE determines an example for each pair (majority share, floor).
A separate calculation evaluates a finite opponent lottery from the
positions in the rankings. No optimization of the defender is assumed.
"""

import csv
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]


def curve(w, c):
    assert 0.5 < w <= 1 and 0 <= c <= 1
    r = (1 - w) / w
    s = 1 - r

    def rate(t, state):
        a, b = state[:2]
        return s * (c * a + (1 - c) * b), -r * a, a * exp(-s * c * t), a, b

    def stop(t, state):
        return state[2] - state[0] * exp(-s * c * t)

    stop.terminal = True
    sol = solve_ivp(
        rate,
        (0, 10),
        [1, 1, 0, 0, 0],
        events=stop,
        dense_output=True,
        rtol=1e-12,
        atol=1e-14,
    )
    assert sol.status == 1
    tau = sol.t[-1]
    a, b, e, i, j = sol.y[:, -1]
    d = 1 / (1 + s * i)
    value = 1 - w + w * s * d * j
    assert b >= -1e-10 and abs(a * exp(-s * c * tau) - e) < 1e-10
    if c == 0:
        assert abs(value - (1 - w + w * (sqrt(2 - r) - 1))) < 1e-9
    if c == 1:
        assert abs(value - (1 - w * (1 - exp(-s)) / s)) < 1e-9
    if w == 1 and c > 0:
        x = brentq(lambda x: x * log(x) - x + 1 - c * c, 1, 3)
        assert abs(value - c / (c + x - 1)) < 1e-9
    return value, (r, s, d, tau, sol)


def profile(trajectory, n):
    """Use midpoints of n equal intervals to define n rival candidates."""
    r, s, d, tau, sol = trajectory
    u = (np.arange(n) + 0.5) / n
    v = 1 - u
    h = np.ones(n)
    if r > 0:
        middle = (u > 1 - (1 - d) / s) & (u < d)
        v[middle] = (d - u[middle]) / r
    late = u >= d
    v[late] = (u[late] - d) / s
    # Invert v=d*integral A dt on the upper branch.
    l = np.zeros(sum(late))
    z = l + tau
    for _ in range(46):
        t = (l + z) / 2
        left = d * sol.sol(t)[3] < v[late]
        l[left] = t[left]
        z[~left] = t[~left]
    a, b = sol.sol((l + z) / 2)[:2]
    h[late] = b / a
    assert np.all((h <= 1 + 1e-12) & (h >= 0))
    assert np.all((v <= 1 + 1e-12) & (v >= 0))
    return h, v


def finite(w, c, trajectory, n):
    h, v = profile(trajectory, n)
    # Candidate j is supported in the majority group with probability h[j].
    # The ballot puts it exactly at cutoff n-j when supported, below n otherwise.
    # Support indicators of a given voter are independent across the candidates.
    # The remaining groups always support it, at the cutoff specified by v.
    rank = np.argsort(np.argsort(v, kind="stable"), kind="stable")
    prior = np.r_[0.0, np.cumsum(c + (1 - c) * h)[:-1]]
    all_columns = (w * h * (prior + 1) + (1 - w) * (1 + rank)) / n
    d = max(max(all_columns), 1 / 8)  # 8n exchangeable fillers
    rival = w * h.mean() + 1 - w
    if n <= 9:
        # Direct enumeration of all ballots and of every rival's utility.
        bits = (np.arange(1 << n)[:, None] >> np.arange(n)) & 1
        prob = np.prod(np.where(bits, h, 1 - h), axis=1)
        payoffs = np.zeros(n)
        for j in range(n):
            # In order j, a supported candidate at index k is approved for k>=j.
            actual = (prob * (c + (1 - c) * bits[:, j])) @ bits
            actual[:j] = 0
            payoffs += w * actual + (1 - w) * (rank >= rank[j])
        assert np.max(abs(all_columns - payoffs / n)) < 1e-11
    return rival - d


def compact(w, c, trajectory, n):
    """n majority voters with rotating support, 11n candidates in all."""
    h, v = profile(trajectory, n)
    # Fill each column with the next k voters in a rotating queue.
    # If prior placements total q*n+r, the r most recent voters have
    # one extra placement. The next k take max(0,k+r-n) of those voters.
    count = np.floor(n * h).astype(int)
    previous = np.r_[0, np.cumsum(count)[:-1]]
    q, rem = np.divmod(previous, n)
    intersections = q * count + np.maximum(0, count + rem - n)
    major = (count * (1 + c * np.arange(n)) + (1 - c) * intersections) / (n * n)
    rank = np.argsort(np.argsort(v, kind="stable"), kind="stable")
    payments = w * major + (1 - w) * (1 + rank) / n
    if n <= 32:
        # Directly reconstruct the majority ballots and all top sets in the game.
        support = np.zeros((n, n), dtype=int)
        for j, k in enumerate(count):
            support[j, (previous[j] + np.arange(k)) % n] = 1
        top = support @ ((1 - c) * support + c).T
        assert np.max(abs(np.tril(top).sum(axis=1) / (n * n) - major)) < 1e-10
    d = max(max(payments), w * ((n + 9) // 10) / n)
    return w * count.sum() / (n * n) + 1 - w - d


def balanced():
    """Uniform marginal positions with weighted sum 1/2, three groups."""
    for weights in [[0.3333333333333333] * 3, [0.45, 0.35, 0.2], [0.499, 0.40, 0.101]]:
        a, b, c = weights
        x, y, z = 0.5 - c, 0.5 - a, 0.5 - b
        vertices = np.array([(0, b, z), (a, y, 0), (x, 0, c)])
        mass = np.array((x * z, y * z, x * y))
        cuts = np.r_[0, np.cumsum(mass / mass.sum())]
        for n in [20, 100, 500]:
            u = (np.arange(n) + 0.5) / n
            section = np.searchsorted(cuts[1:], u, side="right")
            t = ((u - cuts[section]) / np.diff(cuts)[section])[:, None]
            positions = (
                (1 - t) * vertices[section] + t * vertices[(section + 1) % 3]
            ) / weights
            assert np.max(abs(positions @ weights - 0.5)) < 1e-11
            ranks = 1 + np.argsort(np.argsort(positions, axis=0), axis=0)
            assert np.max(abs(ranks / n - positions)) <= 3 / n
            assert max((ranks / n) @ weights) <= 0.5 + 3 / n


def main():
    balanced()
    data = []
    for percent in range(51, 101):
        w = percent / 100
        row = []
        for c in [0, 0.25, 0.5, 0.75, 1]:
            value, trajectory = curve(w, c)
            row.append(value)
            small = []
            lower = []
            if percent % 5 == 0:
                for n in [8, 32, 128, 512, 2048]:
                    val = finite(w, c, trajectory, n)
                    assert val <= value + 1e-9 and value - val < 3 / n
                    lower.append(val)
                    v = compact(w, c, trajectory, n)
                    assert v <= value + 1e-9 and value - v < 6 / n
                    small.append(v)
            data.append([w, c, value, *lower, *small])
        assert max(np.diff(row)) <= 1e-10
        if percent % 5 == 0:
            print(w, *[round(x, 7) for x in row])
    with (ROOT / "results" / "calibration.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "share",
                "floor",
                "bound",
                "n8",
                "n32",
                "n128",
                "n512",
                "n2048",
                "compact8",
                "compact32",
                "compact128",
                "compact512",
                "compact2048",
            ]
        )
        writer.writerows(
            [[*(f"{v:.12f}" for v in row), *([""] * (13 - len(row)))] for row in data]
        )


if __name__ == "__main__":
    main()
