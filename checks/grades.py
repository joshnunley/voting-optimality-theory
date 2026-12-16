"""Paired grade scales and slider opinions from Voter Autrement.

Bouveret et al. (2018), https://doi.org/10.5281/zenodo.1199545 and
Delemazure & Bouveret (2024), https://doi.org/10.5281/zenodo.10568799.
Obtain both online ZIP files from https://theo.delemazure.fr/datasets/.
The source databases are under ODbL 1.0, their contents under DbCL 1.0.
Only the grade and slider forms are used. No respondent records are exported.
"""

import argparse
import csv
import hashlib
import io
import warnings
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
DIGEST = {
    2017: "b6c01fa2e33dc3efe33eb9b00eaffca499d193d4925207f14a14518b79969f47",
    2022: "ae0408f7d8814e0432c4147b6ab383f4e16b4d55d835210b3ccf61b11bb00637",
}
# Negative minimum, then zero minimum. Match by participant within year only.
FILES = {
    2017: {3: ("scores_1", "scores_3"), 4: ("scores_2", "scores_4")},
    2022: {3: ("scores_3_neg", "scores_3_pos"), 4: ("scores_4_neg", "scores_4_pos")},
}
BOOT = 2000


@dataclass
class Pair:
    year: int
    levels: int
    candidates: list
    both: int
    grades: tuple
    opinions: np.ndarray
    complete: np.ndarray


def read(directory, year):
    z = directory / f"{year}_online.zip"
    if hashlib.sha256(z.read_bytes()).hexdigest() != DIGEST[year]:
        raise ValueError(f"Unexpected Voting Experiments Library release {z.name}")
    with ZipFile(z) as archive:

        def form(name):
            with archive.open(f"votes/{name}.csv") as file:
                table = csv.reader(io.TextIOWrapper(file, encoding="utf8"))
                header = next(table)
                assert header[0] == "id" and len(set(header)) == len(header)
                rows = {}
                for row in table:
                    assert row[0] not in rows and len(row) == len(header)
                    rows[row[0]] = row[1:]
            return header[1:], rows

        candidates, notes = form("notes")
        complete = {i: v for i, v in notes.items() if all(v)}
        all_y = np.array(list(complete.values()), float)
        assert np.all((all_y >= 0) & (all_y <= 100) & (all_y == np.floor(all_y)))
        pairs = []
        seen = set()
        for k, names in FILES[year].items():
            (ca, a), (cb, b) = map(form, names)
            assert ca == cb == candidates
            both = set(a) & set(b)
            ids = sorted(both & set(complete))
            assert not (set(ids) & seen)
            seen.update(ids)
            ok = np.array([all(a[i]) and all(b[i]) for i in ids])
            y = np.array([complete[i] for i in ids], float).astype(int)

            def recode(grades, low, ids=ids, k=k):
                scores = np.array(
                    [[float(x) if x else low for x in grades[i]] for i in ids]
                )
                assert set(scores.flat) == set(range(low, low + k))
                return scores.astype(int) - low

            pairs.append(
                Pair(
                    year, k, candidates, len(both), (recode(a, -1), recode(b, 0)), y, ok
                )
            )
    return all_y, pairs


def optimize(counts, target, ordered):
    """Find a support for the certificate, using totals throughout."""
    m, d = counts.shape
    mat = np.c_[np.r_[counts, -counts], np.repeat([1.0, -1.0], m), -np.ones(2 * m)]
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options.*", category=OptimizeWarning
        )
        result = linprog(
            [0] * (d + 1) + [1],
            mat,
            np.r_[target, -target],
            bounds=[(0 if ordered else None, None)] * d + [(None, None), (0, None)],
            method="highs",
            options={"threads": 1},
        )
    assert result.success, result.message
    return result


def solve(matrix, rhs):
    """Small square systems over the rationals."""
    n = len(rhs)
    assert len(matrix) == n and all(len(row) == n for row in matrix)
    a = [[Q(int(z)) for z in row] + [Q(int(b))] for row, b in zip(matrix, rhs)]
    for i in range(n):
        pivot = next(j for j in range(i, n) if a[j][i])
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [v - a[j][i] * u for u, v in zip(a[i], a[j])]
    return [r[-1] for r in a]


def dot(u, v):
    return sum(Q(int(x)) * y for x, y in zip(u, v))


def certify(counts, target, n, ordered):
    """Check a feasible tally and two feasible lotteries with the same gap."""
    m, d = counts.shape
    fit = optimize(counts, target, ordered)
    active = [j for j, x in enumerate(fit.x[:d]) if not ordered or x > 1e-8]
    support = [
        (i % m, -1 if i < m else 1)
        for i, x in enumerate(fit.ineqlin.marginals)
        if x < -1e-8
    ]
    assert len(support) == len(active) + 2
    lhs = [[*counts[i, active], 1, s] for i, s in support]
    vals = solve(lhs, [target[i] for i, s in support])
    widths = [Q(0)] * d
    for j, z in zip(active, vals[:-2]):
        widths[j] = z
    if ordered:
        assert min(widths) >= 0
    errors = [int(z) - dot(row, widths) for row, z in zip(counts, target)]
    assert max(errors) - min(errors) == 2 * vals[-1]
    transposed = [[*[s * int(counts[i, j]) for i, s in support]] for j in active]
    for sign in (1, -1):
        transposed.append([int(s == sign) for _, s in support])
    mass = solve(transposed, [0] * len(active) + [1, 1])
    assert min(mass) > 0
    u = [Q(0)] * m
    for (i, s), x in zip(support, mass):
        u[i] += s * x
    assert sum(u) == 0 and sum(abs(x) for x in u) == 2
    for row in counts.T:
        assert dot(row, u) <= 0 if ordered else dot(row, u) == 0
    assert dot(target, u) == max(errors) - min(errors)
    value = dot(target, u) / n
    assert abs(float(value) - 2 * fit.fun / n) < 1e-7
    return value, widths, u


def evaluate(pair, mode):
    ix = pair.complete if mode == "complete" else slice(None)
    year, k = pair.year, pair.levels
    y = pair.opinions[ix]
    a, b = (g[ix] for g in pair.grades)
    n, _m = y.shape
    target = y.sum(0)
    meta = {"year": year, "levels": k, "mode": mode, "both": pair.both, "n": n}
    certs = []
    stats = []
    totals = []
    observed = []
    for label, x in [("negative", a), ("zero", b)]:
        counts = (x[:, :, None] > np.arange(k - 1)).sum(0)
        assert np.array_equal(counts.sum(1), x.sum(0))
        # Scores are defined up to a constant. Double the first step.
        double = counts.sum(1) + counts[:, 0]
        c = 30 if k == 3 else 23
        z = {**meta, "label": label}

        def loss(points):
            return np.ptp(target - points) / n

        measures = {}
        for name, features, ordered in [
            ("free", counts, False),
            ("ordered", counts, True),
            ("even", counts.sum(1, keepdims=True), True),
            ("double", double[:, None], True),
        ]:
            optimum, d, u = certify(features, target, n, ordered)
            measures[name] = float(optimum)
            certs.append(
                {
                    **z,
                    "class": name,
                    "value": str(optimum),
                    "increments": " ".join(map(str, d)),
                    "signed_lotteries": " ".join(map(str, u)),
                }
            )
        assert (
            measures["free"]
            <= measures["ordered"]
            <= min(measures["even"], measures["double"]) + 1e-10
        )
        assert measures["double"] <= loss(c * double) + 1e-9
        # Store integer aggregate counts for direct verification.
        for i, candidate in enumerate(pair.candidates):
            totals.append(
                {
                    **z,
                    "slot": i + 1,
                    "candidate": candidate,
                    "opinion_total": target[i],
                    "above_low": counts[i, 0],
                    "above_second": counts[i, 1],
                    "above_third": counts[i, 2] if k == 4 else 0,
                }
            )
        av = x.sum(0)
        stats.append(
            {
                **z,
                **measures,
                "fixed": loss(c * double),
                "scale": c,
                "top_target": 1 + target.argmax(),
                "top_even": 1 + av.argmax(),
                "top_double": 1 + double.argmax(),
                "different_cells": np.mean(a != b),
                "different_rows": np.mean((a != b).any(1)),
            }
        )
        assert all((v == v.max()).sum() == 1 for v in [target, av, double])
        observed.append((x[:, :, None] > np.arange(k - 1)).astype(int))
    assert stats[0]["fixed"] < stats[1]["free"]
    return certs, stats, totals, observed, y


def resample(pair, mode, observed, y, stats):
    """Paired resampling, refitting the comparator in every draw."""
    k = pair.levels
    n = len(y)
    a, b = observed
    x = a.sum(2) + a[:, :, 0]
    c = stats[0]["scale"]
    rng = np.random.default_rng(100 * pair.year + k + 10 * (mode == "complete"))
    data = []
    for _ in range(BOOT):
        wt = np.bincount(rng.integers(n, size=n), minlength=n)
        target = wt @ y
        zero = 2 * optimize(np.einsum("i,ijk->jk", wt, b), target, False).fun
        neg = np.ptp(target - c * (wt @ x))
        data.append((zero - neg) / n)
    lo, hi = np.quantile(data, [0.025, 0.975])
    return {
        "year": pair.year,
        "levels": k,
        "mode": mode,
        "draws": BOOT,
        "advantage": stats[1]["free"] - stats[0]["fixed"],
        "lo": lo,
        "hi": hi,
        "fraction_above": np.mean(np.array(data) > 0),
    }


def output(groups):
    for name, rows in groups.items():
        with (ROOT / "results" / f"grades-{name}.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            for row in rows:
                w.writerow(
                    {
                        k: (f"{v:.10f}" if isinstance(v, (float, np.floating)) else v)
                        for k, v in row.items()
                    }
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="Location of 2017_online.zip and 2022_online.zip"
    )
    parser.add_argument(
        "--test",
        action="store_true",
        help="Check all exact fits without resampling or writing results",
    )
    args = parser.parse_args()
    result = {"certificates": [], "summary": [], "totals": [], "bootstrap": []}
    for year in DIGEST:
        _, pairs = read(args.directory, year)
        for pair in pairs:
            for mode in ("main", "complete"):
                certs, stats, totals, indicators, y = evaluate(pair, mode)
                result["certificates"].extend(certs)
                result["summary"].extend(stats)
                result["totals"].extend(totals)
                print(
                    year,
                    pair.levels,
                    mode,
                    len(y),
                    stats[0]["fixed"],
                    stats[1]["free"],
                    flush=True,
                )
                if not args.test:
                    result["bootstrap"].append(
                        resample(pair, mode, indicators, y, stats)
                    )
    if not args.test:
        output(result)


if __name__ == "__main__":
    main()
