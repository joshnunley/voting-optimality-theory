"""Use entire two-candidate grade tables in the Voter Autrement comparison.

See grades.py for source credits, database licenses and the participant filter.
"""

import argparse
import warnings
from fractions import Fraction as Q

import numpy as np
from grades import DIGEST, dot, output, read, solve
from scipy.optimize import OptimizeWarning, linprog


def pair_fit(M, y):
    r, d = M.shape
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options.*", category=OptimizeWarning
        )
        fit = linprog(
            [0] * d + [1],
            np.c_[np.r_[M, -M], -np.ones(2 * r)],
            np.r_[y, -y],
            bounds=(None, None),
            method="highs",
            options={"threads": 1},
        )
    assert fit.success
    return fit


def certificate(M, y, n):
    r, d = M.shape
    fit = pair_fit(M, y)
    supp = [
        (i % r, -1 if i < r else 1)
        for i, x in enumerate(fit.ineqlin.marginals)
        if x < -1e-9
    ]
    assert len(supp) == d + 1
    matrix = [[*M[i], s] for i, s in supp]
    v = solve(matrix, [y[i] for i, _ in supp])
    scores, L = v[:-1], v[-1]
    err = [int(b) - dot(a, scores) for a, b in zip(M, y)]
    assert max(map(abs, err)) == L
    # Signed weights on unordered pairs, with sign selecting the orientation.
    dual = solve(list(zip(*matrix)), [0] * d + [1])
    w = [Q(0)] * r
    for (i, s), x in zip(supp, dual):
        assert s * x > 0
        w[i] = x
    assert sum(map(abs, w)) == 1 and all(dot(z, w) == 0 for z in M.T)
    assert dot(y, w) == L and abs(float(L) - fit.fun) < 1e-6
    return L / n, scores, w


def features(X, k):
    a, b = np.triu_indices(X.shape[1], 1)
    matrix = []
    for high in range(1, k):
        for low in range(high):
            plus = (X[:, a] == high) & (X[:, b] == low)
            minus = (X[:, a] == low) & (X[:, b] == high)
            matrix.append(plus.astype(np.int8) - minus)
    return a, b, np.stack(matrix, 2)


def analyze(pair, mode):
    ix = pair.complete if mode == "complete" else slice(None)
    k = pair.levels
    y = pair.opinions[ix]
    n = len(y)
    out = []
    rows = []
    for label, x in zip(("negative", "zero"), pair.grades):
        a, b, h = features(x[ix], k)
        M = h.sum(0)
        dif = y.sum(0)[a] - y.sum(0)[b]
        val, scores, w = certificate(M, dif, n)
        base = {"year": pair.year, "levels": k, "mode": mode, "n": n, "label": label}
        out.append(
            {
                **base,
                "value": float(val),
                "exact": str(val),
                "scores": " ".join(map(str, scores)),
            }
        )
        for i, j, t, row, weight in zip(a, b, dif, M, w):
            rows.append(
                {
                    **base,
                    "a": i + 1,
                    "b": j + 1,
                    "contrast": t,
                    "counts": " ".join(map(str, row)),
                    "weight": str(weight),
                }
            )
    return out, rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory")
    from pathlib import Path

    directory = Path(p.parse_args().directory)
    results = {"joint": [], "pairs": []}
    for year in DIGEST:
        _, pairs = read(directory, year)
        for pair in pairs:
            for mode in ("main", "complete"):
                rows, pairs_data = analyze(pair, mode)
                results["joint"].extend(rows)
                results["pairs"].extend(pairs_data)
                print(year, pair.levels, mode, *(round(r["value"], 4) for r in rows))
    output(results)


if __name__ == "__main__":
    main()
