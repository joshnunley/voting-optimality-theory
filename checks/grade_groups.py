"""Individual and collective prediction in the Voter Autrement grade study.

See grades.py for citation, release, licenses and inclusion criteria.
"""

import argparse
from pathlib import Path

import numpy as np
from grades import DIGEST, output, read

SIZES = [1, 2, 3, 4, 5, 6, 8, 10, 16, 32, 64, 128, 256, 512, np.inf]


def grams(x, z, k):
    """Exact centered cross-products. Both matrices have factor N² m²."""
    W = np.concatenate(
        [(x[:, :, None] > np.arange(k - 1)).astype(np.int64), z[:, :, None]], axis=2
    )
    n, m, _ = W.shape
    U = W.sum(0)
    V = W.sum(1)
    M = (m * np.einsum("ijk,ijl->kl", W, W) - V.T @ V) * n
    B = m * (U.T @ U) - np.outer(U.sum(0), U.sum(0))
    return np.stack([M, B])


def mat(x, z, k):
    return grams(x, z, k) / (z.size**2)


def fit(A):
    """Exact face search in dimensions two and three, evaluated in doubles."""
    d = len(A) - 1
    best = A[-1, -1]
    arg = None
    for mask in range(1, 2**d):
        ix = [j for j in range(d) if mask >> j & 1]
        delta = np.linalg.solve(A[np.ix_(ix, ix)], A[ix, -1])
        if np.min(delta) < 0:
            continue
        v = np.zeros(d + 1)
        v[ix] = delta
        v[-1] = -1
        value = v @ A @ v
        if value < best:
            best, arg = value, v
    assert arg is not None and best >= 0
    return arg, best


def mixture(pair, size):
    M, B = pair
    return B + (M - B) / size


def crosscheck(x, y, z, k, seed):
    """Fit on one half of the paired participants and score the other."""
    rng = np.random.default_rng(seed)
    accum = np.zeros((len(SIZES), 2))
    wins = np.zeros(len(SIZES))
    reps = 50
    for _ in range(reps):
        lo, hi = np.array_split(rng.permutation(len(z)), 2)
        for train, test in ((lo, hi), (hi, lo)):
            errors = np.zeros_like(accum)
            for j, A in enumerate((x, y)):
                u = mat(A[train], z[train], k)
                w = mat(A[test], z[test], k)
                for row, n in enumerate(SIZES):
                    v, _ = fit(mixture(u, n))
                    errors[row, j] = v @ mixture(w, n) @ v
            accum += errors
            wins += errors[:, 0] < errors[:, 1]
    return np.sqrt(accum / (2 * reps)), wins / (2 * reps)


def analyze(pair, mode):
    ix = pair.complete if mode == "complete" else slice(None)
    x, y = (a[ix] for a in pair.grades)
    z = pair.opinions[ix]
    k = pair.levels
    moments = []
    curves = []
    meta = {"year": pair.year, "levels": k, "mode": mode, "n": len(z)}
    out, win = crosscheck(x, y, z, k, 100 * pair.year + k + 10 * (mode == "complete"))
    for j, A in enumerate((x, y)):
        label = "negative" if j == 0 else "zero"
        M, B = grams(A, z, k)
        moments.append(
            {
                **meta,
                "label": label,
                "single": " ".join(map(str, M.flat)),
                "population": " ".join(map(str, B.flat)),
            }
        )
        data = mat(A, z, k)
        for i, size in enumerate(SIZES):
            v, loss = fit(mixture(data, size))
            # Also fit a single multiplier on equally spaced points.
            S = mixture(data, size)
            linear = S[-1, -1] - S[-1, :-1].sum() ** 2 / S[:-1, :-1].sum()
            assert linear >= loss - 1e-10
            curves.append(
                {
                    **meta,
                    "label": label,
                    "size": str(size),
                    "rms": loss**0.5,
                    "even": linear**0.5,
                    "validation": out[i, j],
                    "negative_wins": win[i],
                    "increments": " ".join(f"{a:.8f}" for a in v[:-1]),
                }
            )
    return moments, curves


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    results = {"moments": [], "groups": []}
    for year in DIGEST:
        _, pairs = read(args.directory, year)
        for pair in pairs:
            for mode in ("main", "complete"):
                moments, curves = analyze(pair, mode)
                results["moments"].extend(moments)
                results["groups"].extend(curves)
    output(results)
