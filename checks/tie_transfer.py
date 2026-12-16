"""Further checks on rating resolution and separate forms.

Uses the CSES IMD and both Voter Autrement archives, as cited in ties.py and
grades.py. Repeat after generating the main CSVs. These tests are exploratory.
"""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
from grades import DIGEST
from grades import read as french
from ties import (
    Study,
    gaps,
    normalize,
    read,
    rng_for,
    select,
    split_test,
    write_results,
)


def thinning(s):
    """Average over all sets of retained boundaries analytically."""
    g = gaps(s)
    mu = g.mean(0)
    y = s.ratings
    m = y.shape[1]
    high = np.sum(y[:, None, :] > y[:, :, None], 2)
    # Whenever a boundary survives, its separation agrees with the original ranks.
    x = high[:, :, None] < np.arange(1, m)
    target = (y.mean(0) - y.min(1).mean()) / mu.sum()
    assert np.allclose((x * g[:, None, :]).mean(0).sum(1) / mu.sum(), target)
    for prob in [1, 0.75, 0.5, 0.25, 0.125, 0.0625]:
        survives = 1 - (1 - prob) ** g
        p = survives.mean(0)
        assert min(p) > 0 and max(p) < 1
        f = 3 * np.expm1(-np.log1p(-p) / 3)
        est = (np.einsum("ijk,ik->kj", x, survives) / len(y)).T @ (f / p) / f.sum()
        diff = est - target
        diff -= diff.mean()
        yield {
            **s.meta(),
            "prob": prob,
            "sse": sum((normalize(f) - normalize(mu)) ** 2),
            "baseline": sum((normalize(mu) - 1) ** 2),
            "mean_range_ratio": f.sum() / (prob * mu.sum()),
            "rms": np.mean(diff**2) ** 0.5,
            "worst_margin": np.ptp(diff),
        }


def order_scores(x):
    g = -np.diff(np.sort(x, axis=1)[:, ::-1], axis=1)
    n = len(g)
    strict = g > 0
    q = (np.sum(~strict, 0) + 0.5) / (n + 1)
    step = np.expm1(-np.log(q) / 3) / (1 - q)
    hops = step * strict
    levels = np.c_[np.cumsum(hops[:, ::-1], 1)[:, ::-1], np.zeros(n)]
    high = (x[:, None, :] > x[:, :, None]).sum(2)
    borda = (x[:, :, None] > x[:, None, :]).sum(2) - high
    return {
        "cube": np.take_along_axis(levels, high, axis=1),
        "borda": borda,
        "printed": x,
    }


def unit(x):
    v = x.mean(0)
    return (v - v.mean()) / np.ptp(x, axis=1).mean()


def external(directory):
    for year in DIGEST:
        ratings, pairs = french(directory, year)
        s = Study(
            f"FR{year}",
            "France",
            "transfer",
            "opinion",
            "main",
            len(ratings),
            "ABCDEFGHIJKL"[: ratings.shape[1]],
            ratings,
            np.ones(len(ratings)),
        )
        # No menu-size historical benchmark exists for the eleven or twelve sliders.
        m = ratings.shape[1]
        results = split_test(s, {m: np.ones((2, m - 1))})
        yield {
            **s.meta(),
            "levels": 101,
            "source": "slider",
            "all": 1 - results["all_cube"] / results["all_flat"],
            "positive": 1 - results["positive_cube"] / results["positive_flat"],
            **{
                method: np.mean((unit(x) - unit(ratings)) ** 2) ** 0.5
                for method, x in order_scores(ratings).items()
            },
        }
        for pair in pairs:
            for source, r in zip(("negative", "zero"), pair.grades):
                yield {
                    **s.meta(),
                    "n": len(r),
                    "levels": pair.levels,
                    "source": source,
                    "all": "",
                    "positive": "",
                    **{
                        method: np.mean((unit(x) - unit(pair.opinions)) ** 2) ** 0.5
                        for method, x in order_scores(r).items()
                    },
                }


def cross_example(s):
    """A single half split for each study, used for visualizing genuine predictions."""
    g = gaps(s)
    rng = rng_for(s.name + "/" + s.item)
    a, b = np.array_split(rng.permutation(len(g)), 2)
    p = (g[b] > 0).mean(0)
    mu = g[b].mean(0)
    assert min(p) > 0
    q = ((g[a] == 0).sum(0) + 0.5) / (len(a) + 1)
    pred = normalize(np.expm1(-np.log(q) / 3) / (1 - q))
    obs = normalize(mu / p)
    for i, (expect, actual) in enumerate(zip(pred, obs)):
        yield {**s.meta(), "k": i + 1, "forecast": expect, "observed": actual}


def exclude_top(s):
    """Forecast spacings after dropping the first gap entirely."""
    a = Study(
        s.name,
        s.polity,
        s.block,
        s.item,
        s.mode,
        s.total,
        "*" * (len(s.labels) - 1),
        np.sort(s.ratings, axis=1)[:, :-1],
        s.weights,
    )
    m = len(a.labels)
    return {
        k: v
        for k, v in split_test(a, {m: np.ones((2, m - 1))}).items()
        if "template" not in k
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    results = defaultdict(list)
    for s in select(read(args.archive), "party", "main"):
        if s.block == "validation":
            results["thinning"].extend(thinning(s))
            results["example"].extend(cross_example(s))
            if len(s.labels) > 3:
                results["later"].append(exclude_top(s))
    results["transfer"].extend(external(args.directory))
    write_results(results)


if __name__ == "__main__":
    main()
