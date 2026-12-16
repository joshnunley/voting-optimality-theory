"""Information in tied rankings. Reproduce the CSES IMD study from its public ZIP.

Source and acknowledgments: https://doi.org/10.7804/cses.imd.2024-02-27.
Read the original ZIP locally, release only aggregate diagnostics. See
notes/tie-validation.md for the held-out test fixed after exploratory work.
"""

import argparse
import csv
import hashlib
import io
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SHA = "90f4e067eed21b8b3bf0f7617404828c7edc5174f95bf7529b7eb72013fe6bbb"
LETTERS = "ABCDEFGHI"
SPLITS = 20
DRAWS = 10000


@dataclass
class Study:
    name: str
    polity: str
    block: str
    item: str
    mode: str
    total: int
    labels: str
    ratings: np.ndarray
    weights: np.ndarray

    def meta(self):
        n, m = self.ratings.shape
        return {
            "item": self.item,
            "mode": self.mode,
            "block": self.block,
            "study": self.name,
            "polity": self.polity,
            "total": self.total,
            "n": n,
            "m": m,
            "slots": self.labels,
        }


def read(path):
    """Keep study design fields, two sets of nine ratings and sample weights."""
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Expected the original February 2024 CSES IMD CSV archive")
    rows, polity = defaultdict(list), {}
    with ZipFile(path).open("cses_imd.csv") as archive:
        table = csv.reader(io.TextIOWrapper(archive, encoding="utf8"))
        header = next(table)
        sid, pid = [header.index("IMD" + key) for key in ("1004", "1006")]
        cols = ["1008_MOD_5", "1010_1"] + [
            f"{item}_{j}" for item in (3008, 3009) for j in LETTERS
        ]
        indices = [header.index("IMD" + key) for key in cols]
        for r in table:
            name = r[sid]
            assert polity.setdefault(name, r[pid]) == r[pid]
            rows[name].append([r[j] for j in indices])
    assert len(rows) == 230 and sum(map(len, rows.values())) == 395797
    return {name: (polity[name], np.array(rows[name], float)) for name in sorted(rows)}


def select(data, item, mode):
    for name, (polity, arr) in data.items():
        block = "validation" if np.any(arr[:, 0] == 1) else "exploration"
        ratings = arr[:, 2:11] if item == "party" else arr[:, 11:20]
        valid = (ratings >= 0) & (ratings <= 10) & (ratings == np.floor(ratings))
        keep = np.arange(9) < 4 if mode == "first4" else valid.mean(0) >= 0.65
        cases = valid[:, keep].all(1)
        if keep.sum() < 3 or cases.sum() < 500:
            continue
        mat = ratings[cases][:, keep]
        weights = arr[cases, 1] if mode == "sample" else np.ones(len(mat))
        assert np.isfinite(weights).all() and min(weights) >= 0 and weights.sum() > 0
        labels = "".join(np.array(list(LETTERS))[keep])
        yield Study(
            name,
            polity,
            block,
            item,
            mode,
            len(arr),
            labels,
            mat,
            weights / weights.mean(),
        )


def gaps(study):
    return -np.diff(np.sort(study.ratings, axis=1)[:, ::-1], axis=1)


def normalize(x):
    return x / x.mean(axis=-1, keepdims=True)


def moments(g, w):
    mu = (w @ g) / w.sum()
    p = (w @ (g > 0)) / w.sum()
    if min(p) <= 0:
        return None
    return np.stack([normalize(mu), normalize(mu / p)])


def templates(studies):
    result = defaultdict(list)
    for study in studies:
        if study.block == "exploration":
            result[len(study.labels)].append(moments(gaps(study), study.weights))
    return {m: np.mean(values, axis=0) for m, values in result.items()}


def infer(g, w):
    # Half a pseudo-observation on each side. Only the pattern of zeros is used.
    q = (w @ (g == 0) + 0.5) / (w.sum() + 1)
    for name, shape in [
        ("cube", 3 * np.expm1(-np.log(q) / 3)),
        ("log", -np.log(q)),
        ("break", 1 - q),
    ]:
        yield name, shape, shape / (1 - q)


def rng_for(key):
    seed = hashlib.sha256(("tie-study-2026/" + key).encode()).digest()[:8]
    return np.random.default_rng(int.from_bytes(seed, "big"))


def split_test(s, prior):
    g, w = gaps(s), s.weights
    rng = rng_for(s.name + "/" + s.item)
    n = len(g)
    losses = defaultdict(list)
    for _ in range(SPLITS):
        left, right = np.array_split(rng.permutation(n), 2)
        for a, b in ((left, right), (right, left)):
            target = moments(g[b], w[b])
            if target is None:
                continue
            pred = {"flat": np.ones_like(target), "template": prior[len(s.labels)]}
            for name, f, u in infer(g[a], w[a]):
                pred[name] = normalize(np.stack([f, u]))
            for name, guess in pred.items():
                losses[name].append(np.sum((target - guess) ** 2, axis=1))
    assert losses and len(losses["flat"]) <= 2 * SPLITS
    out = {**s.meta(), "directions": len(losses["flat"])}
    for name, errors in losses.items():
        for target, x in zip(("all", "positive"), np.mean(errors, axis=0)):
            out[target + "_" + name] = x
    return out


def tally(s):
    """Mean scores measured in units of mean within-person spread."""
    r, w = s.ratings, s.weights / s.weights.sum()
    n, m = r.shape
    g = gaps(s)
    strict = g > 0
    higher = (r[:, None, :] > r[:, :, None]).sum(2)
    at_least = (r[:, None, :] >= r[:, :, None]).sum(2)
    # Fraction of each tied tier inside a top k set, averaged over tie breaks.
    x = np.clip(
        (np.arange(1, m) - higher[:, :, None]) / (at_least - higher)[:, :, None], 0, 1
    )
    assert np.allclose(np.einsum("ijk,ik->ij", x, g), r - r.min(1, keepdims=True))
    f = np.einsum("ijk,i->kj", x, w)
    h = np.einsum("ijk,ik,i->kj", x, strict, w)
    mu = w @ g
    p = w @ strict
    target = w @ r
    assert np.all(p > 0)
    rules = {
        "first": f[0],
        "borda": f.mean(0),
        "tier": h.sum(0) / p.sum(),
        "unit_tier": np.einsum(
            "ijk,ik,i->j", x, strict, w / np.maximum(1, strict.sum(1))
        )
        / w[strict.any(1)].sum(),
        "mean_rank": mu @ f / mu.sum(),
        "mean_positive": (mu / p) @ h / mu.sum(),
    }
    for name, shape, step in infer(g, s.weights):
        if name == "break":
            continue
        rules[name] = step @ h / (step @ p)
        if name == "cube":
            predicted = normalize(shape)
            conditional = normalize(step)
            rules["common_cube"] = shape @ f / shape.sum()
    # Check a second implementation of the proposed total without resolving ties.
    d = {key: step for key, _, step in infer(g, s.weights)}["cube"]
    ballot = np.c_[np.cumsum((d * strict)[:, ::-1], axis=1)[:, ::-1], np.zeros(n)]
    assigned = np.take_along_axis(ballot, higher, axis=1)
    assert np.allclose(w @ assigned / (w @ assigned.max(1)), rules["cube"])
    assert np.allclose(f.mean(0), w @ (m - (higher + at_least + 1) / 2) / (m - 1))

    def center(y):
        return y - y.mean()

    def best(y):
        return np.abs(y - max(y)) < 1e-10

    def winners(y):
        return "".join(np.array(list(s.labels))[best(y)])

    span = mu.sum()
    baseline = center(target) / span
    values = []
    for name, score in rules.items():
        err = center(score) - baseline
        loss = max(target) - target[best(score)].mean()
        values.append(
            {
                **s.meta(),
                "rule": name,
                "best": winners(target),
                "selected": winners(score),
                "loss": max(0.0, loss),
                "wrong": int(loss > 1e-10),
                "rms": np.sqrt(np.mean(err**2)),
                "points": span * np.sqrt(np.mean(err**2)),
                "pair_rms": np.sqrt(2 * m / (m - 1) * np.mean(err**2)),
                "relative_best": max(target) - target.mean(),
            }
        )
    ranks = []
    for k in range(m - 1):
        ranks.append(
            {
                **s.meta(),
                "k": k + 1,
                "range": span,
                "tied": 1 - p[k],
                "gap": mu[k],
                "strict_gap": mu[k] / p[k],
                "all_shape": normalize(mu)[k],
                "positive_shape": normalize(mu / p)[k],
                "pred_all": predicted[k],
                "pred_positive": conditional[k],
            }
        )
    return values, ranks


def summarize(fits, votes):
    by = defaultdict(list)
    for row in votes:
        by[row["rule"]].append(row)
    for rule, rows in by.items():
        assert [r["study"] for r in rows] == [r["study"] for r in fits]
    polities = sorted({r["polity"] for r in fits})
    n = len(polities)
    shared = {key: fits[0][key] for key in ["item", "mode", "block"]}
    shared.update(studies=len(fits), polities=n, respondents=sum(r["n"] for r in fits))
    rng = rng_for("bootstrap")
    freq = rng.multinomial(n, np.ones(n) / n, size=DRAWS)

    def aggregate(rows, key):
        return np.bincount(
            [polities.index(r["polity"]) for r in rows], weights=[r[key] for r in rows]
        )

    def ratio(metric, method, a, b, complement=False):
        q = a.sum() / b.sum()
        bs = (freq @ a) / (freq @ b)
        if complement:
            q, bs = 1 - q, 1 - bs
        lo, hi = np.quantile(bs, [0.025, 0.975])
        return {
            **shared,
            "metric": metric,
            "method": method,
            "estimate": q,
            "lo": lo,
            "hi": hi,
        }

    for target in ["all", "positive"]:

        def errors(rule, target=target):
            return aggregate(fits, f"{target}_{rule}")

        for name in ["cube", "log", "template", "break"]:
            yield ratio(target, name, errors(name), errors("flat"), True)
        yield ratio(
            target + "_vs_template", "cube", errors("cube"), errors("template"), True
        )
    one = np.bincount([polities.index(r["polity"]) for r in fits])
    for rule, rows in by.items():
        for key in ("rms", "points", "pair_rms", "loss", "wrong"):
            yield ratio(key, rule, aggregate(rows, key), one)
        yield ratio(
            "rms_reduction",
            rule,
            aggregate(by["cube"], "rms"),
            aggregate(rows, "rms"),
            True,
        )
        yield ratio(
            "loss_minus_cube",
            rule,
            aggregate(rows, "loss") - aggregate(by["cube"], "loss"),
            one,
        )


def run(data):
    results = defaultdict(list)
    for item in ("party", "leader"):
        for mode in ("main", "first4", "sample"):
            samples = list(select(data, item, mode))
            prior = templates(samples)
            for block in ("exploration", "validation"):
                rows = []
                totals = []
                ranks = []
                for s in samples:
                    if s.block != block:
                        continue
                    rows.append(split_test(s, prior))
                    values, details = tally(s)
                    totals.extend(values)
                    ranks.extend(details)
                results["splits"].extend(rows)
                results["tallies"].extend(totals)
                results["gaps"].extend(ranks)
                summary = list(summarize(rows, totals))
                results["summary"].extend(summary)
                print(
                    item,
                    mode,
                    block,
                    len(rows),
                    sum(r["n"] for r in rows),
                    min(r["directions"] for r in rows),
                    *(
                        f"{r['estimate']:.4f}"
                        for r in summary
                        if r["method"] == "cube"
                        and r["metric"] in ("positive", "all", "rms", "loss", "wrong")
                    ),
                    flush=True,
                )
    return results


def write_results(results):
    for name, rows in results.items():
        with (ROOT / "results" / f"ties-{name}.csv").open("w", newline="") as f:
            out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            for row in rows:
                out.writerow(
                    {
                        key: (f"{v:.11f}" if isinstance(v, (float, np.floating)) else v)
                        for key, v in row.items()
                    }
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Path to cses_imd_csv.zip")
    args = parser.parse_args()
    write_results(run(read(args.archive)))
