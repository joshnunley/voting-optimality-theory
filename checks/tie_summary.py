"""Recompute the held-out results from the public study-level summaries."""

import csv
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import fmean

RESULTS = Path(__file__).resolve().parents[1] / "results"


def rows(name):
    with (RESULTS / f"ties-{name}.csv").open() as f:
        yield from csv.DictReader(f)


def sample(row):
    return row["item"], row["mode"], row["block"]


def close(x, y):
    assert isclose(float(x), float(y), rel_tol=1e-7, abs_tol=2e-8), (x, y)


def reduction(part, target, first="cube", second="flat"):
    def total(rule):
        return sum(float(r[f"{target}_{rule}"]) for r in part)

    return 1 - total(first) / total(second)


def main():
    groups = defaultdict(list)
    votes = defaultdict(list)
    gaps = defaultdict(list)
    for row in rows("splits"):
        groups[sample(row)].append(row)
        assert int(row["directions"]) == 40 and int(row["n"]) >= 500
    for row in rows("tallies"):
        votes[sample(row), row["rule"]].append(row)
        assert (float(row["loss"]) > 0) == (row["wrong"] == "1")
    for row in rows("gaps"):
        gaps[sample(row), row["study"]].append(row)
    assert len(groups) == 12
    for key, part in groups.items():
        assert len({r["study"] for r in part}) == len(part)
        for r in part:
            detail = gaps[key, r["study"]]
            assert len(detail) == int(r["m"]) - 1
            n = int(r["n"])
            q = [(float(z["tied"]) * n + 0.5) / (n + 1) for z in detail]
            fits = [a ** (-1 / 3) - 1 for a in q]
            strict = [v / (1 - a) for a, v in zip(q, fits)]
            for z, f, d in zip(detail, fits, strict):
                close(z["pred_all"], f / fmean(fits))
                close(z["pred_positive"], d / fmean(strict))
                close(z["gap"], float(z["strict_gap"]) * (1 - float(z["tied"])))
    for r in rows("summary"):
        key = sample(r)
        part = groups[key]
        assert len(part) == int(r["studies"])
        assert len({z["polity"] for z in part}) == int(r["polities"])
        assert sum(int(z["n"]) for z in part) == int(r["respondents"])
        metric, method, value = r["metric"], r["method"], r["estimate"]
        if metric in ("positive", "all"):
            close(value, reduction(part, metric, method))
        elif metric.endswith("_vs_template"):
            close(value, reduction(part, metric.split("_")[0], method, "template"))
        else:

            def mean_score(col, rule, group=key):
                return fmean(float(v[col]) for v in votes[group, rule])

            if metric == "rms_reduction":
                close(value, 1 - mean_score("rms", "cube") / mean_score("rms", method))
            elif metric == "loss_minus_cube":
                close(value, mean_score("loss", method) - mean_score("loss", "cube"))
            else:
                close(value, mean_score(metric, method))
    key = ("party", "main", "validation")
    tests = groups[key]
    assert len(tests) == 50 and sum(int(z["n"]) for z in tests) == 65195
    assert sum(int(r["m"]) - 1 for r in tests) == len(list(rows("example"))) == 290
    assert (
        sum(float(r["positive_cube"]) < float(r["positive_flat"]) for r in tests) == 41
    )
    assert (
        sum(float(r["positive_cube"]) < float(r["positive_template"]) for r in tests)
        == 38
    )
    leave = [
        reduction([a for a in tests if a["polity"] != p], "positive")
        for p in {a["polity"] for a in tests}
    ]
    print(
        "Positive gap fit",
        reduction(tests, "positive"),
        "omitting a polity",
        min(leave),
        max(leave),
    )
    print("Omitting first gap", reduction(list(rows("later")), "positive"))
    assert sum(int(z["wrong"]) for z in votes[key, "cube"]) == 5
    assert sum(int(z["wrong"]) for z in votes[key, "borda"]) == 4
    cross = [a for a in rows("transfer") if a["source"] != "slider"]
    assert len(cross) == 8 and all(float(a["cube"]) > float(a["borda"]) for a in cross)


if __name__ == "__main__":
    main()
