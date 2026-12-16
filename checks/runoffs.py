"""Grade pairs and separately reported hypothetical runoff choices.

See notes/runoff-validation.md and checks/grades.py for the sources, licenses
and archive checksums. Output is aggregate only.
"""

import argparse
import csv
import hashlib
import io
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from typing import NamedTuple
from zipfile import ZipFile

import numpy as np
from grades import DIGEST, FILES, ROOT


class Sample(NamedTuple):
    key: tuple
    names: list
    persons: np.ndarray
    pairs: np.ndarray
    y: np.ndarray
    x: np.ndarray
    slider: np.ndarray


def load(directory, year):
    path = directory / f"{year}_online.zip"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST[year]
    with ZipFile(path) as z:

        def read(name):
            with z.open(f"votes/{name}.csv") as file:
                table = csv.reader(io.TextIOWrapper(file, encoding="utf8"))
                header = next(table)
                rows = list(table)
                assert header[0] == "id" and all(
                    len(rec) == len(header) for rec in rows
                )
                return header[1:], rows

        names, notes = read("notes")
        m = len(names)

        def form(rows):
            result = {r[0]: r[1:] for r in rows}
            assert len(result) == len(rows)
            return result

        opinions = form(notes)
        cols, rows = read("condorcet")
        assert cols == (["winner", "loser"] if year == 2017 else ["win", "loose"])
        duels = defaultdict(dict)
        repeats = Counter()
        for idx, w, l in rows:
            a, b = names.index(w), names.index(l)
            assert a != b
            pair = tuple(sorted((a, b)))
            if pair in duels[idx]:
                repeats[idx] += 1
            else:
                duels[idx][pair] = int(a < b)
        order = list(combinations(range(m), 2))
        print(
            year,
            len(rows),
            "responses,",
            sum(repeats.values()),
            "repeats,",
            len(duels),
            "respondents",
        )
        seen = set()

        def sample(files, levels, exclude=None, offset=0, label=None):
            tables = []
            for f in files:
                ca, data = read(f)
                assert ca == names
                tables.append(form(data))
            matched = sorted(set.intersection(*map(set, tables), set(duels)))
            if exclude is None:
                assert not set(matched) & seen
                seen.update(set.intersection(*map(set, tables)))
            else:
                matched = sorted(set(matched) - exclude)
                if len(matched) < 250:
                    print("Exclude", year, files, len(matched))
                    return
            status = []
            obs = []
            for person, idx in enumerate(matched):
                grades = [t[idx] for t in tables]
                raw = opinions.get(idx, [""] * m)
                games = duels[idx]
                counts = Counter(i for pair in games for i in pair)
                status.append(
                    (
                        all(all(g) for g in grades),
                        len(games) == 8
                        and len(counts) == m
                        and max(counts.values()) <= 2
                        and not repeats[idx],
                    )
                )
                for (a, b), y in games.items():
                    x = []
                    for j, row in enumerate(grades):
                        for t in (a, b):
                            val = (
                                float(row[t]) + (1 - j if exclude is None else offset)
                                if row[t]
                                else 0
                            )
                            assert val in range(levels)
                            x.append(int(val))
                    slider = (
                        np.sign(float(raw[a]) - float(raw[b]))
                        if raw[a] and raw[b]
                        else np.nan
                    )
                    obs.append([person, order.index((a, b)), y, *x, slider])
            obs = np.asarray(obs)
            print(
                levels,
                len(matched),
                "people,",
                len(obs),
                "unique answers,",
                sum(repeats[idx] for idx in matched),
                "repeats",
            )
            for mode, ok in zip(
                ("main", "complete", "eight"),
                (np.ones(len(matched), bool), *np.array(status).T),
            ):
                part = obs[ok[obs[:, 0].astype(int)]]
                _, persons = np.unique(part[:, 0], return_inverse=True)
                pairs = part[:, 1].astype(int)
                if np.min(np.bincount(pairs, minlength=len(order))) < 2:
                    assert exclude is not None
                    continue
                if exclude is not None:
                    if mode == "complete" or (mode == "eight" and levels != 2):
                        continue
                    mode = "new_" + label + "_" + mode
                yield Sample(
                    (year, levels, mode),
                    names,
                    persons,
                    pairs,
                    part[:, 2],
                    part[:, 3:-1].reshape(-1, len(files), 2).astype(int),
                    part[:, -1],
                )

        for levels, files in FILES[year].items():
            yield from sample(files, levels)
        yield from sample(("approval",), 2, seen, 0, "approval")
        for levels, files in FILES[year].items():
            for idx, f in enumerate(files):
                yield from sample(
                    (f,), levels, seen, 1 - idx, ("negative", "zero")[idx]
                )


def forecast(s, train=None):
    a, b = s.x.transpose(2, 0, 1)
    sign = np.sign(a - b)
    pred = (sign + 1) * 0.5
    if train is None:
        return pred
    ta, tb = train.x.transpose(2, 0, 1)
    for low, high in combinations(range(s.key[1]), 2):
        for l in range(2):
            over = (ta[:, l] == high) & (tb[:, l] == low)
            under = (ta[:, l] == low) & (tb[:, l] == high)
            prob = (train.y[over].sum() + (1 - train.y[under]).sum()) / (
                over.sum() + under.sum()
            )
            use = (np.maximum(a[:, l], b[:, l]) == high) & (
                np.minimum(a[:, l], b[:, l]) == low
            )
            pred[use, l] = 0.5 + sign[use, l] * (prob - 0.5)
    return pred


def summary(s, pred):
    out = []
    for col in range(pred.shape[1]):
        p = pred[:, col]
        has = np.isfinite(p)

        def sums(w, has=has):
            return np.bincount(s.pairs[has], w[has])

        n = sums(np.ones(len(p)))
        assert n.min() > 1
        e = p - s.y
        t = e * (p == 0.5)
        r = e * (p != 0.5)
        y = sums(s.y) / n
        target = np.sign(y - 0.5)
        choice = np.sign(sums(p - 0.5))
        mis = (1 - choice * target)[target != 0] / 2
        out.append(
            {
                "n": int(n.sum()),
                "lo": int(n.min()),
                "hi": int(n.max()),
                "individual": (sums(e**2) / n).mean(),
                "mean": np.mean((sums(e) / n) ** 2),
                "product": ((sums(e) ** 2 - sums(e**2)) / (n * (n - 1))).mean(),
                "wrong": mis.sum(),
                "elections": len(mis),
                "ties": (sums(p == 0.5) / n).mean(),
                "strict": (sums((p - 0.5) * (s.y - 0.5) < 0) / n).mean(),
                "tie_error": np.mean((sums(t) / n) ** 2),
                "strict_error": np.mean((sums(r) / n) ** 2),
                "cross": 2 * np.mean(sums(t) * sums(r) / n**2),
            }
        )
    return out


def rms(x):
    return np.sqrt(np.mean(x**2))


def context(n, high, same, y):
    """All inputs counts, y the observed number of first-candidate wins."""
    u = (high + same * 0.5) / n
    q = np.divide(high, n - same, out=np.full(n.shape, 0.5), where=n != same)
    w = 0.25 * u + 0.75 * q
    target = y / n
    err = np.maximum(0, np.abs(target - 0.5) - np.abs(u - 0.5))
    return rms(u - target), rms(w - target), rms(q - target), rms(err)


def aggregates(s, col, tag):
    def by(v):
        return np.bincount(s.pairs, v).astype(int)

    a, b = s.x[:, col, :].T
    n = by(np.ones(len(a)))
    high, same = by(a > b), by(a == b)
    y = by(s.y)
    y_tie = by(s.y * (a == b))
    errors = by(((a - b) * (s.y - 0.5)) < 0)
    size = np.zeros(len(n), int)
    for i, j in combinations(range(s.key[1]), 2):
        size += np.abs(by((a == i) & (b == j)) - by((a == j) & (b == i)))
    order = list(combinations(range(len(s.names)), 2))
    records = []
    both = by((a == 1) & (b == 1)) if s.key[1] == 2 else None
    for j, (first, second) in enumerate(order):
        records.append(
            dict(
                **tag,
                first=first + 1,
                second=second + 1,
                n=n[j],
                wins=y[j],
                higher=high[j],
                equal=same[j],
                wins_equal=y_tie[j],
                flips=errors[j],
                imbalance=size[j],
                approved_both=both[j] if both is not None else "",
            )
        )
    base, w, proportional, _ = context(n, high, same, y)
    bound = rms(np.maximum(0, np.abs(y / n - 0.5) - size / (2 * n)))
    broad = rms(np.maximum(0, np.abs(y / n - 0.5) - (n - same) / (2 * n)))
    q = np.divide(high, n - same, out=np.full(n.shape, 0.5), where=n != same)
    pred = 0.5 + 0.75 * (q - 0.5)
    single = np.where(a == b, pred[s.pairs], (a > b).astype(float))
    person = np.sqrt(np.mean(np.bincount(s.pairs, (single - s.y) ** 2) / n))
    tied = same > 0
    p = y_tie[tied] / same[tied]
    row = {
        "split": base,
        "context": w,
        "only_strict": proportional,
        "bound": bound,
        "broad": broad,
        "tied_pairs": int(tied.sum()),
        "no_strict": int(sum(n == same)),
        "unreachable": int(sum(np.abs(2 * y - n) > n - same)),
        "tied_split": rms(p - 0.5),
        "tied_context": rms(p - pred[tied]),
        "individual_context": person,
    }
    return row, records


def resample(s, num=2000):
    # Common resampling weights for the two forms and every reported pair.
    rng = np.random.default_rng(496213 + sum(map(ord, str(s.key))))
    N = int(s.persons.max()) + 1
    size = int(s.pairs.max()) + 1
    codes = [
        6 * s.pairs + 2 * (1 + np.sign(a - b)) + s.y.astype(int)
        for a, b in s.x.transpose(1, 2, 0)
    ]
    values = []
    for _ in range(num):
        ww = np.bincount(rng.integers(0, N, N), minlength=N)[s.persons]
        rows = []
        for code in codes:
            bins = np.bincount(code, weights=ww, minlength=size * 6).reshape(-1, 3, 2)
            n = bins.sum((1, 2))
            if np.min(n) < 2:
                break
            high = bins[:, 2, :].sum(1)
            same = bins[:, 1, :].sum(1)
            y = bins[:, :, 1].sum(1)
            flips = bins[:, 0, 1] + bins[:, 2, 0]
            individual = np.sqrt(np.mean((flips + 0.25 * same) / n))
            split, w, strict, bound = context(n, high, same, y)
            broad = rms(np.maximum(0, np.abs(y / n - 0.5) - (n - same) / (2 * n)))
            rows.append(
                [individual, split, bound - w, split - w, broad - w, strict - w]
            )
        if len(rows) == len(codes):
            values.append(rows)
    b = np.array(values)
    if len(codes) == 1:
        for variable, series in zip(
            (
                "bound_minus_context",
                "split_minus_context",
                "broad_minus_context",
                "strict_minus_context",
            ),
            b[:, 0, 2:].T,
        ):
            yield {
                "metric": variable,
                "valid": len(series),
                "low": np.percentile(series, 2.5),
                "high": np.percentile(series, 97.5),
            }
    else:
        for variable, series in zip(
            ("individual_zero_minus_negative", "group_zero_minus_negative"),
            (b[:, 1, :2] - b[:, 0, :2]).T,
        ):
            yield {
                "metric": variable,
                "valid": len(series),
                "low": np.percentile(series, 2.5),
                "high": np.percentile(series, 97.5),
            }


def independent(directory, year, samples):
    """Forecast the answers in the paired samples using all other Approval forms."""
    with ZipFile(directory / f"{year}_online.zip") as z:

        def read(f):
            with z.open(f"votes/{f}.csv") as stream:
                table = csv.reader(io.TextIOWrapper(stream, encoding="utf8"))
                assert next(table)[1:] == samples[0].names
                return {r[0]: r[1:] for r in table}

        use = read("approval")
        for a, b in FILES[year].values():
            for i in set(read(a)) & set(read(b)):
                use.pop(i, None)
    marks = np.array([[float(x or 0) for x in row] for row in use.values()])
    assert set(marks.flat) == {0, 1}
    ix = list(combinations(range(marks.shape[1]), 2))
    counts = np.array(
        [
            (np.sum(marks[:, a] > marks[:, b]), np.sum(marks[:, a] == marks[:, b]))
            for a, b in ix
        ]
    )
    high, same = counts.T
    n = np.full(len(ix), len(use))
    wins = sum(np.bincount(s.pairs, s.y) for s in samples)
    tot = sum(np.bincount(s.pairs) for s in samples)
    details = [
        {
            "year": year,
            "first": a + 1,
            "second": b + 1,
            "ballots": n[j],
            "higher": high[j],
            "equal": same[j],
            "approved_both": int(marks[:, a] @ marks[:, b]),
            "wins": int(wins[j]),
            "answers": int(tot[j]),
        }
        for j, (a, b) in enumerate(ix)
    ]
    u, w, q, bound = context(n, high, same, n * wins / tot)
    broad = rms(np.maximum(0, np.abs(wins / tot - 0.5) - (n - same) / (2 * n)))
    return {
        "year": year,
        "ballots": n[0],
        "respondents": sum(1 + s.persons.max() for s in samples),
        "answers": int(tot.sum()),
        "split": u,
        "context": w,
        "only_strict": q,
        "bound": bound,
        "broad": broad,
    }, details


def save(name, rows):
    with (ROOT / "results" / f"runoffs-{name}.csv").open(
        "w", encoding="utf8", newline=""
    ) as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {k: (f"{v:.12g}" if isinstance(v, float) else v) for k, v in r.items()}
            )


def produce(directory):
    book = {}
    groups, raw, second, bootstrap, transfer = [], [], [], [], []
    details = []
    for year in [2017, 2022]:
        paired = []
        for s in load(directory, year):
            _, k, mode = s.key
            test = mode.startswith("new")
            key = {
                "year": year,
                "levels": k,
                "sample": mode,
                "people": 1 + s.persons.max(),
            }
            if mode == "main":
                paired.append(s)
            if not test and year == 2017:
                book[k, mode] = s
            pred = forecast(s)
            labels = [mode.split("_")[1]] if test else ["negative", "zero"]
            for col, (tag, results) in enumerate(zip(labels, summary(s, pred))):
                info = dict(**key, label=tag)
                row, records = aggregates(s, col, info)
                groups.append(dict(**info, **results, **row))
                raw.extend(records)
            if not test:
                extra = [((s.slider + 1) / 2)[:, None]]
                methods = ["slider"]
                if year == 2022:
                    extra.append(forecast(s, book[k, mode]))
                    methods += ["trained_negative", "trained_zero"]
                for tag, results in zip(methods, summary(s, np.column_stack(extra))):
                    second.append(dict(**key, label=tag, **results))
            if mode in ("main", "complete", "new_approval_main", "new_approval_eight"):
                for r in resample(s):
                    bootstrap.append(dict(**key, **r))
        row, data = independent(directory, year, paired)
        transfer.append(row)
        details.extend(data)
    save("separate", details)
    save("summary", groups)
    save("pairs", raw)
    save("secondary", second)
    save("bootstrap", bootstrap)
    save("transfer", transfer)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    produce(parser.parse_args().directory)
