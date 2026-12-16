"""Regret on the PrefLib APA rank profiles, dataset 00028.

Data reference: S. Popov, A. Popova and M. Regenwetter, Consensus formation
in organizations, Decision 1, 123-146. See the source page and attribution at
https://preflib.github.io/PrefLib-Jekyll/dataset/00028
Raw ballots remain outside version control. Use --directory to read local
.soi files, or omit it to fetch the originals verified against Git blob IDs.
"""

import argparse
import csv
import hashlib
import warnings
from collections import Counter
from itertools import permutations
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://raw.githubusercontent.com/PrefLib/PrefLib-Data/main/datasets/00028%20-%20apa/"
BLOBS = [
    "ecd12b6b6ac840acb69257bafc9b51036ba47760",
    "b0985dba3fbc691ecd8e22a1a789ccbedd76a7ee",
    "71a5706358a848e4c647cb925f805e444efb6768",
    "d04322125d151f75a550096d163c6660453c8102",
    "eec9093890bef63a7eb7835a3c66ac67c29206de",
    "9cd0c278726043518b7c350929935df3614b11b0",
    "d6efa204deeb6d69fde665be1fd91647da679402",
    "0e26a5acf7ecc4c2edd1136df5bfe180c628ccda",
    "cffbb289a8b1e003d60418bc02f9bd4296f589b8",
    "92911cc254a568282eac88e947ca07386e1a0e36",
    "7119ac6a5453b8ba7054cc14f07b29dd161a8585",
    "81cc76817d3ead558e71966f65bb6e51eaa0797a",
]
M = 5
IDS = np.arange(M)
ORDERS = list(permutations(range(M)))


def read_election(number, directory):
    name = f"00028-{number:08d}.soi"
    if directory is None:
        with urlopen(BASE + name, timeout=30) as f:
            data = f.read()
    else:
        data = (directory / name).read_bytes()
    blob = b"blob " + str(len(data)).encode() + b"\0" + data
    if hashlib.sha1(blob).hexdigest() != BLOBS[number - 1]:
        raise ValueError(f"File differs from the verified PrefLib version: {name}")
    profile = Counter()
    n = None
    for line in data.decode().splitlines():
        if line.startswith("# NUMBER VOTERS:"):
            n = int(line.split(":")[-1])
        if line.startswith("#") or not line.strip():
            continue
        count, labels = line.split(":")
        order = tuple(int(x) - 1 for x in labels.split(","))
        assert len(set(order)) == len(order) and set(order) <= set(range(M))
        profile[order] += int(count)
    assert sum(profile.values()) == n
    return profile


def games(profile, arbitrary):
    """All binding responses as the defender's probability order varies.

    If an omitted rival can enter the prefix, put it first among omissions.
    Fill remaining places by *increasing* probability. Compute the coefficients
    in each region, then impose their union globally.
    """
    n = sum(profile.values())
    orderings = ORDERS if arbitrary else [ORDERS[0]]
    shape = (len(orderings), M, M - 1, M)
    positive = np.zeros(shape, dtype=int)
    negative = np.zeros(shape, dtype=int)
    personal = np.zeros((M, M), dtype=int)
    for ballot, count in profile.items():
        ranks = np.full(M, M)
        ranks[list(ballot)] = np.arange(1, len(ballot) + 1)
        pair = ranks[:, None] < ranks
        if arbitrary:
            missing = ~np.isin(IDS, ballot)
            pair |= missing[:, None] & missing & ~np.eye(M, dtype=bool)
        personal += count * pair
        if not arbitrary or len(ballot) >= M - 1:
            membership = ranks[:, None] <= np.arange(1, M)
            chosen = membership.T[None, :, :]
            positive += count * (membership[:, :, None] & ~chosen)
            negative += count * (~membership[:, :, None] & chosen)
            continue
        # The same strictly partial ballot is counted in all 120 regions.
        for rival in IDS:
            prefix = ballot if rival in ballot else (*ballot, rival)
            complete = np.array(
                [
                    (*prefix, *(x for x in order if x not in prefix))
                    for order in orderings
                ]
            )
            rank = complete.argsort(axis=1)
            hits = rank[:, None, :] < np.arange(1, M)[None, :, None]
            support = hits[:, :, rival, None]
            positive[:, rival] += count * (support & ~hits)
            negative[:, rival] += count * (~support & hits)
    yield "personal", personal / n
    for floor in (0, 0.5, 0.75, 1):
        rows = (positive - floor * negative).reshape(-1, M)
        yield str(floor), np.unique(rows, axis=0) / n


def solve(game):
    k, m = game.shape
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options.*", category=OptimizeWarning
        )
        result = linprog(
            [0] * m + [1],
            np.c_[game, -np.ones(k)],
            np.zeros(k),
            [[1] * m + [0]],
            [1],
            bounds=[(0, None)] * m + [(None, None)],
            method="highs",
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
    assert result.success, result.message
    p = np.maximum(result.x[:-1], 0)
    q = np.maximum(-result.ineqlin.marginals, 0)
    p /= sum(p)
    q /= sum(q)
    value = max(game @ p)
    assert -1e-10 <= value - min(q @ game) < 1e-8
    return value, p


def summarize(profile, mode, year):
    n = sum(profile.values())
    approvals = np.zeros((M - 1, M), dtype=int)
    for ballot, count in profile.items():
        for k in range(1, M):
            approvals[k - 1, list(ballot[:k])] += count
    bucklin = next((row for row in approvals if 2 * max(row) >= n), approvals[-1])
    tally = [approvals[0], approvals.sum(axis=0), bucklin]
    for model, game in games(profile, mode != "tied"):
        value, p = solve(game)
        loss = [np.max(game @ (v == v.max()) / sum(v == v.max())) for v in tally]
        deterministic = min(game.max(axis=0))
        assert value <= deterministic + 1e-8
        yield [year, mode, n, model, value, deterministic, *loss, *p]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--directory", type=Path)
    args = parser.parse_args()
    header = [
        "year",
        "mode",
        "voters",
        "model",
        "optimal",
        "deterministic",
        "plurality",
        "borda",
        "bucklin",
        "p1",
        "p2",
        "p3",
        "p4",
        "p5",
    ]
    rows = []
    for number in range(1, 13):
        profile = read_election(number, args.directory)
        full = Counter({r: k for r, k in profile.items() if len(r) >= M - 1})
        schemes = {"tied": profile, "unknown": profile, "complete": full}
        for depth in (1, 2, 3):
            short = Counter()
            for r, k in full.items():
                short[r[:depth]] += k
            schemes[f"top{depth}"] = short
        values = {}
        for mode, part in schemes.items():
            for row in summarize(part, mode, 1997 + number):
                values[mode, row[3]] = row[4]
                rows.append([*row[:4], *(f"{v:.11f}" for v in row[4:])])
        for mode in schemes:
            curve = [values[mode, s] for s in ("personal", "0", "0.5", "0.75", "1")]
            assert np.max(np.diff(curve)) < 1e-8
        for s in ("personal", "0", "0.5", "0.75", "1"):
            assert (
                np.max(
                    np.diff(
                        [values[m, s] for m in ("top1", "top2", "top3", "complete")]
                    )
                )
                < 1e-8
            )
            assert values["tied", s] <= values["unknown", s] + 1e-8
        print(1997 + number, sum(profile.values()), sum(full.values()), flush=True)
    with (ROOT / "results" / "rank-data.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


if __name__ == "__main__":
    main()
