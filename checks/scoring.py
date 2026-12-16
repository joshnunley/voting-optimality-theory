"""Integer posterior comparisons for the all-size point-system characterization."""

import csv
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import lcm, prod
from pathlib import Path


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def group(scores, masses, points, direct):
    # All utility points are integers. Direct credibility is direct/3.
    assert len(scores) == len(masses)
    assert min(masses) > 0
    return list(map(tuple, scores)), list(masses), points, direct


def unit(m):
    return [tuple(int(i == j) for i in range(m)) for j in range(m)]


def cube(m):
    return list(product((0, 1), repeat=m))


def tilted(scores, theta, multiplier=1):
    return [2 ** (multiplier * dot(y, theta)) for y in scores]


def score_example(label, groups, largest, passing=True):
    m = len(groups[0][0][0])
    ballot_types = [len(rows) for rows, *_ in groups]
    den = lcm(*(sum(weights) for _, weights, _, _ in groups))
    mus = [0] * m
    pieces = []
    for rows, masses, _, r in groups:
        mu = [
            sum(w * y[k] for y, w in zip(rows, masses)) * (den // sum(masses))
            for k in range(m)
        ]
        mus = [u + (3 - r) * z for u, z in zip(mus, mu)]
        pieces.append(dict(zip(rows, masses)))
    states = Counter()
    for order in permutations(range(m)):
        # order assigns the original index at each observed position.
        inverse = tuple(order.index(i) for i in range(m))
        rates = tuple(
            tuple(w[tuple(y[i] for i in inverse)] for y in rows)
            for w, (rows, *_) in zip(pieces, groups)
        )
        states[rates, tuple(mus[i] for i in order)] += 1
    tested = tied = bad = lower = 0
    witness = None
    for n in range(1, largest + 1):
        sets = [combinations_with_replacement(range(k), n) for k in ballot_types]
        for c in product(*sets):
            tested += 1
            tally = [0] * m
            direct = [0] * m
            for (rows, _, weight, r), votes in zip(groups, c):
                for y in votes:
                    for j in range(m):
                        tally[j] += weight * rows[y][j]
                        direct[j] += r * den * rows[y][j]
            members = [j for j, v in enumerate(tally) if v == max(tally)]
            tied += len(members) > 1
            utility = [0] * m
            for (rates, mu), count in states.items():
                mass = count * prod(
                    prod(p[v] for v in votes) for p, votes in zip(rates, c)
                )
                for j in range(m):
                    utility[j] += mass * (direct[j] + n * mu[j])
            if min(utility[j] for j in members) < max(utility):
                bad += 1
                if len(members) == 1:
                    lower += 1
                if witness is None:
                    witness = c, tally, utility
    assert passing == (bad == 0), (label, bad, witness)
    if witness:
        print("first failure", label, witness)
    return label, m, len(groups), largest, tested, tied, bad, lower


def cycle():
    scores = cube(5)
    baseline = []
    for y in scores:
        z = [2 * v - 1 for v in y]
        baseline.append(
            10 + sum(z[i] * z[(i + 1) % 5] * z[(i + 2) % 5] for i in range(5))
        )
    assert len({p for p, y in zip(baseline, scores) if sum(y) == 3}) > 1
    law = [p * 4 ** y[0] for p, y in zip(baseline, scores)]
    num = [sum(w * y[j] for w, y in zip(law, scores)) for j in range(5)]
    assert num == [sum(law) * 4 // 5] + [sum(law) // 2] * 4
    return group(scores, law, 1, 1)


def checks():
    u = unit(4)
    veto = [tuple(1 - v for v in row) for row in u]
    for key, rows in (("first", u), ("last", veto)):
        yield score_example(key, [group(rows, [1, 2, 3, 9], 1, 1)], 10)
    rankings = list(permutations(range(3)))
    correct = tilted(rankings, (2, 1, 0))
    yield score_example("borda", [group(rankings, correct, 1, 1)], 9)
    changed = correct.copy()
    changed[0] *= 7
    yield score_example("altered rankings", [group(rankings, changed, 1, 1)], 9, False)
    scores = cube(4)
    approval = [
        2 ** sum(y) * pow(3, sum(y) % 2) * w
        for y, w in zip(scores, tilted(scores, (3, 2, 1, 0)))
    ]
    yield score_example("approval", [group(scores, approval, 1, 1)], 4)
    yield score_example("cyclic triples", [cycle()], 3)
    u = unit(3)
    a = group(u, [1, 2, 4], 1, 1)
    b = group(u, [1, 4, 16], 2, 2)
    yield score_example("two groups", [a, b], 8)
    yield score_example("unequal direct", [a, group(u, b[1], 2, 1)], 8, False)


def order_test():
    # Compare the prefix criterion to exact exponential assignments.
    m = 4
    orders = list(permutations(range(m)))
    totals = [t[::-1] for t in combinations_with_replacement(range(11), m) if t[0] == 0]
    tested = positives = detected = 0
    for theta in [(3, 2, 1, 0), (3, 1, 1, 0), (3, 3, 0, 0)]:
        arrays = []
        for t in totals:
            a = [[0] * m for _ in range(m)]
            for order in orders:
                likelihood = 2 ** dot(t, [theta[i] for i in order])
                for j, i in enumerate(order):
                    a[j][i] += likelihood
            arrays.append(a)
        for beta in product(range(5), repeat=m):
            if any(
                beta[i] != beta[i - 1] and theta[i] == theta[i - 1] for i in range(1, m)
            ):
                continue
            passed = all(j * beta[j] <= sum(beta[:j]) for j in range(1, m))
            positives += passed
            for a in arrays:
                scores = [dot(row, beta) for row in a]
                tested += 1
                if scores[0] < max(scores):
                    assert not passed
                    detected += 1
                    break
    print(
        "prefix comparisons, passing vectors, rejected vectors witnessed",
        tested,
        positives,
        detected,
    )
    assert positives + detected == 625 + 125 + 25


def main():
    path = Path(__file__).resolve().parents[1] / "results" / "scoring.csv"
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["case", "options", "groups", "max_per_group", "tested", "tied", "wrong", "wrong_unique_leader"]
        )
        for row in checks():
            w.writerow(row)
            print(*row, flush=True)
    order_test()


if __name__ == "__main__":
    main()
