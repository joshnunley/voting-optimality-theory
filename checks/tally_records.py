"""Exact separations of partial tallies for two three-candidate ranking systems."""

import csv
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path


# a + b sqrt(2) is represented by (a, b). No floating-point comparisons.
def sign(a, b):
    if b == 0 or a * a > 2 * b * b:
        return (a > 0) - (a < 0)
    return (b > 0) - (b < 0)


def leaders(x):
    return sum(
        1 << i
        for i, (a, b) in enumerate(x)
        if all(sign(a - c, b - d) >= 0 for c, d in x)
    )


def add(x, y):
    return tuple((a + c, b + d) for (a, b), (c, d) in zip(x, y))


def rotate_twice(x):
    return add(x[1:] + x[:1], x[2:] + x[:2])


def tallies(points, k):
    ballots = list(permutations(points))
    return {
        tuple(
            (sum(v[i][0] for v in votes), sum(v[i][1] for v in votes)) for i in range(3)
        )
        for votes in combinations_with_replacement(ballots, k)
    }


def separate(points, k):
    totals = tallies(points, k)
    prefixes = [(add(x, x), rotate_twice(x)) for x in totals]
    pairs = 0
    winners = {}

    def final_winners(x):
        # Remove the common score before caching.
        a, b = x[-1]
        z = tuple((c - a, d - b) for c, d in x)
        if z not in winners:
            winners[z] = leaders(z)
        return winners[z]

    for (left, a), (right, b) in combinations(prefixes, 2):
        suffix = add(a, b)
        x = final_winners(add(left, suffix))
        y = final_winners(add(right, suffix))
        assert x and y and not (x & y)
        pairs += 1
    assert pairs == len(totals) * (len(totals) - 1) // 2
    return len(totals), pairs


def main():
    path = Path(__file__).resolve().parents[1] / "results" / "tally-records.csv"
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["points", "past", "remaining", "required_at_least", "separations"])
        for label, first in [("Borda", (2, 0)), ("sqrt2", (0, 1))]:
            for k in range(1, 7):
                states, pairs = separate([first, (1, 0), (0, 0)], k)
                row = label, 2 * k, 4 * k, states, pairs
                w.writerow(row)
                print(*row, flush=True)


if __name__ == "__main__":
    main()
