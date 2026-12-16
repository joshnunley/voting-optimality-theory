"""Finite games for 'Voting with hidden interactions'. Standard library only.

Matrix entries are welfare losses relative to a specified rival package. The
small-game solver uses exact vertex enumeration and verifies both sides of a
saddle point. For larger games the same matrix can be given to an LP solver.
"""
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path


def game(scores, distance, rows):
    """Rows partition first packages by the commitments they leave behind."""
    return tuple(tuple(s - max(scores[x] - distance[x][y] for x in row)
                       for y, s in enumerate(scores)) for row in rows)


def solve_system(matrix):
    """Gauss-Jordan elimination of an augmented square linear system."""
    a = [list(map(Q, row)) for row in matrix]
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return None
        a[i], a[j] = a[j], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(len(a)):
            if i != j and a[j][i]:
                a[j] = [v - a[j][i] * w for v, w in zip(a[j], a[i])]
    return [row[-1] for row in a]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def primal(cost):
    """Find an optimal row lottery by enumerating basic feasible solutions."""
    n, m = len(cost), len(cost[0])
    best = None
    for k in range(1, min(n, m) + 1):
        for support in combinations(range(n), k):
            for active in combinations(range(m), k):
                eq = [[cost[i][j] for i in support] + [-1, 0] for j in active]
                sol = solve_system(eq + [[1] * k + [0, 1]])
                if sol is None or min(sol[:-1]) < 0:
                    continue
                p = [Q(0)] * n
                for i, prob in zip(support, sol):
                    p[i] = prob
                value = max(dot(p, col) for col in zip(*cost))
                if best is None or value < best[0]:
                    best = value, tuple(p)
    return best


def solve(cost):
    value, p = primal(cost)
    neg, q = primal(tuple(tuple(-a for a in col) for col in zip(*cost)))
    assert neg == -value and sum(p) == sum(q) == 1
    assert max(dot(p, col) for col in zip(*cost)) == value
    assert min(dot(q, row) for row in cost) == value
    return value, p, q


def admissible_shifts(distance):
    # Integer, normalized at the minimum. Any such shift can be made decisive
    # at the second vote by adding the same sufficiently large constant.
    n = len(distance)
    for u in product(range(max(map(max, distance)) + 1), repeat=n):
        if min(u) == 0 and all(abs(u[x] - u[y]) <= distance[x][y]
                               for x, y in combinations(range(n), 2)):
            yield u


def check_overlap():
    xs = list(product(range(2), repeat=2))
    rows = ((0, 1), (2, 3))  # second bit reopens
    cases = trials = 0
    for a, b in [(1, 0), (0, 2), (1, 1), (1, 2)]:
        d = [[a * (x != z) + b * (r != s) for z, s in xs] for x, r in xs]
        shifts = list(admissible_shifts(d))
        worst = 0
        for v in product((-1, 0, 1), repeat=4):
            matrix = game(v, d, rows)
            value, p, q = solve(matrix)
            worst = max(worst, value)
            # Directly offer every legal integer completion to the final voter.
            # The hidden layer has a common bonus of 10, so it always wins.
            losses = []
            for u in shifts:
                final = [max(max(v[i], v[i] + 10 + u[i]) for i in row) for row in rows]
                losses.append([max(final) - w for w in final])
            assert max(dot(p, loss) for loss in losses) == value
            # A mixture of explicit completions must defeat BOTH pure rows.
            realized = []
            for y in range(4):
                u = tuple(max(d[y]) - dist for dist in d[y])
                realized.append(losses[shifts.index(u)])
            assert min(dot(q, row) for row in zip(*realized)) == value
            cases += 1
            trials += len(losses)
        assert worst == Q(a + b, 2)
    print(f"Overlapping votes: {cases} exact saddle points, {trials} table completions.")


def check_margins():
    for d in range(1, 7):
        for gap in range(-9, 10):
            value, p, _ = solve(game([0, gap], [[0, d], [d, 0]], [[0], [1]]))
            assert p[1] == min(1, max(0, Q(d + gap, 2 * d)))
            assert value == max(0, Q(d*d - gap*gap, 2*d))
    # Distinct row sizes and a nonconstant distance.
    d = [[abs(x - y) for x in range(4)] for y in range(4)]
    rows = [[0], [1, 2], [3]]
    assert solve(game([0] * 4, d, rows))[0] == 1
    assert solve(game([0, -2, -2, 0], d, rows))[0] == Q(3, 2)
    print("Binary margins: 114 exact minimax lotteries and values.")


def check_horizon():
    # Every deterministic choice before the final switch is just a vector
    # since every voter reports the same flat ballot until then.
    for sizes in [(2, 2), (2, 3, 2), (3, 3, 2, 2)]:
        plans = list(product(*(range(k) for k in sizes)))
        def distance(x, y):
            return sum(t * (i != j) for t, (i, j) in enumerate(zip(x, y), 1))
        stakes = sum(range(1, len(sizes) + 1))
        pay = [[max(0, stakes + 1 - distance(x, y)) for y in plans] for x in plans]
        target = sum(t * (1 - Q(1, k)) for t, k in enumerate(sizes, 1))
        for row in pay + list(zip(*pay)):
            assert stakes + 1 - Q(sum(row), len(plans)) == target
    print("Common last switch: matching bounds for 4, 12 and 36 early plans.")


def examples():
    rows = ((0, 1), (2, 3))
    xs = list(product(range(2), repeat=2))
    d = [[(x != z) + 2 * (r != s) for z, s in xs] for x, r in xs]
    out = Path(__file__).resolve().parents[1] / "results" / "hidden-interactions.csv"
    with out.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["v00", "v01", "v10", "v11", "probability_first_bit_1",
                         "minimax_regret", "best_deterministic_regret"])
        for v in [(3, 0, 0, 3), (3, 0, 0, 2), (3, 2, 1, 2), (3, 3, 2, 2),
                  (0, 0, 0, 0), (2, 0, 0, 4)]:
            matrix = game(v, d, rows)
            value, p, _ = solve(matrix)
            writer.writerow([*v, p[1], value, min(map(max, matrix))])


if __name__ == "__main__":
    check_overlap()
    check_margins()
    check_horizon()
    examples()
