"""Verify the upper bound in the two-voter approval theorem in paper/menus.tex.

Each cell consists of two simplexes of laws. The first row of the control
array tests comparison with the prior favorite at zero correlation. The
second row compares with the same action at the actual correlation floor.
All other rows test stationarity on the proposed supports. Entries use
integers throughout, with a common positive scale within each row.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from itertools import combinations_with_replacement as pairs

S = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1))
D = [(a - b, a - c) for a, b, c in S]
# Scale the pair probability and the odds of the perception floor.
K = 480
X0, XM, X1 = 160, 162, 165
L0, LM, L1 = 0, 20, 80
stats = Counter()


def aff(ind):
    if len(ind) < 3:
        return True
    (a, b), (c, d), (e, f) = [D[i] for i in ind]
    return (a - e) * (d - f) != (c - e) * (b - f)


def payoff(x, odds, i, j):
    votes = [a + b for a, b in zip(S[i], S[j])]
    top = max(votes)
    if abs(i - j) == 3 and max(i, j) < 6:
        w = [K - 2 * x if k == min(i, j) else x for k in range(3)]
    else:
        w = [K // votes.count(top) if v == top else 0 for v in votes]
    return w[1], w[2], odds * (top - votes[0]) + x


@lru_cache(None)
def polar(i, h, j, k, x, odds):
    """4K times the symmetric control for a pair of arguments per voter."""
    total = 0
    for a, b, c, d in ((i, j, h, k), (h, j, i, k), (i, k, h, j), (h, k, i, j)):
        w1, w2, t = T[x, odds, a, b]
        total += w1 * (D[c][0] + D[d][0]) + w2 * (D[c][1] + D[d][1]) - t
    return total


T = {
    (x, odds, i, j): payoff(x, odds, i, j)
    for i in range(7)
    for j in range(7)
    for x in (X0, XM, X1)
    for odds in (L0, LM, L1)
}


def cell(I, J):
    return [(i, h, j, k) for i, h in pairs(I, 2) for j, k in pairs(J, 2)]


def controls(I, J, params):
    args = cell(I, J)
    val0 = tuple(polar(*e, x, 0) for e in args for x in (X0, X1))
    val = tuple(polar(*e, x, odds) for e in args for x, odds in params)
    # Directional derivatives in the original face, elevated to degree
    # two in each argument to allow identical subdivision operations.
    deriv = []
    for choice in I[1:]:
        deriv.append(
            tuple(
                polar(choice, i, j, k, x, odds)
                - polar(I[0], i, j, k, x, odds)
                + polar(choice, h, j, k, x, odds)
                - polar(I[0], h, j, k, x, odds)
                for i, h, j, k in args
                for x, odds in params
            )
        )
    for choice in J[1:]:
        deriv.append(
            tuple(
                polar(i, h, choice, k, x, odds)
                - polar(i, h, J[0], k, x, odds)
                + polar(i, h, choice, j, x, odds)
                - polar(i, h, J[0], j, x, odds)
                for i, h, j, k in args
                for x, odds in params
            )
        )
    return (val0, val, *deriv)


@lru_cache(None)
def ops(n, m, side, a, b, width):
    # Replace vertex a by midpoint ab in p or q. Each new control is the
    # weighted sum (1,2,1) of three old controls, scaled by four.
    c = cell(range(n), range(m))
    pos = {e: i for i, e in enumerate(c)}
    inds = []
    t = 2 * side
    for e in c:
        d = list(e)
        u = e[t : t + 2]

        def index(seq, d=d):
            d[t : t + 2] = sorted(seq)
            return pos[tuple(d)] * width

        if a not in u:
            i = index(u)
            tri = i, i, i
        elif u == (a, a):
            tri = index((a, a)), index((a, b)), index((b, b))
        else:
            v = sum(u) - a
            tri = index((a, v)), index((b, v)), index((a, v))

        for j in range(width):
            inds.append(tuple(i + j for i in tri))
    return inds


def child(grid, n, m, side, a, b):
    out = []
    for ix, row in enumerate(grid):
        ind = ops(n, m, side, a, b, 2 if ix == 0 else 4)
        out.append(tuple(row[i] + 2 * row[j] + row[k] for i, j, k in ind))
    return out


def triangle(I):
    return tuple(tuple(int(k == i) for k in range(7)) for i in I)


def gaps(tr):
    return [min(sum(v[i] * D[i][k] for i in range(7)) for v in tr) for k in range(2)]


def longest(tr):
    return max(
        (
            (sum((x - y) ** 2 for x, y in zip(tr[i], tr[j])), i, j)
            for i, j in combinations(range(len(tr)), 2)
        ),
        default=(0, 0, 0),
    )


def split(tr, i, j):
    return tuple(
        tuple(a + b for a, b in zip(v, tr[j] if k == i else v))
        for k, v in enumerate(tr)
    )


def special(I, J, p, q):
    # Two analytic bounds in the paper cover the only tight regions.
    if J == (0,) and set(I) <= {0, 1, 2, 3} and not {1, 2}.issubset(I):
        return True
    if set(I) <= {0, 1, 2} and set(J) <= {0, 4, 5}:
        # .25<=u<=.36, v<=1/3
        return all(
            25 * 2 * (r[1] + r[2]) <= 36 * sum(r) and 2 * (r[1] + r[2]) >= sum(r)
            for r in p
        ) and all(3 * (r[4] + r[5]) <= 2 * sum(r) for r in q)
    return False


def visit(I, J, p, q, grid, depth=0):
    stats["nodes"] += 1
    stats["maxdepth"] = max(stats["maxdepth"], depth)
    if max(grid[0]) <= 0:
        stats["prior"] += 1
        return
    den1 = sum(p[0])
    den2 = sum(q[0])
    b = min(x * den2 + y * den1 for x, y in zip(gaps(p), gaps(q)))
    if 3 * b >= den1 * den2:
        if max(grid[1]) <= 0:
            stats["payoff"] += 1
            return
        if special(I, J, p, q) or special(J, I, q, p):
            stats["special"] += 1
            return
        if any(max(t) < 0 or min(t) > 0 for t in grid[2:]):
            stats["slope"] += 1
            return
    if depth >= 31:
        raise ArithmeticError(f"Unresolved supports {I}, {J} at depth {depth}")
    u, i1, j1 = longest(p)
    v, i2, j2 = longest(q)
    if u * den2**2 >= v * den1**2:
        assert u > 0
        for i, j in ((i1, j1), (j1, i1)):
            visit(
                I, J, split(p, i, j), q, child(grid, len(I), len(J), 0, i, j), depth + 1
            )
    else:
        for i, j in ((i2, j2), (j2, i2)):
            visit(
                I, J, p, split(q, i, j), child(grid, len(I), len(J), 1, i, j), depth + 1
            )


def flip(I):
    return tuple(sorted((0, 2, 1, 3, 5, 4, 6)[i] for i in I))


def run():
    stats.clear()
    sets = sorted([I for k in range(1, 4) for I in combinations(range(7), k) if aff(I)])
    for low, left, right in [(XM, L0, LM), (X0, LM, L1)]:
        params = tuple((x, odds) for x in (low, X1) for odds in (left, right))
        for I, J in pairs(sets, 2):
            if (I, J) > tuple(sorted((flip(I), flip(J)))):
                continue
            stats["roots"] += 1
            visit(I, J, triangle(I), triangle(J), controls(I, J, params))
    assert stats["nodes"] == 85598 and stats["maxdepth"] == 30
    print(
        f"Verified {stats['roots']} pairs of faces and parameter boxes in {stats['nodes']} cells."
    )
    print(dict(stats))


if __name__ == "__main__":
    run()
