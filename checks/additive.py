"""Rational certificates for additive distortion under a utility budget.

No random inputs, third-party packages, polynomial libraries or LP solvers.
The proof specifies the finite domains used in each enumeration.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations
from math import comb

RATE = F(3, 25)
HARD = F(18, 65)
LO = F(27830159364469009, 10**17)
HI = LO + F(1, 10**17)
NAMES = range(3)
ORDERS = list(permutations(NAMES))


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for rest in compositions(n - i, k - 1):
                yield (i,) + rest


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def solve(a, b):
    """Gauss-Jordan elimination, returning None on singular systems."""
    n = len(b)
    mat = [[*map(F, r), F(y)] for r, y in zip(a, b, strict=True)]
    for j in range(n):
        k = next((i for i in range(j, n) if mat[i][j]), None)
        if k is None:
            return None
        mat[j], mat[k] = mat[k], mat[j]
        row = mat[j] = [x / mat[j][j] for x in mat[j]]
        for i in range(n):
            if i != j and mat[i][j]:
                mat[i] = [x - mat[i][j] * y for x, y in zip(mat[i], row, strict=True)]
    return tuple(row[-1] for row in mat)


def quintic(w):
    return (((5 * w + 42) * w + 5348) * w + 93960) * w * w - 1728 * w - 6912


def quartic(w):
    return [
        8,
        4 * w + 8,
        w * w + 28 * w - 24,
        6 * w * w + 28 * w - 8,
        9 * w * w - 60 * w + 16,
    ]


def check_quintic():
    assert F(2783, 10000) < LO < HI < F(28, 100)
    assert quintic(LO) < 0 < quintic(HI)
    # Verify the discriminant identity by interpolation. Its degree in w
    # is at most 12 because the discriminant has degree six in coefficients.
    for w in range(13):
        a, b, c, d, e = quartic(w)
        i = 12 * a * e - 3 * b * d + c * c
        j = 72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c**3
        assert (4 * i**3 - j * j) == -27 * (69657034752 // 9**6) * w * w * quintic(w)
    print("Sharp constant between", LO, "and", HI)


def quadratic_max(hess, linear, allowed):
    """Maximize p'Hp/2 + d'p over a face of the simplex and all subfaces."""
    best = F(-1)
    for length in range(1, len(allowed) + 1):
        for face in combinations(allowed, length):
            h = [[hess[i][j] for j in face] for i in face]
            d = [linear[i] for i in face]
            result = solve(
                [r + [-1] for r in h] + [[1] * length + [0]], [-x for x in d] + [1]
            )
            if result is not None and min(result[:-1]) >= 0:
                best = max(best, (dot(result[:-1], d) + result[-1]) / 2)
    return best


def affine(m, zero=None, missing=False):
    hess = [[F(int(i != j), 1 + min(i, j)) for i in range(m)] for j in range(m)]
    linear = [
        sum(RATE / (j + 1) for j in range(i) if not (missing and j == zero))
        for i in range(m)
    ]
    return quadratic_max(hess, linear, [i for i in range(m) if i != zero]) / (
        1 + RATE * (m - missing)
    )


def prefix_bound(g, ell, rate=RATE, places=4):
    n = g + 1
    hess = [[F(int(i != j), 1 + min(i, j)) for i in range(n)] for j in range(n)]
    linear = [sum(rate / (j + 1) for j in range(i)) for i in range(n)]
    hess[-1][-1] = F(2 * (ell - 1), (1 + places) * ell)
    linear[-1] += rate * (ell - 1) / (1 + places)
    return quadratic_max(hess, linear, range(n)) / (1 + rate * (g + ell))


def check_quadratics():
    first = [affine(m) for m in range(1, 6)]
    assert first == [0, F(196, 775), F(1661, 5950), F(17267, 62900), F(55073, 209000)]
    assert max(affine(m, j) for m in range(2, 5) for j in range(m)) < F(27, 100)
    assert max(affine(m, 0) for m in (4, 5)) < F(22, 100)
    assert max(affine(4, 1, flag) for flag in (True, False)) == F(10833, 40700)
    assert max(affine(5, 1, flag) for flag in (True, False)) < F(26, 100)
    assert (first[2] + F(10833, 40700)) / 2 < F(3, 11)
    assert (3 * first[3] + first[4]) / 4 < F(3, 11)
    assert (3 * first[2] + F(1, 4)) / 4 < F(3, 11)
    assert (F(683, 1625) + 3 * RATE**2 * F(2, 3)) / (1 + 6 * RATE) < F(262, 1000)
    # Conditional maxima at the two endpoints outside the central interval.
    for b, c, d in [(3000, 1384, 6800), (2350, 3481, 13600), (3400, 3136, 13600)]:
        l = F(22, 100) * (1 + 3 * RATE) - RATE
        r = F(44, 100) * (1 + 3 * RATE) - RATE
        assert l < F(b, 8750) < r
        assert all((-4375 * x * x + b * x + c) / d < HARD for x in (l, r))
    print("Full ballots", first)
    for g in range(5):
        row = []
        for ell in range(1, 6):
            val = prefix_bound(g, ell)
            if g == 2 and ell == 1:
                assert val == first[2]
            else:
                assert val < F(2783, 10000)
            row.append(val)
        print("Top four, g =", g, *row)
    assert F(1, 150) + RATE / 5 < F(2783, 10000) * RATE


def check_short_ballots():
    rate = F(1, 9)
    maxima = [
        max(prefix_bound(g, ell, rate, 3) for ell in range(1, 9)) for g in range(4)
    ]
    assert maxima == [F(7, 32), F(147, 520), F(15, 52), F(19321, 67392)]
    assert F(1, 4 * 8 * 9) + rate / 4 < rate * max(maxima)
    assert max(maxima) - F(2, 7) == F(1, 364)
    assert F(1, 4) + F(5, 6 * 24) < F(2, 7)
    print("Three ranks, row maxima", maxima)
    # Two places. Test all choices of displayed weights with uniform tails.
    for d in range(1, 13):
        for i, j, k in compositions(d, 3):
            for size in range(1, 6):
                q = [F(i, d), F(j, d)] + [F(k, d * size)] * size
                # The largest feasible threshold over every active prefix.
                levels = sorted(q, reverse=True)
                a = max(
                    (3 * sum(levels[:r]) - 1) / (2 * r) for r in range(1, len(q) + 1)
                )
                p = [max(z / 2, 2 * z - a) for z in q]
                assert sum(p) == 1
                inner = dot(q, p)
                assert inner >= a
                x, y = q[:2]
                u, v = p[:2]
                loss = (
                    x * (1 - u)
                    + y * (1 - u - v) / 2
                    + sum(t * (1 - u - v - b) for t, b in zip(q[2:], p[2:])) / 3
                )
                assert (
                    1 - 3 * loss
                    == (inner - a)
                    + (u - 2 * x + a)
                    + (v - y / 2)
                    + (x + y / 2) * (u - v)
                    >= 0
                )
    print("Two ranks, threshold and residual identities verified")


def core_weights(q):
    a, b, c = q
    return (
        a * (1 - a) - b * c / 2,
        (a * a - a - b * b + 2 * b) / 2,
        (2 * a * a + a * c - 2 * a + 3 * c) / 4,
    )


def interpolate(values):
    """Recover all coefficients of the homogeneous cubic from ten values."""
    nodes = list(compositions(3, 3))
    mat = [[a**i * b**j * c**k for i, j, k in nodes] for a, b, c in nodes]
    return dict(zip(nodes, solve(mat, values), strict=True))


def coefficients(values):
    # Multiply by the fourth power of the sum of the three variables.
    terms = interpolate(values)
    out = {}
    for (i, j, k), z in terms.items():
        for a, b, c in compositions(4, 3):
            exp = i + a, j + b, k + c
            out[exp] = out.get(exp, F(0)) + z * comb(4, a) * comb(4 - a, b)
    return out


def barycentric():
    for i, j, k in compositions(3, 3):
        # Triangle in decreasing a,b,c, with c >= .22.
        u, v = F(17 * i, 150), F(17 * j, 300)
        q = ((1 + 2 * u + v) / 3, (1 - u + v) / 3, (1 - u - 2 * v) / 3)
        assert q[0] >= q[1] >= q[2] >= F(22, 100)
        yield q, core_weights(q)


def residual(q, x, perm, slots, extra, cutoff, prefix=3):
    # Up to 'prefix' core names, interspersed with outsiders in slots.
    # A shorter list puts the remaining core names below the top four.
    remaining = sum(x)
    gain = F(0)
    k = 0
    for pos in range(1, prefix + len(slots) + 1):
        if pos in slots:
            weight = extra
        else:
            idx = perm[k]
            k += 1
            weight = q[idx]
            remaining -= x[idx]
        gain += weight * remaining / pos
    gain += sum(q[i] * (remaining - x[i]) / 5 for i in perm[prefix:])
    # The interpolation nodes sum to 3, while q above has sum 1.
    return 27 * (gain - cutoff * (1 + len(slots) * extra) * sum(x))


def check_cubics():
    T = RATE / (1 + 3 * RATE)
    assert T == F(3, 34)
    nodes = list(barycentric())

    def certify(slots, weight, bound, prefix):
        worst = None
        for perm in ORDERS:
            values = [
                residual(q, x, perm, slots, weight, bound, prefix) for q, x in nodes
            ]
            largest = max(coefficients(values).values())
            assert largest < 0, (slots, weight, bound, prefix, perm, largest)
            if worst is None or largest > worst:
                worst = largest
        return worst

    for size in range(1, 4):
        for slots in combinations((1, 2, 3), size):
            bound = {1: F(24, 100), 2: F(267, 1000), 3: F(2783, 10000)}[slots[0]]
            print("Full, outsider ranks", slots, certify(slots, T, bound, 3))
    certify((2,), F(0), F(267, 1000), 3)
    assert (F(24, 100) + T / 4) / (1 + T) < F(244, 1000)
    for g in range(2):
        for length in range(g, 5):
            for slots in combinations(range(1, length + 1), length - g):
                certify(slots, T, F(2783, 10000), g)
    print("Top four, two or three omitted core names verified")


def check_fractions():
    one, two = F(244, 1000), F(267, 1000)
    cap = F(73, 100)
    assert (HI - HARD) / (HI - two) < F(1, 8)
    for early, loss in [(1, one), (F(1, 2), two)]:
        fraction = (HI - HARD) / (HI - loss)
        assert early * fraction + cap / 3 * (1 - fraction) < HARD
    assert (F(7, 8) * F(3, 2) * F(22, 100)) > HI


def matrix3(counts):
    # Integer matrix in units of 1/(2n).
    m = [[0] * 3 for _ in NAMES]
    for (a, b, c), k in zip(ORDERS, counts, strict=True):
        m[a][b] += 2 * k
        m[a][c] += 2 * k
        m[b][c] += k
    return m


def adjugate(m):
    (_, a, b), (c, _, d), (e, f, _) = m
    adj = ((-d * f, b * f, a * d), (d * e, -b * e, b * c), (c * f, a * e, -a * c))
    return adj, a * d * e + b * c * f


def lower(counts):
    m = matrix3(counts)
    adj, det = adjugate(m)
    y = tuple(map(sum, zip(*adj, strict=True)))
    z = sum(y)
    if not z or any(v * z < 0 for v in y):
        return F(0)
    assert all(dot(col, y) == det for col in zip(*m, strict=True))
    return F(det, 2 * sum(counts) * z)


def check_families():
    cycle = (1, 0, 0, 1, 1, 0)
    assert lower(cycle) == F(5, 18)
    assert lower((1, 0, 1, 0, 1, 1)) == F(3, 11)
    for n in range(3, 11):
        v, counts = max((lower(counts), counts) for counts in compositions(n, 6))
        if n == 3:
            assert v == F(5, 18)
        if n == 4:
            assert v == F(3, 11)
        if n >= 5:
            assert v >= HARD
        print("Voters", n, "worst", v, "counts", counts)
    # Degree at most three, so checking four values establishes the identities.
    for size, base in [(5, (2, 0, 1, 0, 0, 2)), (7, (2, 1, 0, 2, 0, 2))]:
        for t in range(4):
            counts = [x + t * y for x, y in zip(base, cycle, strict=True)]
            adj, det = adjugate(matrix3(counts))
            y = tuple(map(sum, zip(*adj, strict=True)))
            if size == 5:
                coeffs = [(20, 16), (19, 16), (22, 20)]
                gap = t * (7 * t * t + 32 * t + 44)
            else:
                coeffs = [(31, 36), (28, 30), (30, 36)]
                gap = 7 * t**3 + 46 * t * t + 96 * t + 36
            assert y == tuple(7 * t * t + a * t + b for a, b in coeffs)
            assert F(det, 8) - HARD * sum(counts) * sum(y) / 4 == F(gap, 520)


def four_constraints(profile):
    # Four rivals and a hypothetical outsider always just after the top two.
    # Each row in units of 1/24, using the original four projected rankings.
    rows = [[0] * 4 for _ in range(5)]
    for order in profile:
        for j, i in enumerate(order[:3]):
            for k in order[j + 1 :]:
                rows[i][k] += 6 // (j + 1)
        for k in order[2:]:
            rows[4][k] += 2
    return rows


def check_four():
    orders = list(permutations(range(4)))
    ready = []
    points = [p for d in range(1, 25) for p in compositions(d, 4)]
    total = 0
    for last in combinations_with_replacement(orders, 3):
        rows = four_constraints((orders[0], *last))
        if not any(fits(rows, p) for p in ready):
            choice = next(p for p in points if fits(rows, p))
            ready.append(choice)
        total += 1
    assert total == 2600
    print(
        "Four-voter cases",
        total,
        "lotteries",
        len(ready),
        "max denominator",
        max(map(sum, ready)),
    )


def fits(rows, p):
    a, b, c, d = p
    rhs = 72 * sum(p)
    return all(11 * (a * i + b * j + c * k + d * l) <= rhs for i, j, k, l in rows)


def check_examples():
    from csv import reader
    from pathlib import Path

    # Build the three-prefix matrix by maximizing over both completions
    # separately for each rival. Rows are in units of 1/3.
    p = (F(2, 7),) * 3 + (F(1, 7), F(0))
    names = range(5)
    rows = [[F(0)] * 5 for _ in names]
    for first in NAMES:
        prefix = (first, 3, 4)
        orders = [
            prefix + rest for rest in permutations(sorted(set(names) - set(prefix)))
        ]
        for i in names:
            for j in names:
                rows[i][j] += (
                    max(
                        F(int(order.index(i) < order.index(j)), order.index(i) + 1)
                        for order in orders
                    )
                    / 3
                )
    assert (
        max(dot(p, row) for row in rows)
        == min(dot(p, col) for col in zip(*rows, strict=True))
        == F(2, 7)
    )
    for counts, prob, rival in [
        ((1, 0, 1, 0, 1, 1), (3, 3, 5), (4, 4, 3)),
        ((0, 43, 0, 37, 0, 20), (368, 358, 317), (3679, 3569, 3182)),
    ]:
        mat = matrix3(counts)
        value = lower(counts) * 2 * sum(counts)
        assert all(dot(prob, row) == value * sum(prob) for row in mat)
        assert all(
            dot(rival, col) == value * sum(rival) for col in zip(*mat, strict=True)
        )
    with (Path(__file__).resolve().parents[1] / "results/additive.csv").open() as table:
        record = reader(table)
        next(record)
        for i, row in enumerate(record, 3):
            n, a, b, *counts = map(int, row)
            assert n == i == sum(counts)
            assert lower(counts) == F(a, b) < LO
        assert i == 100
    print("Top three, examples and 98 certificate profiles verified")


if __name__ == "__main__":
    check_quintic()
    check_quadratics()
    check_short_ballots()
    check_cubics()
    check_fractions()
    check_families()
    check_four()
    check_examples()
