"""Rational certificates for additive distortion under a utility budget.

No random inputs, third-party packages, polynomial libraries or LP solvers.
The proof specifies the finite domains used in each enumeration.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product

RATE = F(3, 25)
HARD = F(18, 65)
FOUR = F(".27821")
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
    assert len(x) == len(y)
    return sum(a * b for a, b in zip(x, y))


def solve(a, b):
    """Gauss-Jordan elimination, returning None on singular systems."""
    n = len(b)
    assert len(a) == n and all(len(r) == n for r in a)
    mat = [[*map(F, r), F(y)] for r, y in zip(a, b)]
    for j in range(n):
        k = next((i for i in range(j, n) if mat[i][j]), None)
        if k is None:
            return None
        mat[j], mat[k] = mat[k], mat[j]
        row = mat[j] = [x / mat[j][j] for x in mat[j]]
        for i in range(n):
            if i != j and mat[i][j]:
                mat[i] = [x - mat[i][j] * y for x, y in zip(mat[i], row)]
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
        assert (4 * i**3 - j * j) == -27 * 131072 * w * w * quintic(w)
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
                assert val < FOUR
            row.append(val)
        print("Top four, g =", g, *row)
    assert F(1, 150) + RATE / 5 < FOUR * RATE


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
    return dict(zip(nodes, solve(mat, values)))


def barycentric():
    for i, j, k in compositions(3, 3):
        # Triangle in decreasing a,b,c, with c >= .22.
        u, v = F(17 * i, 150), F(17 * j, 300)
        q = ((1 + 2 * u + v) / 3, (1 - u + v) / 3, (1 - u - 2 * v) / 3)
        assert q[0] >= q[1] >= q[2] >= F(22, 100)
        yield q, core_weights(q)


def residual(q, x, order, pattern, bound, truncated):
    """Homogeneous cubic on the integer lattice of coordinate sum three."""
    extra = F(3, 34)
    remaining = sum(x)
    gain = F(0)
    used = 0
    for position, symbol in enumerate(pattern, 1):
        if symbol == "A":
            i = order[used]
            used += 1
            remaining -= x[i]
            gain += q[i] * remaining / position
        elif symbol == "T":
            gain += extra * remaining / position
    if truncated:
        gain += sum(q[i] * (remaining - x[i]) / 5 for i in order[used:])
    else:
        for position, i in enumerate(order[used:], 5):
            remaining -= x[i]
            gain += q[i] * remaining / position
    # Each point was evaluated after dividing its coordinates by three.
    return 27 * (gain - bound * (1 + pattern.count("T") * extra) * sum(x))


def check_cubics():
    assert RATE / (1 + 3 * RATE) == F(3, 34)
    nodes = list(barycentric())
    for case, bound, degree, count, expected in [
        ("first", F(".244"), 3, 324, F(-43731, 3400000)),
        ("second", F(".267"), 5, 108, F(-15569, 22950000)),
        ("omitted", F(".274"), 4, 288, F(-2427, 6800000)),
    ]:
        maxima = []
        for pattern in product("A0T", repeat=4):
            if case == "first" and pattern[0] == "A":
                continue
            if case == "second" and (pattern[0] != "A" or pattern[1] == "A"):
                continue
            if case == "omitted" and pattern.count("A") > 1:
                continue
            for order in ORDERS:
                values = [
                    residual(q, x, order, pattern, bound, case == "omitted")
                    for q, x in nodes
                ]
                poly = interpolate(values)
                # Multiply by the sum of the variables until the target degree.
                for _ in range(degree - 3):
                    new = {}
                    for monomial, coefficient in poly.items():
                        for i in NAMES:
                            power = list(monomial)
                            power[i] += 1
                            key = tuple(power)
                            new[key] = new.get(key, 0) + coefficient
                    poly = new
                maxima.append(max(poly.values()))
        assert len(maxima) == count and max(maxima) == expected < 0
        print("Cubic certificate", case, count, "forms, max coefficient", expected)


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
    assert len(counts) == 6 and min(counts) >= 0
    m = [[0] * 3 for _ in NAMES]
    for (a, b, c), k in zip(ORDERS, counts):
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
    y = tuple(map(sum, zip(*adj)))
    z = sum(y)
    if not z or any(v * z < 0 for v in y):
        return F(0)
    assert all(dot(col, y) == det for col in zip(*m))
    return F(det, 2 * sum(counts) * z)


def check_families():
    cycle = (1, 0, 0, 1, 1, 0)
    assert lower(cycle) == F(5, 18)
    assert lower((0, 4, 0, 4, 1, 1)) == F(5, 18) + F(1, 2070) == F(32, 115)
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
            counts = [x + t * y for x, y in zip(base, cycle)]
            adj, det = adjugate(matrix3(counts))
            y = tuple(map(sum, zip(*adj)))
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
        == min(dot(p, col) for col in zip(*rows))
        == F(2, 7)
    )
    for counts, prob, rival in [
        ((0, 4, 0, 4, 1, 1), (8, 8, 7), (8, 8, 7)),
        ((1, 0, 1, 0, 1, 1), (3, 3, 5), (4, 4, 3)),
        ((0, 43, 0, 37, 0, 20), (368, 358, 317), (3679, 3569, 3182)),
    ]:
        mat = matrix3(counts)
        value = lower(counts) * 2 * sum(counts)
        assert all(dot(prob, row) == value * sum(prob) for row in mat)
        assert all(dot(rival, col) == value * sum(rival) for col in zip(*mat))
    with (Path(__file__).resolve().parents[1] / "results/additive.csv").open() as table:
        record = reader(table)
        next(record)
        for i, row in enumerate(record, 3):
            n, a, b, *counts = map(int, row)
            assert n == i == sum(counts)
            assert lower(counts) == F(a, b) < LO
        assert i == 100
    print("Top three, examples and 98 certificate profiles verified")


def check_core():
    """Identities for X, its saddle point, and the elimination of v."""
    # Identity tests on a unisolvent grid, including the factorization
    # of the discriminant in v. Degrees in u and v are at most four.
    for i, j in product(range(5), repeat=2):
        u, v = F(i, 50), F(j, 50)
        a, b, c = (1 + 2 * u + v) / 3, (1 - u + v) / 3, (1 - u - 2 * v) / 3
        mat = ((0, a + c / 2, a), (b + c / 2, 0, b), (c + b / 2, c, 0))
        adj, det = adjugate(mat)
        x = core_weights((a, b, c))
        y = ((1 - a) ** 2 / 2, c * (3 * a + c + 1) / 4, a * b - c * c / 4)
        assert x == tuple(map(sum, adj))
        assert y == tuple(map(sum, zip(*adj)))
        z = (1 - a) * (3 + u) / 4
        assert sum(x) == sum(y) == z
        assert x[0] * b - x[1] * a == u * ((a + b) * c - a * b) / 2
        assert x[1] * c - x[2] * b == v * x[0] / 2
        for w in map(F, (0, 1, 2)):
            base = 7 * u**3 + (6 * w - 9) * u**2 + (12 * w - 3) * u + 5 - 18 * w
            slope = 10 * u**2 + (3 * w - 8) * u + 9 * w - 2
            assert 36 * (det - w * z) == base + slope * v - (7 - u) * v**2
            assert slope**2 + 4 * (7 - u) * base == 9 * sum(
                t * u**k for k, t in enumerate(reversed(quartic(w)))
            )

    def derivative(w, u):
        a, b, c, d, _ = quartic(w)
        return 4 * a * u**3 + 3 * b * u**2 + 2 * c * u + d

    assert derivative(LO, F(".008")) > 0 > derivative(HI, F(".0081"))
    assert derivative(F(5, 18), F(0)) > 0 > derivative(F(".28"), F(".02"))
    a, b, c, d, e = quartic(F(".28"))
    assert e + F(".02") * d < 0
    assert 12 * a * F(".34") ** 2 + 6 * b * F(".34") + 2 * c < 0
    print("Three-rival game, discriminant in v and critical point verified")


def check_four_ranks():
    # The four-voter separation uses the same two fillers on every ballot.
    rows = [[F(0) for _ in range(6)] for _ in range(6)]
    for i in range(4):
        prefix = (i, (i + 1) % 4, 4, 5)
        for a, b in permutations(range(6), 2):
            if a not in prefix:
                if b not in prefix:
                    rows[a][b] += F(1, 20)
            elif b not in prefix or prefix.index(a) < prefix.index(b):
                rows[a][b] += F(1, 4 * (1 + prefix.index(a)))
    p = (F(1, 4),) * 4 + (0, 0)
    assert max(dot(row, p) for row in rows) == F(11, 40)
    assert min(dot(col, p) for col in zip(*rows)) == F(11, 40) > F(3, 11)

    # Reconstruct the full matrix from the three orders, independently of
    # the formulas for y, Z, D. A degree-three identity is fixed by a 4x4 grid.
    def quantities(a, b):
        raw = matrix3((0, a, 0, b, 0, 1 - a - b))
        m = [[F(t) / 2 for t in row] for row in raw]
        adj, det = adjugate(m)
        y = tuple(map(sum, zip(*adj)))
        return y, sum(y), det

    def hessian(a, b, w):
        return (3 - 3 * a + 3 * b - w) / 2, (6 * a + 8 * b - w - 4) / 4, 2 * a

    for i, j in product(range(4), repeat=2):
        a, b = F(40 + i, 100), F(35 + j, 100)
        y, z, det = quantities(a, b)
        assert tuple(4 * t for t in y) == (
            a * a - a * b - 3 * a + 2,
            2 * a * (2 - a - 2 * b),
            4 * a * b,
        )
        assert 4 * z == 2 + a * (1 - a - b)
        assert 4 * det == a * (a**2 - 3 * a * b - 3 * a - 4 * b**2 + 4 * b + 2)

        # Centered second differences are exact on cubics. Both sides
        # are affine in w, so it suffices to check the two endpoints.
        for w in (LO, HI):
            step = F(1, 100)

            def g(u, v, a=a, b=b, step=step, w=w):
                _, z0, d0 = quantities(a + u * step, b + v * step)
                return w * z0 - d0

            xx = (g(1, 0) - 2 * g(0, 0) + g(-1, 0)) / step**2
            xy = (g(1, 1) - g(-1, 1) - g(1, -1) + g(-1, -1)) / (4 * step**2)
            yy = (g(0, 1) - 2 * g(0, 0) + g(0, -1)) / step**2
            assert hessian(a, b, w) == (xx, xy, yy)

    for a, b, w in product([F(".42"), F(".45")], [F(".36"), F(".39")], [LO, HI]):
        xx, xy, yy = hessian(a, b, w)
        assert abs(xx) + 2 * abs(xy) + abs(yy) < 4
    assert F(1, 256) < F(".0043") < LO - F(".274")
    assert LO - F(1, 256**2) > FOUR
    for n in range(35, 256):
        u, v = 4326 * n // 10000, 3726 * n // 10000
        assert any(
            val > FOUR and n * (HI - val) < F(".0043")
            for i, j, k, h in product(
                range(u - 1, u + 3), range(v - 1, v + 3), range(3), range(2)
            )
            for val in [lower((h, i - h, 0, j, k, n - i - j - k))]
        ), n
    delta = (HI - FOUR) / (HI - F(".274"))
    assert delta < F(".022")
    assert delta + (1 - delta) * F(".73") / 3 < HARD
    print("Four ranks, separation and finite lower bounds from 35 voters verified")


def check_algorithm():
    """Compare the actual sparse coefficients with full ranking completions.

    Relabeling lets us fix one ballot at each size. Testing every pure winner
    checks affine equality on the simplex. A mixed profile tests accumulation.
    """
    from pathlib import Path
    from runpy import run_path

    script = Path(__file__).resolve().parents[1] / "examples/four_ranks.py"
    build = run_path(str(script))["coefficients"]
    for m in range(2, 9):
        names = tuple(range(m))
        first = names[:4]
        for profile in [[first], [first, names[::-1][:4], (names[1:] + names[:1])[:4]]]:
            n, objective, constant, rows = build(names, iter(profile))
            assert n == len(profile)
            expected = [[0] * m for _ in names]
            for ballot in profile:
                choices = set(names) - set(ballot)
                completions = [ballot + rest for rest in permutations(choices)]
                for a, b in permutations(names, 2):
                    expected[a][b] += max(
                        (
                            60 // (order.index(a) + 1)
                            if order.index(a) < order.index(b)
                            else 0
                        )
                        for order in completions
                    )
            for a, row in enumerate(rows):
                for b in names:
                    assert (
                        12 * n + objective[b] + constant[a] + row.get(b, 0)
                        == expected[a][b]
                    )
    print(
        "Sparse four-rank program agrees with direct completions for 2 through 8 names"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all assertions are active.")
    check_algorithm()
    check_core()
    check_four_ranks()
    check_quintic()
    check_quadratics()
    check_short_ballots()
    check_cubics()
    check_fractions()
    check_families()
    check_four()
    check_examples()
