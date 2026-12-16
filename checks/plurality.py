"""Exact upper bounds on the worst risk at the Plurality cutoff.

Each tuple L specifies independent names uniform in initial segments of
lengths L.  All counts, including tie shares, are integers after scaling.
No floating-point operations enter the certificate.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, erfc, exp, factorial, lcm, pi, prod, sqrt


def cutoff(m, n):
    """Expected maximum count using the binomial expansion for occupancy."""

    def ways(k):
        # Number of words of length j on h symbols with each count <= k.
        v = [1] + [0] * n
        for h in range(m):
            v = [
                sum(comb(j, t) * v[j - t] for t in range(min(k, j) + 1))
                for j in range(n + 1)
            ]
        return v[n]

    # P(max <= k) is 0 below ceil(n/m).
    mean = n - Fraction(sum(ways(k) for k in range((n + m - 1) // m, n)), m**n)
    return Fraction(m - 1, m * mean - n)


def tally(m, n):
    """Generate length-n profiles in order, sharing each prefix calculation."""
    unit = lcm(*range(1, m + 1))

    def extend(laws, states):
        if len(laws) == n:
            vals = [0] * m
            for key, weight in states.items():
                high = max(key)
                mass = weight * (unit // key.count(high))
                for i, k in enumerate(key):
                    if k == high:
                        vals[i] += mass
            assert sum(vals) == prod(laws) * unit
            yield laws, tuple(vals)
            return
        for k in range(laws[-1] if laws else 1, m + 1):
            new = {}
            for key, w in states.items():
                for i in range(k):
                    v = key[:i] + (key[i] + 1,) + key[i + 1 :]
                    new[v] = new.get(v, 0) + w
            yield from extend(laws + (k,), new)

    return dict(extend((), {(0,) * m: 1}))


def check(m, n):
    d = cutoff(m, n)
    q = tally(m, n)
    unit = lcm(*range(1, m + 1))
    passed = 0
    for law in combinations_with_replacement(range(1, m + 1), n + 1):
        # Average over the name held out to evaluate the selected share.
        # Clear (n+1) * unit * product(law) * denominator(d).
        den = prod(law) * unit
        a = [0] * m
        for k, freq in Counter(law).items():
            index = law.index(k)
            vals = q[law[:index] + law[index + 1 :]]
            mean = sum(vals[:k])
            for i in range(m):
                a[i] += freq * (
                    d.numerator * (k * vals[i] - den // m)
                    + d.denominator * (mean - (den // k if i < k else 0))
                )
        assert min(a) >= 0, (m, n, law, a)
        if law.count(m) >= n:
            assert not any(a)
        passed += 1
    assert passed == comb(n + m, n + 1)
    check_leaders(m, n, q, unit)
    return passed


def check_leaders(m, n, counts, unit):
    """Check the determinant polynomial on the ordered simplex."""

    def key(law):
        # The exponents after multiplication sum to 2n+1, so no carries.
        return sum((2 * n + 2) ** (j - 1) for j in law)

    def multiplicity(law):
        return factorial(len(law)) // prod(factorial(k) for k in Counter(law).values())

    # Arrays of the coefficients of unit*U and unit*V, for all names.
    first, second = [], []
    for law, values in counts.items():
        scale = multiplicity(law)
        center = unit * prod(law) // m
        first.append((key(law), [(v - center) * scale for v in values]))
    for law in combinations_with_replacement(range(1, m + 1), n + 1):
        vec = [0] * m
        # Each distinct last index contributes the remaining multiset once.
        for k in sorted(set(law)):
            j = law.index(k)
            rest = law[:j] + law[j + 1 :]
            scale = multiplicity(rest)
            total = unit * prod(rest)
            selected = sum(counts[rest][:k])
            for i in range(m):
                vec[i] += scale * ((total if i < k else 0) - selected)
        second.append((key(law), vec))
    for i in range(1, m):
        det = defaultdict(int)
        for a, x in first:
            if x[0] == x[i] == 0:
                continue
            for b, y in second:
                det[a + b] += x[i] * y[0] - x[0] * y[i]
        assert min(det.values(), default=0) >= 0, (m, n, i)


def normal_loss(k):
    # Numerical illustration only. The certificate above uses integers.
    nodes = [
        (i / 80, exp(-0.5 * (i / 80) ** 2) / (80 * sqrt(2 * pi)))
        for i in range(-800, 801)
    ]

    def score(t):
        return (
            t
            * sum(w * (1 - (erfc(-(z + t) / sqrt(2)) / 2) ** (k - 1)) for z, w in nodes)
            / sqrt(k)
        )

    left, right = 0.0, 5.0
    for _ in range(65):
        x = (2 * left + right) / 3
        y = (left + 2 * right) / 3
        if score(x) < score(y):
            left = x
        else:
            right = y
    return score((left + right) / 2)


if __name__ == "__main__":
    for m, limit in [(3, 30), (4, 13), (5, 8), (6, 6), (7, 5), (8, 4)]:
        total = sum(check(m, n) for n in range(1, limit + 1))
        print(
            f"{m} names through n={limit}: {total} lists and all leader determinants, cutoff {cutoff(m, limit)}"
        )

    assert cutoff(3, 28) > Fraction(1, 4) > cutoff(3, 29)
    assert [round(normal_loss(k), 5) for k in [5, 6, 7]] == [0.23785, 0.23965, 0.23927]
