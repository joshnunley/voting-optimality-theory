"""Exact fixed-mean tests. Standard library only. Run from any directory."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
from math import prod
import csv


def cubic_lists(n, mean):
    """All exposed accuracy lists for fixed mean and comparisons up to degree 3.

    Return triples (number of zeros, common interior value, number of ones).
    The interior value is recorded as 0 when no interior slots remain.
    Use a Fraction or a decimal string for an exact mean.
    """
    if n < 1 or not (0 <= F(mean) <= 1):
        raise ValueError("Expected n >= 1 and a mean between zero and one")
    total = n * F(mean)
    k = int(total)
    r = total - k
    vertices = {(n - k - int(r > 0), r, k)}
    for j in range(n):
        for zeros, ones in ((j, 0), (0, j)):
            c = (total - ones) / (n - j)
            if 0 < c < 1:
                vertices.add((zeros, c, ones))
    return sorted(vertices)


def moments(n, point, degree=3):
    z, c, o = point
    return tuple(((n-z-o) * c**k + o) / n for k in range(1, degree+1))


def cross(a, b, x):
    return (b[0]-a[0])*(x[1]-a[1]) - (b[1]-a[1])*(x[0]-a[0])


def hull(points):
    ordered = sorted(set(points))
    if len(ordered) < 2:
        return ordered

    def chain(order):
        out = []
        for p in order:
            while len(out) >= 2 and cross(out[-2], out[-1], p) <= 0:
                out.pop()
            out.append(p)
        return out

    return chain(ordered)[:-1] + chain(reversed(ordered))[:-1]


def inside(poly, x):
    if len(poly) == 1:
        return x == poly[0]
    if len(poly) == 2:
        return cross(*poly, x) == 0 and min(poly) <= x <= max(poly)
    return all(cross(p, q, x) >= 0 for p, q in zip(poly, poly[1:]+poly[:1]))


def check_hulls():
    # The hull computation works in integer sums of powers rescaled to moments.
    # It does not call the reduction until after all grid populations are built.
    count = slices = 0
    for n in range(1, 9):
        den = 10
        groups = {}
        for pop in combinations_with_replacement(range(den+1), n):
            point = tuple(F(sum(x**k for x in pop), n*den**k) for k in (2,3))
            groups.setdefault(sum(pop), []).append(point)
            count += 1
        for s, pts in groups.items():
            mean = F(s, den*n)
            vertices = cubic_lists(n, mean)
            assert len(vertices) <= n+1
            proposed = [moments(n, v) for v in vertices]
            assert all(p[0] == mean for p in proposed)
            poly = hull([p[1:] for p in proposed])
            assert len(poly) == len(vertices)
            assert all(inside(poly, x) for x in pts)
            slices += 1
    print(f"{count:,} tenths-grid populations in {slices} mean slices lie in the proposed hulls.")


def check_quartic():
    # On four voters of mean 1/2, this quartic exposes a population omitted
    # by every cubic vertex. The gap is in unscaled polynomial units.
    p = lambda x: -((x-F(1,4))*(x-F(3,4)))**2
    gap = lambda v: sum(map(p, v))/len(v)
    cubic = [[0]*z + [c]*(4-z-o) + [1]*o for z,c,o in cubic_lists(4,F(1,2))]
    full = [xs for xs in combinations_with_replacement([F(i,8) for i in range(9)],4)
            if sum(xs) == 2]
    assert max(map(gap,full)) == 0
    assert [xs for xs in full if gap(xs)==0] == [(F(1,4),)*2+(F(3,4),)*2]
    assert max(map(gap,cubic)) == -F(1,256)
    print("Quartic maximum 0 at (1/4,1/4,3/4,3/4). Cubic suite maximum -1/256.")


def check_embedding():
    # Independently enumerate the cardinal reports that trigger a difference
    # and integrate over every possible true trait string at four common rates.
    n = 3
    beta = F(n-2,n)
    for coeff in [(2,-1), (0,1,-3), (4,0,-2,1), (-9,96,-352,512,-256)]:
        degree = len(coeff)-1
        scale = n*(1 + sum(map(abs, coeff)))
        strings = list(product((-1,1),repeat=degree+1))

        def contrast(t):
            core = sum(a*prod(t[:j]) for j,a in enumerate(coeff))
            return core + scale*(t[-1]-beta*t[0]), 1+int(all(x>0 for x in t[:-1]))

        reports = {t:contrast(t) for t in strings}
        events = [p for p in product(strings,repeat=n)
                  if all(reports[t][1]==2 for t in p) and
                  sum(reports[t][0]<0 for t in p)==1]
        assert len(events) == n
        for r in (F(0), F(1,4), F(1,2), F(1)):
            def expected(u):
                return sum(reports[t][0]*prod((1+r*a*b)/2 for a,b in zip(t,u))
                           for t in strings)
            assert all(sum(expected(u) for u in pop)/n ==
                       sum(c*r**j for j,c in enumerate(coeff)) for pop in events)
    print("Cardinal-ballot construction checked for degrees 1 through 4.")


def check_perturbation():
    # Perturb a monic polynomial with s distinct selected roots by its constant.
    # Newton recursion is evaluated at +/- delta and at zero for each order.
    for s in range(2, 9):
        a = [F(1)]
        for j in range(1,s+1):
            b = F(j,s+1)
            a = [x-b*y for x,y in zip(a+[F(0)],[F(0)]+a)]
        cuts = [F(2*j+1,2*s+2) for j in range(s+1)]
        val = lambda x: sum(v*x**(s-i) for i,v in enumerate(a))
        step = min(abs(val(x)) for x in cuts)/2

        def sums(t):
            b = a[:-1]+[a[-1]+t]
            assert all((val(x)+t)*(val(y)+t)<0 for x,y in zip(cuts,cuts[1:]))
            p = [F(s)]
            for k in range(1,2*s+1):
                p.append(-sum(b[j]*p[k-j] for j in range(1,min(k,s+1)))
                         -(k*b[k] if k<=s else 0))
            return p

        lo,mid,hi = map(sums,(-step,0,step))
        assert lo[:s] == mid[:s] == hi[:s] and lo[s] != hi[s]
        assert all(l+h == 2*m for l,m,h in zip(lo[:-1],mid[:-1],hi[:-1]))
        assert lo[-1]+hi[-1] != 2*mid[-1]
    print("Root perturbation checked through degree 16, including loss of affinity at 2s.")


def write_table():
    n = 100
    vertices = cubic_lists(n, F(1,2))
    assert len(vertices) == len(hull([moments(n,p)[1:] for p in vertices])) == 100
    fn = Path(__file__).resolve().parents[1]/'results'/'cubic-100.csv'
    with fn.open('w', newline='') as f:
        rows = csv.writer(f, lineterminator='\n')
        rows.writerow(['zeros','interior_count','interior_value','ones','m1','m2','m3'])
        for z,c,o in vertices:
            rows.writerow([z,n-z-o,c if n-z-o else '',o,*moments(n,(z,c,o))])
    print('Wrote all 100 vertices for 100 voters with mean reliability 1/2.')


if __name__ == '__main__':
    check_hulls()
    check_quartic()
    check_embedding()
    check_perturbation()
    write_table()
