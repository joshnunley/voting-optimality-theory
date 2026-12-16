"""Exact finite checks for interaction-dependent scoring and trait comparisons."""
import csv
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, prod, pi, sqrt, erfc
from pathlib import Path


def character(mask, x):
    return (-1)**((mask & x).bit_count())


def apply(matrix, v):
    return tuple(sum(a*b for a,b in zip(row,v)) for row in matrix)


def matrix(rates):
    d = len(rates[0])
    ids = range(1 << d)
    row = [sum(prod((1+character(1 << j, y)*q)/2 for j,q in enumerate(r))
               for r in rates)/len(rates) for y in ids]
    return [[row[x ^ y] for y in ids] for x in ids]


def test_layers():
    rates = [(Q(1,5), Q(2,3), Q(1,4), Q(1,2)),
             (Q(9,10), Q(3,4), Q(1,7), Q(2,3))]
    # Two issue errors and two personal trait errors. First integrate over
    # signs using their exact probabilities and the hidden assignment.
    K = matrix(rates)
    for mask in range(16):
        c = tuple(character(mask, x) for x in range(16))
        q = sum(prod(r[j] for j in range(4) if mask >> j & 1)
                for r in rates)/2
        assert apply(K,c) == tuple(q*z for z in c)
    # Check the intermediate symmetry groups directly by averaging all 24
    # relabelings on the first two issues of an anisotropic three-issue table.
    small = [r[:3] for r in rates]
    K = matrix(small)
    A = [[Q(0) for _ in range(8)] for _ in range(8)]
    for p in permutations(range(4)):
        ids = list(p)+[z+4 for z in p]
        for x,y in product(range(8), repeat=2):
            A[x][y] += K[ids[x]][ids[y]]/24
    for mask in range(8):
        c = tuple(character(mask,x) for x in range(8))
        q = sum((((1+r)*(1+s)-1)/3 if mask & 3 else 1)
                *(t if mask & 4 else 1) for r,s,t in small)/2
        assert apply(A,c) == tuple(q*z for z in c)
    print("Verified 16 mixed moments and all 24 block relabelings.")


def finite():
    # The rank entries are ten times centered posterior utilities for M=4.
    k = matrix([[Q(1,2),Q(1,2)]])
    alpha = (4*k[0][0]-1)/3
    rows = []
    for label,points in [('Ranking',(-3,-1,1,3)),('Top two',(-2,-2,2,2))]:
        ballots = list(set(permutations(points)))
        counts = Counter({(0,)*4:1})
        for n in range(1,8):
            step = Counter()
            for a,w in counts.items():
                for b in ballots:
                    step[tuple(u+v for u,v in zip(a,b))] += w
            counts = step
            assert sum(counts.values()) == len(ballots)**n
            # Check high-symmetry benchmark with an independent calculation
            # of the expected conditional welfare on ties.
            optimum = naive = tie = base = Q(0)
            for a,w in counts.items():
                z = apply(k,a)
                best = max(a)
                naive += w*sum(u for u,v in zip(z,a) if v==best)/a.count(best)
                optimum += w*max(z)
                tie += w*int(any(u < max(z) and v == best for u,v in zip(z,a)))
                base += w*best
            assert naive == alpha*base and optimum >= naive
            denom = 10*n*len(ballots)**n
            rows.append(dict(voters=n,ballot=label,profiles=len(ballots)**n,
                posterior_gain=optimum/denom,ordinary_gain=naive/denom,
                perfect_perception_gain=base/denom,trace_factor=alpha,
                positive_regret_probability=tie/(len(ballots)**n)))
    for r,t in zip(rows[:7],rows[7:]):
        assert r['posterior_gain'] >= t['posterior_gain']
    output = Path(__file__).resolve().parents[1]/'results'/'package-exact.csv'
    with output.open("w",newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print("Exact expected gains for rankings and top-two sets at n=1,...,7.")


def sign_counts():
    for p in range(1,9):
        for l in range(p+1):
            signs = [z for z in range(1<<p) if z.bit_count()==l]
            for b in range(p+1):
                factor = Q(sum((-1)**j*comb(l,j)*comb(p-l,b-j)
                               for j in range(b+1)),comb(p,b))
                assert sum(character((1<<b)-1,z) for z in signs)==factor*len(signs)
    # The extremal menu uses one independent choice per improved moment.
    for n in range(1,7):
        p = Q(sum(comb(n,k)*abs(n-2*k) for k in range(n+1)),n*(2**n))
        for mask in (1,2,3):
            actual = Q(sum(abs(sum(character(mask,x) for x in xs))
                           for xs in product(range(4),repeat=n)),n*4**n)
            assert actual == p
    print("Verified sign-count equations through eight traits and extremal-menu factors.")


def robust():
    # Evaluate H numerically. For t<=1, scale the integral by z=t*u.
    from functools import lru_cache
    @lru_cache(None)
    def h(t):
        if t == 0:
            return 2*sqrt(2/pi)
        N, span = 1200, 10
        dx = span/N
        def term(i):
            u = (i*dx)/sqrt(2)
            return erfc(t*u)**2*erfc(u)
        val = term(0)+term(N)+sum((2+2*(i%2))*term(i) for i in range(1,N))
        return sqrt(2/pi)*(2+t)-t*val*dx/3
    def f(t):
        return h(t)/((1-t)*h(0)+t*h(1))
    a,b = 0.,1.
    for _ in range(48):
        u,v = (2*a+b)/3,(a+2*b)/3
        if f(u)<f(v):
            b=v
        else:
            a=u
    t = (a+b)/2
    assert abs(t-.3774476) < .000001 and abs(f(t)-.9541085)<.000001
    # Endpoint gains agree at the minimizing ratio.
    derivative = (h(t+1e-5)-h(t-1e-5))/2e-5
    gains = [(h(t)+(x-t)*derivative)/h(x) for x in (0,1)]
    assert max(abs(x-f(t)) for x in gains)<1e-6
    print("Robust two-issue weight %.7f and ratio %.7f / sqrt(n)." % (t,f(t)))


if __name__ == '__main__':
    test_layers()
    sign_counts()
    robust()
    finite()
