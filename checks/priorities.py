"""Exact welfare for uniform stakes and symmetric priority ballots.

Run with Python 3.10+ and no dependencies. The score distribution is a signed
integer walk after expressing utility strengths in units of 1/[2(d+1)].
"""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod, sqrt
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / 'results'


def compositions(d):
    if d == 0:
        yield ()
    else:
        for k in range(1, d+1):
            for rest in compositions(d-k):
                yield (k, *rest)


def weights(parts):
    high = sum(parts)
    w = []
    for k in parts:
        w.extend([2*high-k+1]*k)
        high -= k
    return tuple(w)


def messages(parts):
    return factorial(sum(parts)) // prod(factorial(k) for k in parts)


def expected_abs(w, n):
    step = Counter(t*s for t in w for s in (-1,1))
    mass = {0:1}
    for _ in range(n):
        out = Counter()
        for delta,c in step.items():
            for x,v in mass.items():
                out[x+delta] += c*v
        mass = out
    den = (2*len(w))**n
    assert sum(mass.values()) == den
    return F(sum(abs(x)*count for x,count in mass.items()),den)


def ordered_weights(parts, effects):
    start = 0
    out = []
    for k in parts:
        mean = F(sum(effects[start:start+k]), k)
        out.extend([mean]*k)
        start += k
    return tuple(out)


def check_encoders():
    # At distinct fixed strengths every deterministic equivariant partition
    # encoder is given by an assignment of those strengths to the slots.
    # Compare every such assignment in dimensions 2..5.
    tests = 0
    for d in range(2,6):
        magnitudes = tuple(k*k for k in range(d,0,-1))
        for parts in compositions(d):
            best = ordered_weights(parts, magnitudes)
            best_score = expected_abs(best, 3)
            for candidate in {ordered_weights(parts, p) for p in permutations(magnitudes)}:
                if tuple(sorted(candidate, reverse=True)) != candidate:
                    continue
                assert all(sum(best[:k]) >= sum(candidate[:k]) for k in range(1,d+1))
                assert expected_abs(candidate,3) <= best_score
                tests += 1
    print(f"Checked {tests} ordered posterior weight vectors for finite deterministic encoders.")


def check_profiles():
    # Enumerate all messages and preferred signs. Compare the score with the
    # maximum over all policy packages, independently of the walk calculation.
    total = 0
    for d in (2,3):
        policies = list(product((-1,1),repeat=d))
        for parts in compositions(d):
            w = weights(parts)
            reports = [tuple(s*x for s,x in zip(signs,v)) for signs in policies
                       for v in set(permutations(w))]
            assert len(reports) == 2**d*messages(parts)
            n = 3
            optimal = 0
            for rows in product(reports,repeat=n):
                totals = tuple(map(sum, zip(*rows)))
                best = max(sum(a*b for a,b in zip(totals, x)) for x in policies)
                assert best == sum(map(abs,totals))
                optimal += best
                total += 1
            assert F(optimal, d*len(reports)**n) == expected_abs(w,n)
    print(f"Compared all packages with the optimal tally in {total:,} profiles.")


def evaluate(d, n, parts, baseline):
    w = weights(parts)
    value = expected_abs(w,n)
    large_ratio = sqrt(sum(x*x for x in w)/d)/(d+1)
    cubic = sum(b**3-b for b in parts)
    assert sum(x*x for x in w) == sum((2*j)**2 for j in range(1,d+1))-cubic//3
    assert value >= baseline
    return dict(issues=d,voters=n,tiers='-'.join(map(str,parts)),messages=messages(parts),
                weights=':'.join(str(w[sum(parts[:j])]) for j in range(len(parts))),
                welfare_per_issue=float(value/(2*(d+1)*n)),
                gain_percent=float(100*(value/baseline-1)),
                large_electorate_gain_percent=100*(large_ratio-1))


def run():
    rows = []
    for d in (2,4,6):
        for n in (5,100):
            base = expected_abs(weights((d,)), n)
            for parts in compositions(d):
                rows.append(evaluate(d,n,parts,base))
    for r in rows:
        if r['voters']==100 and r['tiers'] in ('1-1','6','1-5','2-4','3-3','2-2-2','1-1-1-1-1-1'):
            print(r['tiers'],r['messages'],r['weights'],r['gain_percent'],
                  r['large_electorate_gain_percent'])
    with (RESULTS/'priority-ballots.csv').open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__ == '__main__':
    check_encoders()
    check_profiles()
    run()
