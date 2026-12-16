"""Certify optimal ranking rules with unknown welfare gaps, using rational arithmetic.

Each finite certificate consists of a lottery over named score vectors (lower
bound for every utility law) and a probability distribution on threshold tests
(upper bound for every ballot rule). A best response to the latter is computed
directly on the profile distribution. No sampled votes or LP tolerances.
"""
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import accumulate, permutations, product
from math import factorial, gcd, lcm, sqrt
from pathlib import Path

from hidden_interactions import dot, solve


def profile_laws(m, n):
    """Keep the top-k counts of each candidate, merging candidate relabelings."""
    votes = list(permutations(range(1, m+1)))
    options = [tuple(int(rank <= k) for k in range(1, m)) for rank in range(m+1)]
    counts = Counter({((0,)*(m-1),)*m: 1})
    for t in range(1, n+1):
        nxt = Counter()
        for profile, ways in counts.items():
            rows = [[tuple(x+y for x, y in zip(row, option))
                     for option in options] for row in profile]
            for ballot in votes:
                nxt[tuple(sorted(row[rank] for row, rank in zip(rows, ballot)))] += ways
        assert sum(nxt.values()) == factorial(m)**t
        yield nxt
        counts = nxt


def gains(counts, m, n):
    """Oracle gains when welfare consists of one threshold."""
    return tuple(Q(sum(mass * max(row[k-1] for row in p)
                       for p, mass in counts.items()), n * sum(counts.values())) - Q(k,m)
                 for k in range(1, m))


def integral(gaps):
    scale = lcm(*(x.denominator for x in gaps))
    vals = [int(x*scale) for x in gaps]
    divisor = gcd(*vals)
    assert divisor > 0 and min(vals) >= 0
    return tuple(v//divisor for v in vals)


def rank_scores(gaps):
    return tuple(reversed(list(accumulate(reversed(gaps), initial=0))))


def performance(profiles, m, n, gaps, benchmarks, fair=False):
    total = [0]*(m-1)
    denominator = factorial(m)
    for profile, count in profiles.items():
        if fair:
            best = max(dot(row,gaps) for row in profile)
            winning = [row for row in profile if dot(row,gaps)==best]
            weight = count * (denominator // len(winning))
        else:
            # Break ties by the top-count vector in lexicographic order.
            # Equal vectors have identical payoffs for every threshold.
            winning = [max(profile,key=lambda row: (dot(row,gaps),row))]
            weight = count * denominator
        for row in winning:
            for j,k in enumerate(row):
                total[j] += weight*k
    return tuple((Q(v, n*denominator**(n+1))-Q(j,m))/g
                 for j,(v,g) in enumerate(zip(total,benchmarks),1))


def certify(profiles, m, n, benchmarks):
    rules = {}
    def response(weights):
        gaps = integral([Q(x,g) for x,g in zip(weights,benchmarks)])
        if gaps not in rules:
            rules[gaps] = performance(profiles,m,n,gaps,benchmarks)
        return gaps, rules[gaps]

    for k in range(m-1):
        response([int(j==k) for j in range(m-1)])
    while True:
        active = list(rules)
        # The minimizer chooses a threshold and the maximizer a ranking rule.
        matrix = tuple(zip(*rules.values()))
        value, adversary, mixture = solve(matrix)
        gaps, best = response(adversary)
        upper = dot(adversary,best)
        if upper == value:
            break
        assert upper > value and gaps not in active
    lottery = [(p,rule) for p, rule in zip(mixture,active) if p]
    for k in range(m-1):
        assert sum(p*rules[rule][k] for p,rule in lottery)>=value
    for _,rule in lottery:
        assert dot(adversary,rules[rule])==value
    # Each component in the lottery refines the very same primary score.
    for profile in profiles:
        optimum = max(dot(row,gaps) for row in profile)
        for _, rule in lottery:
            winner = max(profile,key=lambda row:(dot(row,rule),row))
            assert dot(winner,gaps)==optimum
    return value, adversary, gaps, lottery


def tie_refinement(primary, alternative, profiles):
    """Find small integer secondary scores with identical decisions on ties."""
    constraints = set()
    for profile in profiles:
        winner = max(profile, key=lambda x: (dot(x,alternative),x))
        best = dot(winner,primary)
        for x in profile:
            if x != winner and dot(x,primary)==best:
                constraints.add((tuple(a-b for a,b in zip(winner,x)), winner<x))
    for radius in range(9):
        for z in product(range(radius+1), repeat=len(primary)+1):
            if max(z)!=radius or min(z)!=0:
                continue
            steps = [x-y for x,y in zip(z,z[1:])]
            if all(dot(diff,steps)>=strict for diff,strict in constraints):
                return z
    return rank_scores(alternative)


def exact_rows(m, n, informative):
    laws = list(profile_laws(m,n))
    profiles = laws[-1]
    for r in informative:
        b = gains(laws[r-1],m,r)
        value, adversary, gaps, lottery = certify(profiles,m,n,b)
        plurality = performance(profiles,m,n,(1,)+(0,)*(m-2),b,True)
        borda = performance(profiles,m,n,(1,)*(m-1),b,True)
        if r==1:
            assert all(z == value for z in plurality)
        assert min(borda) <= value and min(plurality) <= value <= 1
        yield dict(m=m,n=n,r=r,optimal=str(value),optimal_decimal=float(value),
                   plurality=float(min(plurality)),borda=float(min(borda)),
                   primary_scores=" ".join(map(str,rank_scores(gaps))),
                   adversary=" ".join(map(str,adversary)),
                   tie_lottery=" | ".join(f"{p} on "+" ".join(map(str,tie_refinement(gaps,g,profiles)))
                                              for p,g in lottery))


def asymptotic(m):
    h = [sqrt(k*(m-k)/m) for k in range(m+1)]
    v = [b-a for a,b in zip(h,h[1:])]
    norm2 = dot(v,v)
    q = [h[j]*(v[j-1]-v[j])/norm2 for j in range(1,m)]
    assert min(q)>0 and abs(sum(q)-1)<1e-9
    total = 0
    for k in range(1,m):
        total += v[k-1]
        assert abs(total/h[k]-1)<1e-8
    return 1/sqrt(norm2), v


def main():
    path = Path(__file__).resolve().parents[1] / "results" / "robust-rankings.csv"
    cases = [(3,3,[1,2,3]),(3,10,[1,2,5,10]),(4,3,[1,2,3]),(4,5,[1,2,3,4,5])]
    results = []
    for m,n,rs in cases:
        for row in exact_rows(m,n,rs):
            print(m,n,row["r"],round(row["optimal_decimal"],7),row["primary_scores"],
                  flush=True)
            results.append(row)
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=results[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for m in (2,3,4,5,6,10,20,50,100,1000,10000):
        ratio, v = asymptotic(m)
        assert ratio + 1e-10 >= sqrt(3/(m+1))
        print(f"{m} candidates: {ratio:.8f} vs Borda {sqrt(3/(m+1)):.8f}")


if __name__=='__main__':
    main()
