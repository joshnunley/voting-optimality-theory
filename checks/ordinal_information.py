"""Welfare under unordered top-k ballots and full rankings, iid uniform utilities.

Exact convolution of integer margins. In each calculation the maximum
posterior score is measured relative to uniform random choice.
"""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import sqrt
from pathlib import Path


def posterior_vectors(m,k):
    """Integers in units 1/(2(m+1)). None denotes full-ranking information."""
    if k is None:
        return list(permutations(2*r-(m+1) for r in range(1,m+1)))
    return [tuple(m*int(j in selected)-k for j in range(m))
            for selected in combinations(range(m),k)]


def all_gains(m,k,sizes):
    vectors = posterior_vectors(m,k)
    assert all(sum(v)==0 for v in vectors)
    # All sums are centered, so store only m-1 coordinates.
    steps = [v[:-1] for v in vectors]
    dp = {(0,)*(m-1):1}
    gains = {}
    for n in range(1,max(sizes)+1):
        new = Counter()
        for state,count in dp.items():
            for step in steps:
                new[tuple(map(int.__add__,state,step))] += count
        dp = new
        if n in sizes:
            mass = len(vectors)**n
            assert sum(dp.values())==mass
            total = sum(count*max(max(z),-sum(z)) for z,count in dp.items())
            gains[n] = F(total, 2*(m+1)*mass*n)
    return gains


def uniform_limit_squared(m,k):
    return F(3*k*(m-k),m*m-1)


def check_curve():
    for m in range(2, 12):
        for degree in (1, 2, 3):
            scores = []
            for j in range(m, 0, -1):
                value = F(1)
                for k in range(degree):
                    value *= F(j+k, m+1+k)
                scores.append(value-F(1, degree+1))
            scale = sum(s*s for s in scores)
            curve, gaps = [], []
            recovered = [F(0)]
            for k in range(1,m):
                above, below = sum(scores[:k])/k, sum(scores[k:])/(m-k)
                gaps.append(above-below)
                ratio2 = (k*above**2 + (m-k)*below**2)/scale
                curve.append(ratio2)
                recovered.append(sqrt(ratio2*F(k*(m-k),m)))
            recovered.append(F(0))
            assert all(abs(b-a-v/sqrt(scale))<1e-12
                       for a,b,v in zip(recovered,recovered[1:],scores))
            assert (len(set(gaps))==1) == (degree==1 or m==2)
            assert (len(set(gaps))==1) == all(v==uniform_limit_squared(m,k)
                                                for k,v in enumerate(curve,1))
            if m == 4 and degree == 3:
                assert [round(100*sqrt(x),2) for x in curve]==[89.48,86.10,61.64]
    print("Top-set ratios recover rank scores for 30 slate and utility laws.")


def verify():
    check_curve()
    for m in range(2,12):
        full = [2*r-m-1 for r in range(1,m+1)]
        for k in range(1,m):
            scores = [-k]*(m-k)+[m-k]*k
            assert F(sum(x*x for x in scores),sum(x*x for x in full))==uniform_limit_squared(m,k)
            assert sum(x*y for x,y in zip(scores,full))==sum(x*x for x in scores)
    # Directly sum the actual posterior value of each tied winner over ALL
    # rankings, without first compressing to approval reports.
    checked = 0
    for m,n in ((3,4),(4,3)):
        rankings = posterior_vectors(m,None)
        for k in range(1,m):
            total = F(0)
            for profile in product(rankings,repeat=n):
                counts = [sum(r>m-2*k for r in col) for col in zip(*profile)]
                winners = [j for j,c in enumerate(counts) if c==max(counts)]
                total+=F(sum(row[j] for row in profile for j in winners),len(winners))
                checked+=1
            gain = total/(len(rankings)**n*2*(m+1)*n)
            assert gain==all_gains(m,k,[n])[n]
    print("Top-k gains agree with full-profile enumeration:", checked, "comparisons.")


def cutoff_checks():
    # For each possible profile compute unnormalized posterior welfare by
    # integrating affine utilities over the rectangles cut out by the ballots.
    rates = [(F(1,5), F(1,2), F(4,5)), (F(3,4), F(1,4), F(2,3))]
    checked=0
    for m in (2,3):
        for votes in product(list(product((0,1),repeat=m)), repeat=3):
            counts = [sum(column) for column in zip(*votes)]
            posterior = [F(0)]*m
            for cutoffs in rates:
                prob = F(1)
                conditional = [F(0)]*m
                for row,u in zip(votes,cutoffs):
                    for j,approved in enumerate(row):
                        a,b = (u,F(1)) if approved else (F(0),u)
                        prob *= b-a
                        # Average of h(q)=3q-2 by integrating over [a,b].
                        conditional[j] += (3*(b*b-a*a)/2-2*(b-a))/(b-a)
                assert all(conditional[j]-conditional[0] == F(3,2)*(counts[j]-counts[0])
                           for j in range(m))
                for j,x in enumerate(conditional):
                    posterior[j]+=prob*x/2
            assert all(posterior[j]==max(posterior) for j in range(m)
                       if counts[j]==max(counts))
            checked+=1
    # For h(q)=q^2 the gap equals (1+u)/3. Three low-cutoff
    # approvals lose to two high-cutoff approvals in posterior welfare.
    assert 3*(1+F(1,10))/3 < 2*(1+F(9,10))/3
    print("Affine approval gaps and mixtures of hidden cutoffs:",checked,"profiles.")


def main():
    verify()
    cutoff_checks()
    rows = []
    for m,sizes in [(3,[1,3,10,30,60]),(4,[1,3,6,10,12])]:
        full = all_gains(m,None,sizes)
        for k in range(1,m):
            gain = all_gains(m,k,sizes)
            for n in sizes:
                assert 0 < gain[n] <= full[n]
                if n==1:
                    assert gain[n]==F(m-k,2*(m+1))
                rows.append(dict(candidates=m,voters=n,k=k,
                                 top_k_gain=str(gain[n]),full_ranking_gain=str(full[n]),
                                 fraction_retained=float(gain[n]/full[n]),
                                 large_electorate_limit=sqrt(uniform_limit_squared(m,k))))
    fn = Path(__file__).resolve().parents[1]/'results'/'ordinal-information.csv'
    with fn.open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print("Exact full-ranking and partial-ranking gains:",len(rows),"settings.")


if __name__=='__main__':
    main()
