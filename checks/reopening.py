"""Exact backward induction with each central vote followed by a new issue.

We enumerate the current signal vector and every choice of which row to expose.
At the next vote we evaluate every new option and the default separately,
then compare the unrestricted maximum with the Score and cutoff construction.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
import csv


def solve(m, options, retention, common=False):
    levels = (-1, 0, 1)
    signals = list(product(levels,repeat=options))
    columns = list(product(levels,repeat=m))
    prior = {z:Q(1,len(columns)) for z in columns}
    if common:
        # Half the time the column is common to every central choice.
        prior = {z:mass/2 + Q(int(len(set(z))==1),6) for z,mass in prior.items()}
    law = {}
    for i,s in product(range(m),levels):
        law[i,s] = [(z,prior[z]*(1-retention+3*retention*(z[i]==s))) for z in columns]
        assert sum(prob for _,prob in law[i,s])==1
    count = [0]

    @lru_cache(None)
    def value(remaining, p):
        if not remaining:
            return max(p)
        # Optimal value if keeping the default, or choosing one alternative.
        default = value(remaining-1,p)
        posterior = {}
        for i,s in product(range(m),levels):
            posterior[i,s] = sum(prob*value(remaining-1,tuple(x+y for x,y in zip(p,z)))
                                   for z,prob in law[i,s] if prob)
        values = []
        for i in range(m):
            signals_and_values = [posterior[i,s] for s in levels]
            assert signals_and_values==sorted(signals_and_values)
            gain = Q(0)
            for obs in signals:
                unrestricted=max([default]+[posterior[i,s] for s in obs])
                gain+=unrestricted
                assert unrestricted==max(default,posterior[i,max(obs)])
            values.append(gain/len(signals))
        for i in range(m):
            if p[i]==max(p):
                assert values[i]==max(values)
        count[0]+=1
        return max(values)

    return value, count


def exact_reopening():
    cases = 0
    rows = []
    for m,options,rounds in ((2,1,4),(2,2,3),(3,1,3),(3,2,2)):
        for rate,common in product((Q(0),Q(1,2),Q(1)),(False,True)):
            value, count = solve(m,options,rate,common)
            first = value(rounds,(0,)*m)
            for p in product(range(3),repeat=m):
                v = value(rounds,p)
                assert v==value(rounds,tuple(reversed(p)))
                assert v>=max(p)
            cases+=count[0]
            rows.append([m, options, rounds, rate, int(common), count[0], first])
    path=Path(__file__).resolve().parents[1]/'results'/'reopening.csv'
    with path.open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['central_choices','new_options','cycles','retention',
                         'common_mixture','states_checked','value_at_zero'])
        writer.writerows(rows)
    print(f"Repeated central ballots: {cases:,} continuation comparisons in {len(rows)} settings.")


def one_bit():
    # Exact conditional means for the maximum of t-gap and an independent
    # uniform [-1,1] draw shifted down by the other option's gap. Integrate
    # on each observed half-interval, splitting at its two breakpoints.
    def avg(probe_gap, other_gap, high):
        lo,hi=(0,1) if high else (-1,0)
        a = Q(probe_gap)-other_gap
        cuts=sorted({lo,hi,min(hi,max(lo,a-1)), min(hi,max(lo,a+1))})
        answer=Q(0)
        for x,y in zip(cuts,cuts[1:]):
            if y<=a-1:
                answer-=other_gap*(y-x)
            else:
                answer+=Q(y*y-x*x,2)-probe_gap*(y-x)
                if x>=a-1 and y<=a+1:
                    answer+=Q((1+a-x)**3-(1+a-y)**3,12)
        return answer

    types=[((0,0),Q(1,2)),((0,1),Q(1,4)),((1,0),Q(1,4))]
    def decode(gaps,x,y):
        return sum(y[o]*avg(gaps[x],gaps[1-x],o) for o in (0,1))/2
    values=[]
    for states in (1,2):
        # A decoder specifies switch/keep for each sign, state and incumbent.
        best=Q(0)
        for choices in product(list(product((0,1),repeat=2)),repeat=2*states):
            v=sum(mass*max(decode(g,j//states,choice) for j,choice in enumerate(choices))
                  for g,mass in types)
            best=max(best,v)
        values.append(best)
    assert values==[Q(13,48),Q(7,24)]
    print("Sign reports: incumbent-only optimum 13/48, one-bit optimum 7/24.")


if __name__=='__main__':
    exact_reopening()
    one_bit()
