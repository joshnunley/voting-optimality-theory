"""Exact small elections for the limited-record matching results."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path
import csv


@lru_cache(None)
def gain(size):
    return Q(sum(comb(size,i)*abs(size-2*i) for i in range(size+1)),2**size)


@lru_cache(None)
def best(n,groups):
    # Exact dynamic program over all positive compositions.
    if groups == 1:
        return gain(n)
    return max(gain(i)+best(n-i,groups-1) for i in range(1,n-groups+2))


def greedy(n,groups):
    sizes = [1]*groups
    while n-sum(sizes) >= 2:
        i = sizes.index(min(sizes))
        sizes[i] += 2
    sizes[0] += n-sum(sizes)
    return sorted(sizes)


def interpolated(n,groups):
    if n <= groups:
        return n
    t = Q(n,groups)
    lo = int(t)
    if lo % 2 == 0:
        lo -= 1
    return groups*(gain(lo)+(t-lo)/2*(gain(lo+2)-gain(lo)))


def full(m, rounds):
    sizes = greedy(m,min(m,2**rounds))
    codes = tuple(index for index,s in enumerate(sizes) for _ in range(s))
    # Enumerate the entire posterior matching for each transcript.
    observations = defaultdict(list)
    for pi in permutations(range(m)):
        observations[tuple(codes[j] for j in pi)].append(pi)
    score = 0
    for seen,options in observations.items():
        for signals in product((-1,1),repeat=m):
            for i,group in enumerate(seen):
                margin = sum(signals[p[i]] for p in options)
                majority = sum(signals[j] for j in range(m) if codes[j]==group)
                assert margin*sizes[group] == majority*len(options)
                score += abs(margin)
    return Q(score,factorial(m)*2**m)


def encoders(m, rounds, k):
    # Zero word means default. Every nonzero word is kept in a list whose
    # positions are supplied by the public flags on the source coordinates.
    groups = min(k,2**rounds-1)
    counts = greedy(k,groups) if groups else []
    words = [c for c,s in enumerate(counts,1) for _ in range(s)]
    words.extend([0]*(m-len(words)))
    for pi in permutations(range(m)):
        flags = [0]*m
        record = []
        for j in reversed(range(rounds)):
            for i in range(m):
                bit = (words[pi[i]] >> j) & 1
                pos = sum(flags[:i])
                if flags[i]:
                    record[pos] = 2*record[pos]+bit
                elif bit:
                    flags[i] = 1
                    record.insert(pos,1)
                assert len(record) <= k and all(t.bit_length()<=rounds for t in record)
        # Decode in order, deleting used words as each incumbent is replaced.
        for i in range(m):
            decoded = record.pop(0) if flags[i] else 0
            assert decoded == words[pi[i]]
        assert not record


def binary_fields():
    m = Q(3,4)
    for h in (Q(i,4) for i in range(-8,9)):
        values = []
        for x in (-1,1):
            g = max(h*y+2*z*y+m*x*z for z,y in product((-1,1),repeat=2))
            assert g == 2+abs(h+m*x)
            values.append(g)
        assert (values[1]-values[0])/2 == max(-m,min(m,h))


def run():
    binary_fields()
    for m in range(1,101):
        for groups in range(1,m+1):
            optimum = best(m,groups)
            predicted = sum(gain(s) for s in greedy(m,groups))
            assert predicted==optimum
            assert 0 <= interpolated(m,groups)-optimum <= 1
    for m in range(2,7):
        for rounds in range(4):
            assert full(m,rounds)==best(m,min(m,2**rounds))
            for k in range(m+1):
                encoders(m,rounds,k)
    results=[]
    for m in (8,16,25,64,100):
        for rounds in range((m-1).bit_length()+1):
            groups=min(m,2**rounds)
            sizes=greedy(m,groups)
            results.append(dict(links=m,rounds=rounds,groups=groups,
                           sizes=' '.join(map(str,sizes)),gain=best(m,groups),
                           full_fraction=float(best(m,groups)/m)))
    path=Path(__file__).resolve().parents[1]/'results'/'link-groups.csv'
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=results[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    print('Checked 5050 grouping optima, 20 complete posterior comparisons,')
    print('all early memory encoders for 2 through 6 links and binary field clipping.')


if __name__=='__main__':
    run()
