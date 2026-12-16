"""Compare rating and ranking formulas with random package profiles.

No latent welfare draws are needed. Each observation is an exact conditional
gain over uniform random choice for a simulated ranking profile. The common
election-wide noise law is used only to form posterior welfare.
"""
import csv
import math
from pathlib import Path

import numpy as np


def smooth(table, d, rates):
    # Each rate applies to a whole tensor product. The average is taken last.
    total = np.zeros_like(table)
    for r in rates:
        t = table.copy()
        for j in range(d):
            block = t.reshape(-1, 2, 1 << j)
            avg = (block[:, 0] + block[:, 1]) * ((1-r)/2)
            block *= r
            block[:, 0] += avg
            block[:, 1] += avg
        total += t
    return total / len(rates)


def sample(d, n, rates, reps, rng):
    m = 2**d
    stats = []
    chunk = max(1, min(1024, 2_000_000 // (m*n)))
    for j in range(0, reps, chunk):
        b = min(reps-j, chunk)
        # Rank 1 is best. Uniform utilities give posterior j/(m+1)
        # in the reverse convention used by the original simulation.
        ranks = rng.permuted(np.broadcast_to(np.arange(m, dtype=np.int32),
                                             (b,n,m)), axis=2)
        points = (ranks.mean(axis=1) + 1)/(m+1) - .5
        approval = ((ranks >= m//2).mean(axis=1) - .5)*(m/(2*(m+1)))
        posterior, top = smooth(np.stack([points,approval]),d,rates)
        winners = (points == points.max(axis=1,keepdims=True))
        stats.append(np.column_stack([posterior.max(axis=1),
                                      top.max(axis=1),
                                      (posterior*winners).sum(axis=1)/winners.sum(axis=1),
                                      points.max(axis=1)]))
    raw = np.vstack(stats)
    v, k, realized, v0 = raw.mean(axis=0)
    alpha = (np.mean([(1+r)**d for r in rates])-1)/(m-1)
    beta = np.mean([((1+r*s)/2)**d for r in rates for s in rates])
    prediction = math.sqrt(2*math.log(m)*beta/(12*n))
    def se(samples):
        return samples.std(ddof=1)/math.sqrt(reps)
    # A fully label-neutral tally has the trace factor exactly in expectation.
    diff = raw[:,2]-alpha*raw[:,3]
    assert abs(diff.mean()) < 7*se(diff)+1e-12
    assert k <= v + 7*se(raw[:,1]-raw[:,0])+1e-12
    return dict(issues=d, voters=n, profiles=reps, rates='/'.join(map(str,rates)),
                rank_optimum=v, rank_se=se(raw[:,0]), top_half_optimum=k,
                top_fraction=k/v, top_fraction_se=se(raw[:,1]-(k/v)*raw[:,0])/v,
                raw_borda=realized, borda_fraction=realized/v,
                borda_fraction_se=se(raw[:,2]-(realized/v)*raw[:,0])/v,
                rank_asymptote=prediction, asymptote_ratio=v/prediction,
                trace_factor=alpha, trace_prediction=alpha*v0,
                trace_difference_se=se(diff))


def main():
    rng = np.random.default_rng(680031)
    rows = []
    for n in (1, 7, 100):
        for d in (2, 4, 6, 8, 10, 12, 14, 16):
            if n*d > 1000 or (n==7 and d>14):
                continue
            runs = max(700, min(5000, 60_000_000//(n*2**d)))
            row = sample(d,n,[.5],runs,rng)
            rows.append(row)
            print(n,d,runs,*(round(row[k],4) for k in
                  ('top_fraction','borda_fraction','asymptote_ratio')),flush=True)
    # Two aligned accuracy distributions with identical mean and distinct spread.
    for rates in ([.1,.9], [0.,1.]):
        for d in (2,4,6,8,10):
            rows.append(sample(d,10,rates,2500,rng))
    output = Path(__file__).resolve().parents[1]/'results'/'package-limits.csv'
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
