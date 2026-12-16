"""Independent LPs and enumeration for temporary voting decisions, with/without records."""
from itertools import combinations, product
from math import ceil, sqrt
from pathlib import Path
import csv

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def constants(alpha, k):
    z = sqrt(alpha / k) / (sqrt(alpha / k) + sqrt(1-alpha+alpha/k))
    base = alpha * (1 - 1/k)
    return z, k*z*z if base < 1/k else base


def coverage(m, probes):
    incidence = [[int(i in sample) for sample in probes] for i in range(m)]
    a = np.column_stack((-np.asarray(incidence), np.ones(m)))
    result = linprog([0]*len(probes)+[-1], a, np.zeros(m),
                     [[1]*len(probes)+[0]], [1], method="highs")
    assert result.success
    return 1 + result.fun, result.x[:-1]


def direct_lp(landscapes, probes):
    """Optimize all probe and continuation lotteries with common first reports.

    Variables are the sample probability and the joint weights of each sample
    with each choice at each possible actual sampled report. No symmetry imposed.
    """
    m, cols = landscapes.shape[1:]
    assert np.all(landscapes[:, :, 0] == landscapes[0, :, 0])
    actions = {}
    inequalities, equalities = [], []
    # variable 0 bounds regret, 1...len(probes) are sample probabilities
    equalities.append([(j+1, 1) for j in range(len(probes))])
    start = 1 + len(probes)
    for w in landscapes:
        loss = w.max() - w.max(axis=0)
        row = [(0, -1)]
        for j, sample in enumerate(probes):
            reports = w[list(sample)]
            key = (j, tuple((reports-reports[:, :1]).ravel()))
            if key not in actions:
                a = start + len(actions)*cols
                actions[key] = a
                equalities.append([(j+1, -1)]+[(a+b, 1) for b in range(cols)])
            row.extend((actions[key]+b, x) for b,x in enumerate(loss) if x)
        inequalities.append(row)
    count = start + len(actions)*cols

    def matrix(rows):
        i, j, v = zip(*[(i, j, v) for i, row in enumerate(rows) for j, v in row])
        return coo_matrix((v, (i, j)), shape=(len(rows), count)).tocsr()

    lp = linprog([1]+[0]*(count-1), matrix(inequalities), np.zeros(len(inequalities)),
                 matrix(equalities), [1]+[0]*(len(equalities)-1), method="highs")
    assert lp.success, lp.message
    return lp.fun


def uniform_lottery(loss, move):
    return (1-move)*loss[:, 0] + move*loss[:, 1:].mean(axis=1)


def favorite_lottery(loss, reports, prob):
    n,k = reports.shape
    if k == 1:
        return loss[:, 1]
    favorite = loss[np.arange(n), 1 + reports.argmax(axis=1)]
    return prob*favorite + (1-prob)*(loss[:, 1:].sum(axis=1)-favorite)/(k-1)


def full_recall(tables, probes, mass, alpha):
    """Evaluate integrated losses table by table. Tables in [0,1]."""
    k = tables.shape[2]-1
    _, r = constants(alpha, k)
    if alpha < 1e-12:
        return np.zeros(len(tables))
    b, gamma = alpha*(1-1/k), r/alpha
    loss = tables.max(axis=(1, 2))[:, None]-tables.max(axis=1)
    h = tables[:, :, 0].max(axis=1)
    total = np.zeros(len(tables))
    for sample, p in zip(probes, mass):
        c = tables[:, sample, 1:].max(axis=1)
        d = h-c.min(axis=1)
        t = np.where(d <= b, 1,
                     np.where(d >= 1/k, 0, alpha*(1-d) /
                              ((1-alpha)*np.maximum(d, 0)+alpha/k)))
        spread = c.max(axis=1)-np.minimum(h, c.min(axis=1))
        a = 1-(k-1)*(1-gamma)
        fav = a/np.maximum(a, 1-(k-1)*spread)
        total += p*np.where(c.max(axis=1) > h,
                            favorite_lottery(loss, c, fav), uniform_lottery(loss, t))
    return total


def finite(tables):
    """Evaluate private-state rules by integrating over state and action coins."""
    n,m,cols = tables.shape
    k, alpha = cols-1, 1-1/m
    z,r = constants(alpha,k)
    loss = tables.max(axis=(1, 2))[:, None]-tables.max(axis=1)
    h = tables[:, :, 0].max(axis=1)
    deficits = h[:, None]-tables[:, :, 0]
    total = np.zeros(n)
    for i in range(m):
        g = tables[:, i, 1:]-tables[:, i, :1]
        high, low = g.max(axis=1), g.min(axis=1)
        spread = high-low
        if k <= 2:
            q = 1-2*z
            steps = 3 if k == 1 else ceil(10/q)
            units = np.minimum(np.floor(deficits[:, i]*steps), steps-1)
            d0 = units/steps - low
            weight = deficits[:, i]*steps-units
            if k == 1:
                def action(x):
                    return np.where(x <= 0, 1, np.maximum(2*z-x, 0))
            else:
                def action(x):
                    return np.clip(4*z-2*x, 0, 1)
            move = (1-weight)*action(d0)+weight*action(d0+1/steps)
            cost = uniform_lottery(loss, move)
            if k == 2:
                spread0 = np.maximum(spread, spread-d0-1/steps)
                prob = (r/alpha) / np.maximum(r/alpha, 1-spread0)
                cost = np.where(d0 <= spread, favorite_lottery(loss, g, prob), cost)
        else:
            threshold = np.maximum(1, np.ceil(deficits[:, i]/r))*r
            best = favorite_lottery(loss, g, 1)
            small = np.where((high >= 0) & (np.maximum(high, spread) >= 1/k),
                             best, np.where(low < -1/k, loss[:, 0],
                                            loss[:, 1:].mean(axis=1)))
            large = np.where(high >= threshold, best, loss[:, 0])
            cost = np.where(deficits.max(axis=1) < 1/k, small, large)
        total += cost/m
    return total


def grid_test(m,k,steps,probes):
    alpha, mass = coverage(m, probes)
    z,r = constants(alpha,k)
    singles = all(len(e)==1 for e in probes)
    size = m*(k+1)
    count = (steps+1)**size
    worst_full = worst_record = 0.
    for start in range(0, count, 50000):
        indexes = np.arange(start,min(start+50000,count))[:,None]
        vals = (indexes // (steps+1)**np.arange(size)) % (steps+1)
        tables = vals.reshape(-1,m,k+1)/steps
        worst_full = max(worst_full, full_recall(tables, probes, mass, alpha).max())
        if singles:
            worst_record = max(worst_record, finite(tables).max())
    assert max(worst_record,worst_full) < r+1e-11, (m,k,r,worst_record,worst_full)
    d = z if alpha*(k-1)<1 else 0
    # The LP uses every binary continuation at this fixed initial column
    # for small games. Larger cases use all peaks plus extra random worlds.
    if m*k <= 10:
        continuation = np.array(list(product((0.,1.),repeat=m*k)))
    else:
        rng = np.random.default_rng(m*1000+k)
        continuation = np.vstack([np.zeros(m*k),np.eye(m*k),
                                  rng.integers(2, size=(200,m*k))])
    worlds = np.full((len(continuation),m,k+1), float(d))
    worlds[:,:,1:] = continuation.reshape(-1,m,k)
    lp = direct_lp(worlds,probes)
    assert abs(lp-r)<1e-8
    assert abs(full_recall(worlds, probes, mass, alpha).max()-r)<1e-10
    if singles:
        assert abs(finite(worlds).max()-r)<1e-10
    print(m,k+1,probes, count, r, lp, worst_full, worst_record if singles else '-')
    return (m,k+1,' '.join(''.join(map(str,p)) for p in probes),1-alpha,steps,count,
            worst_full,worst_record if singles else '',len(worlds),r,lp)


def stress_tests():
    rng = np.random.default_rng(4311)
    trials = 0
    for m in (2,3,4,8,19,200):
        for k in (1,2,3,4,8):
            z,r = constants(1-1/m,k)
            n = 2000
            x = rng.random((n,m,k+1))
            # Include near-equality tests around the critical deficit
            # with heterogeneous initial columns.
            d = np.clip(z+rng.normal(0,.1/m,(n//2,1)),0,1)
            x[:n//2,:,0] = d*rng.random((n//2,m))
            x[:n//2,0,0] = d[:,0]
            x[:n//2,:,1:] = 0
            x[np.arange(n//4),rng.integers(m,size=n//4),1] = 1
            value = finite(x)
            assert value.max() <= r+1e-11, (m,k,r,value.max())
            trials += len(x)
    print("Random and near-binding tests:",trials)


if __name__ == "__main__":
    rows = []
    for m,k,h in [(2,1,19),(2,2,6),(2,3,3),(2,4,2),(3,1,5),(3,2,2),(3,3,1)]:
        rows.append(grid_test(m,k,h,[(i,) for i in range(m)]))
    for m,k,h,t in [(3,1,5,2),(3,2,2,2),(3,3,1,2),(4,3,1,3),(5,3,1,4)]:
        rows.append(grid_test(m,k,h,list(combinations(range(m),t))))
    rows.append(grid_test(4,2,1,[(0,1),(0,2),(1,2),(2,3)]))
    stress_tests()
    with (Path(__file__).resolve().parents[1]/"results/agendas.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["rows","columns","probes_zero_based","coverage","subdivisions",
                    "tables","max_full_rule","max_private_rule","lp_worlds",
                    "continuum_value","lp_value"])
        w.writerows(rows)
