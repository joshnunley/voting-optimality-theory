"""Paired one-ballot test of the priority designs, using the original split NK code.

No fit or selection. One six-issue block per fresh landscape, accurate forecasts,
equal weight for other settings of issues in a voter's direction assessment.
"""
import argparse
from pathlib import Path
import sys
import csv

import numpy as np

D, N, RUNS = 6, 100, 1000
CODES = np.arange(2**D)
BITS = (CODES[:,None] >> np.arange(D)) & 1
SIGNS = 2*BITS-1
WEIGHTS = np.array([[1]*D, [5]*3+[2]*3, [11]*2+[7]*2+[3]*2, [6,5,4,3,2,1]])
LABELS = ('majority','three_marks','three_tiers','full_ranking')


def profiles(nk, pop, issues, verify):
    # Index changes shared by all voters. Drop tables constant over the ballot.
    weights = np.zeros((nk.N,nk.N),dtype=int)
    weights[np.arange(nk.N)[:,None],nk.dep_indices] = nk.bit_weights
    weights = weights[:,issues]
    touched = np.flatnonzero(weights.any(axis=1))
    base = (pop[:,nk.dep_indices[touched]] * nk.bit_weights).sum(axis=2)
    changed = (BITS ^ pop[0,issues]) @ weights[touched].T
    u = np.zeros((N,2**D))
    for j,k in enumerate(touched):
        u += nk.fitness_mapping[k, base[:,j,None] ^ changed[None,:,j]]
    if verify:
        states = np.repeat(pop,len(BITS),axis=0)
        states[:,issues] = np.tile(BITS,(N,1))
        raw = nk.calculate_fitness_batch(states).reshape(u.shape)
        assert np.allclose(u-u[:, :1],raw-raw[:, :1],rtol=0,atol=1e-11)
    return u


def vote(u, additive):
    effects = u @ SIGNS / len(SIGNS)
    if additive:
        assert np.allclose(effects @ SIGNS.T, u-u.mean(axis=1,keepdims=True),atol=1e-10,rtol=0)
    # Stable tie convention for the strength order, with continuous draws.
    rank = np.argsort(np.argsort(-abs(effects),axis=1,kind='stable'),axis=1,kind='stable')
    assert np.all(effects != 0)
    votes = (WEIGHTS[:,rank] * np.sign(effects)).sum(axis=1)
    welfare = u.mean(axis=0)
    out = []
    for totals in votes:
        # Average exactly over independent fair ties at the issue level.
        allowed = (SIGNS*totals >= 0).all(axis=1)
        out.append(welfare[allowed].mean()-welfare.mean())
    return out


def run(path):
    sys.path.insert(0,str(path.resolve()))
    from run_experiment import NKLandscape, build_initial_solutions
    rows = []
    for k in (1,3,5):
        for alpha in (.5,1.):
            trials = []
            for i in range(RUNS):
                seed = 10000*i
                pop,public,private = build_initial_solutions(50,N,.5,seed)
                np.random.seed(seed+1000)
                nk = NKLandscape(50,k)
                nk.set_dependency_matrix(nk.build_split_dependency_matrix(50,k,public,private,alpha))
                issues = np.random.default_rng(seed+2000).choice(public,D,replace=False)
                trials.append(vote(profiles(nk,pop,issues,i<3), k==1 and alpha==1))
            data = np.array(trials)
            for j,rule in enumerate(LABELS):
                delta = data[:,j]-data[:,0]
                row = dict(K=k,alpha=alpha,voters=N,issues=D,draws=RUNS,rule=rule,
                           welfare_gain=data[:,j].mean(),vs_majority=delta.mean(),
                           paired_se=delta.std(ddof=1)/np.sqrt(RUNS))
                rows.append(row)
                print(k,alpha,rule,*(round(row[c],6) for c in ('welfare_gain','vs_majority','paired_se')), flush=True)
    fn = Path(__file__).resolve().parents[1]/'results'/'priority-nk.csv'
    with fn.open('w',newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    run(parser.parse_args().uroc)
