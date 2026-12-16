"""Test the six-sweep decoder on the original split NK generator at K=1.

Only the four local cardinal scores (their mean over people) are available
to the learner. Simulation code precomputes the queried states because
the acquisition path is nonadaptive. Ground truth is used only for checks,
scoring the final outcomes and separately running the comparison rules.
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

from check_nk import project, SPINS
from learning import schedule, decode, optimize

D, VOTERS = 25, 100
ANCHORS, CODES = schedule(D)
PAIRS = [(i,i+1) for i in range(0,D-1,2)]+[(D-1,0)]
FIXED = PAIRS*len(ANCHORS)
TOL = 2e-10


def acquisition_path():
    """Produce two proposals per marginal comparison, along the feasible face."""
    states = []
    for old,target in zip(ANCHORS,ANCHORS[1:]):
        x = list(old)
        for i in range(D):
            for sign in (1,-1):
                x[i] = sign
                states.append(x.copy())
            x[i]=target[i]
        assert tuple(x)==target
    return np.asarray(states,dtype=int)


QUERIES = acquisition_path()


def mean_scores(nk, pop, public, check):
    """Equivalent to averaging the original fitnesses for every queried state."""
    base = (pop[:,nk.dep_indices]*nk.bit_weights).sum(axis=2)
    changes = np.zeros((nk.N,nk.N),dtype=int)
    changes[np.arange(nk.N)[:,None],nk.dep_indices] = nk.bit_weights
    flips = ((1-QUERIES)//2) @ changes[:,public].T
    table = np.array([nk.fitness_mapping[np.arange(nk.N),base^s].mean(axis=0)
                      for s in range(4)])
    values = table[flips,np.arange(nk.N)].sum(axis=1)
    if check:
        samples = np.tile(pop,(len(QUERIES),1))
        samples[:,public] ^= np.repeat((1-QUERIES)//2,len(pop),axis=0)
        raw = nk.calculate_fitness_batch(samples).reshape(-1,len(pop)).mean(axis=1)
        assert np.max(abs(raw-values))<1e-10
    return values.reshape(len(ANCHORS)-1,D,2)


def learn(ballots):
    diffs = ((ballots[:,:,0]-ballots[:,:,1])/2).T
    h,edges = decode(diffs,ANCHORS,CODES,TOL)
    target = np.asarray(optimize(h,edges))
    x = np.array(ANCHORS[-1])
    for i,j in PAIRS:
        x[[i,j]]=target[[i,j]]
    assert np.array_equal(x,target)
    return target,np.array(h),edges


def vote(initial,fields,J,agenda,borda):
    """Proposals ordered 00, 01, 10, 11. First maximal total wins ties."""
    x = initial.copy()
    voters = fields if borda else fields.mean(axis=0,keepdims=True)
    for i,j in agenda:
        g = voters[:,[i,j]]+(J[[i,j]] @ x)
        g -= J[i,j]*x[[j,i]]
        u = g@SPINS.T + J[i,j]*(SPINS[:,0]*SPINS[:,1])
        scores = u.argsort(axis=1).argsort(axis=1).sum(axis=0) if borda else u[0]
        x[[i,j]]=SPINS[scores.argmax()]
    return x


def experiment(nk,pop,public,rng,check):
    first = 2*pop[0,public]-1
    target,h,edges = learn(mean_scores(nk,pop,public,check))
    # The decoder is finished. Recover coefficients independently from the
    # raw tables for validation, and only then evaluate the learned state.
    fields,J = project(nk,pop,public)
    real = fields.mean(axis=0)
    edges_true = {(i,j):float(J[i,j]) for i,j in zip(*np.triu_indices(D,1)) if J[i,j]}
    assert edges.keys() == edges_true.keys()
    error = max(np.max(abs(h-real*first)),max((abs(edges[i,j]-w*first[i]*first[j])
                                             for (i,j),w in edges_true.items()),default=0))
    assert error<1e-8
    x_learn = target*first
    def value(x):
        return x @ real + .5*x @ J @ x
    optimum = value(np.array(optimize(real,edges_true)))
    assert abs(optimum-value(x_learn))<1e-8
    # The random agenda has the same length. A new uniform pair per ballot.
    random_pairs = []
    labels = np.arange(D)
    for _ in FIXED:
        rng.shuffle(labels)
        random_pairs.append(tuple(labels[:2]))
    out = [optimum-value(first),len(edges_true),error]
    for agenda in [FIXED,random_pairs]:
        for borda in [False,True]:
            realized = vote(first,fields,J,agenda,borda)
            loss = optimum-value(realized)
            assert loss>=-1e-8
            out.append(max(0.,loss))
    if check:
        last=pop.copy()
        last[:,public]=(x_learn+1)//2
        raw=(nk.calculate_fitness_batch(last)-nk.calculate_fitness_batch(pop)).mean()
        assert abs(out[0]-raw)<1e-9
    return out


def run(path,runs):
    sys.path.insert(0,str(path.resolve()))
    from run_experiment import NKLandscape,build_initial_solutions
    records = []
    for alpha in (0.,.25,.5,.75,1.):
        data = []
        for r in range(runs):
            seed=10000*r
            pop,public,private=build_initial_solutions(2*D,VOTERS,.5,seed)
            np.random.seed(seed+1000)
            nk = NKLandscape(2*D,1)
            nk.set_dependency_matrix(nk.build_split_dependency_matrix(
                nk.N,1,public,private,alpha))
            data.append(experiment(nk,pop,public,np.random.RandomState(seed+2000),r<3))
        a = np.array(data)
        for k,(agenda,rule) in enumerate([('sweep','Score'),('sweep','Borda'),
                                         ('random','Score'),('random','Borda')]):
            loss = a[:,k+3]
            records.append(dict(alpha=alpha,runs=runs,voters=VOTERS,issues=D,
                                votes=len(FIXED),agenda=agenda,rule=rule,
                                optimal_gain=a[:,0].mean(),mean_edges=a[:,1].mean(),
                                max_coefficient_error=a[:,2].max(),
                                missed_fraction=(loss>1e-8).mean(),mean_loss=loss.mean(),
                                paired_se=loss.std(ddof=1)/np.sqrt(runs)))
        print(alpha,runs,"optimum",round(a[:,0].mean(),4),"avg losses",
              np.round(a[:,3:].mean(axis=0),5),flush=True)
    path=Path(__file__).resolve().parents[1]/'results'/'learning-nk.csv'
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    parser.add_argument('--runs',type=int,default=1000)
    args=parser.parse_args()
    assert args.runs>=2
    run(args.uroc,args.runs)
