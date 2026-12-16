"""Stop when the existing random pair ballots identify quadratic welfare.

The experimental rule flips each selected issue while learning. At checkpoints
it solves the linear system using *only* the observations made so far.
Subsequent ballots implement the learned optimum. The completion time below
requires every issue to have been visited after identification, even if some
already had their target signs. No claim on welfare before completion.
"""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np

from check_nk import project
from learning import optimize
from learning_nk import D, VOTERS, TOL


def identify(pairs, states, margins, couplings):
    """Recover from measured gradients, clearing edges by exact repeats.

    Returns None if the available evidence fails the rank test. Missing
    visits to a coordinate preclude learning its field. The data include
    the mixed difference within each offered pair, obtained directly.
    """
    d = states.shape[1]
    ix = pairs.reshape(-1)
    if len(set(ix))<d:
        return None
    direct = np.zeros((d,d))
    u,v=pairs.T
    direct[u,v]=direct[v,u]=couplings
    contexts=states[np.arange(len(ix))//2]
    # Remove the edges read directly on some ballot.
    y=margins.reshape(-1)-np.sum(direct[ix]*contexts,axis=1)
    eligible=np.ones((d,d),dtype=bool)
    eligible[u,v]=eligible[v,u]=False
    np.fill_diagonal(eligible,False)
    indices=[np.flatnonzero(ix==i) for i in range(d)]
    ref=np.array([a[0] for a in indices])
    change=contexts-contexts[ref[ix]]
    diff=y-y[ref[ix]]
    # Identical residuals imply no still-unknown neighbor changed, almost surely.
    # In each equal group it suffices to compare consecutive contexts.
    order=np.lexsort((y,ix))
    first,second=order[:-1],order[1:]
    same=(ix[first]==ix[second]) & (abs(y[first]-y[second])<=TOL)
    left,right=first[same],second[same]
    i,j=np.nonzero(contexts[left]!=contexts[right])
    ii=ix[left[i]]
    eligible[ii,j]=eligible[j,ii]=False
    a,b=np.nonzero(np.triu(eligible,1))
    # Incidence form shares a single unknown between the two endpoints.
    if len(a):
        if len(a)>len(ix)-d:
            return None
        design=(change[:,b]*(ix[:,None]==a))+(change[:,a]*(ix[:,None]==b))
        weights,_,rank,_=np.linalg.lstsq(design,diff,rcond=1e-10)
        if rank<len(a):
            return None
        assert np.max(abs(design@weights-diff))<1e-8
        direct[a,b]=direct[b,a]=weights
    h=margins.reshape(-1)[ref]-np.sum(contexts[ref]*direct,axis=1)
    edges={(i,j):float(direct[i,j]) for i,j in zip(*np.triu_indices(d,1))
           if abs(direct[i,j])>TOL}
    return h,edges


def exploration(nk,pop,public,seed,limit,verify):
    rng=np.random.RandomState(seed)
    pairs=np.empty((limit,2),dtype=int)
    labels=np.arange(D)
    for j in range(limit):
        rng.shuffle(labels)
        pairs[j]=labels[:2]
    # The proposed probes are independent of the ballots and can be batched.
    # A prefix alone is passed to identify(). Only pair labels after that
    # prefix are used by the subsequent implementation stage.
    flip=np.zeros((limit,D),dtype=int)
    flip[np.arange(limit)[:,None],pairs]=1
    states=np.ones_like(flip)
    states[1:]=1-2*(flip[:-1].cumsum(axis=0)%2)
    states*=2*pop[0,public]-1
    fields,J=project(nk,pop,public)
    h=fields.mean(axis=0)
    # Evaluate the four actual packages per vote from mean welfare.
    # Extract both derivatives and the edge from ballot contrasts.
    effects=(h+states@J)[np.arange(limit)[:,None],pairs]
    x=states[np.arange(limit)[:,None],pairs]
    g=J[pairs[:,0],pairs[:,1]]
    gains=-2*x*effects
    joint=gains.sum(axis=1)+4*g*x.prod(axis=1)
    if verify:
        first=states[:12]
        trial=np.repeat(first[:,None,:],4,axis=1)
        for k,(i,j) in enumerate(pairs[:len(first)]):
            trial[k,[1,3],i]*=-1
            trial[k,[2,3],j]*=-1
        raw=np.tile(pop,(4*len(first),1))
        raw[:,public]=np.repeat((trial.reshape(-1,D)+1)//2,len(pop),axis=0)
        w=nk.calculate_fitness_batch(raw).reshape(len(first),4,-1).mean(axis=2)
        assert np.max(abs(w[:,1:]-w[:,:1]-np.c_[gains,joint][:len(first)]))<1e-9
    measurements=-gains*x/2
    mixed=(joint-gains.sum(axis=1))*x.prod(axis=1)/4
    # Monotone test: more direct edges, more zero witnesses, and more equations
    # can only preserve identifiability on the probability-one generic event.
    def check(n):
        return identify(pairs[:n],states[:n],measurements[:n],mixed[:n])
    lo,hi=0,1
    while hi<limit and check(hi) is None:
        lo,hi=hi,min(2*hi,limit)
    assert check(hi) is not None
    while hi>lo+1:
        mid=(hi+lo)//2
        if check(mid) is None:
            lo=mid
        else:
            hi=mid
    # This is equivalent to checking each ballot as it arrives. Verify this
    # directly on a subset of runs, including all prefixes before acceptance.
    if verify:
        assert all(check(n) is None for n in range(1,hi))
    hats,edges=check(hi)
    target=np.array(optimize(hats,edges))
    assert np.max(abs(hats-h))<1e-8
    assert set(edges)=={(i,j) for i,j in zip(*np.triu_indices(D,1)) if J[i,j]!=0}
    assert max((abs(J[i,j]-w) for (i,j),w in edges.items()),default=0)<1e-8
    x = states[hi].copy()
    remaining=set(range(D))
    for t in range(hi,len(pairs)):
        ij=pairs[t]
        x[ij]=target[ij]
        remaining.difference_update(ij)
        if not remaining:
            assert np.array_equal(x,target)
            return hi,t+1
    raise AssertionError("increase the simulated agenda length")


def run(path,runs):
    sys.path.insert(0,str(path.resolve()))
    from run_experiment import NKLandscape,build_initial_solutions
    records=[]
    for alpha in (0.,.25,.5,.75,1.):
        data = []
        for r in range(runs):
            seed=10000*r
            pop,public,private=build_initial_solutions(2*D,VOTERS,.5,seed)
            np.random.seed(seed+1000)
            nk=NKLandscape(2*D,1)
            nk.set_dependency_matrix(nk.build_split_dependency_matrix(
                nk.N,1,public,private,alpha))
            data.append(exploration(nk,pop,public,seed+2000,640,r<3))
        x,y=np.array(data).T
        row=dict(alpha=alpha,runs=runs,voters=VOTERS,issues=D,
                 mean_identification=x.mean(),median_identification=np.median(x),
                 mean_complete=y.mean(),median_complete=np.median(y),
                 p95_complete=np.quantile(y,.95,method='higher'),max_complete=y.max())
        for t in (91,99,125,150,175,200,250,300):
            row[f"by_{t}"]=np.mean(y<=t)
        records.append(row)
        print(alpha,"median times",np.median(x),np.median(y),
              "by 99,150,200",row['by_99'],row['by_150'],row['by_200'],flush=True)
    path=Path(__file__).resolve().parents[1]/'results'/'random-memory-nk.csv'
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    parser.add_argument('--runs',type=int,default=1000)
    args=parser.parse_args()
    run(args.uroc,args.runs)
