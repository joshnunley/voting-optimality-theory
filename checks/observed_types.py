"""Test the 91-vote record with heterogeneous accuracy and hidden traits.

Only the local half differences of each voter's reported scores are
passed to learn(). Each issue's first comparison is retained individually.
No personal trait labels or global fitness tables enter the decision rule.
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

from check_nk import project
from learning import decode, optimize
from learning_nk import ANCHORS, CODES, D, VOTERS, TOL, QUERIES

SIZES = (10,30,100)


def displayed_contrasts(nk,pop,public,fields,J,check):
    """Simulate comparisons along the deterministic acquisition path."""
    start=2*pop[0,public]-1
    contexts=QUERIES[::2]*start
    i=np.arange(len(contexts))%D
    shared=(contexts@J)[np.arange(len(contexts)),i]
    observed=((fields[:,i]+shared)*start[i]).reshape(len(pop),-1,D)
    if check:
        trial=np.tile(pop,(len(QUERIES),1))
        trial[:,public]^=np.repeat((1-QUERIES)//2,len(pop),axis=0)
        table=nk.calculate_fitness_batch(trial).reshape(-1,D,2,len(pop))
        raw=((table[:,:,0]-table[:,:,1])/2).transpose(2,0,1)
        assert np.max(abs(raw-observed))<1e-10
    return observed


def learn(ballots,rate=.5):
    # Relative signs. Context changes are common to every ballot within
    # the electorate. Only the first comparison per issue needs deduplication.
    margins=ballots.mean(axis=0).T
    h,edges=decode(margins,ANCHORS,CODES,TOL)
    base=np.empty(D)
    for i,row in enumerate(ballots[:,0,:].T):
        values=np.sort(row)
        keep=np.r_[True,np.diff(values)>TOL]
        base[i]=np.mean(values[keep])
    h=np.array(h)
    shift=base-margins[:,0]
    raw=np.asarray(optimize(h,edges))
    adjusted=np.asarray(optimize(h+(1-rate)*shift,edges))
    return raw,adjusted,h,edges,shift


def trial(alpha,r):
    from run_experiment import NKLandscape,build_initial_solutions
    seed=10000*r
    pop,public,private=build_initial_solutions(2*D,VOTERS,.5,seed)
    np.random.seed(seed+1000)
    nk=NKLandscape(2*D,1)
    nk.set_dependency_matrix(nk.build_split_dependency_matrix(
        2*D,1,public,private,alpha))
    fields,J=project(nk,pop,public)
    ballots=displayed_contrasts(nk,pop,public,fields,J,r<3)
    start=2*pop[0,public]-1
    # Verification from the true landscape averaged over all personal types.
    # Pair each proxy string with its complement; linear effects cancel.
    complement=pop[:1].copy()
    complement[:,private]^=1
    population_fields=project(nk,np.vstack([pop[:1],complement]),public)[0].mean(axis=0)
    edges_true={(i,j):J[i,j] for i,j in zip(*np.nonzero(np.triu(J,1)))}
    personal=nk.dependency_matrix
    links=personal[np.ix_(public,private)]+personal[np.ix_(private,public)].T
    out=[]
    for n in SIZES:
        raw,adj,h,edges,shift=learn(ballots[:n])
        truth=.5*population_fields+.5*fields[:n].mean(axis=0)
        target=np.asarray(optimize(truth,edges_true))
        assert np.max(abs(h-start*fields[:n].mean(axis=0)))<1e-9
        assert set(edges)==set(edges_true)
        assert all(abs(edges[i,j]-J[i,j]*start[i]*start[j])<1e-9 for i,j in edges)
        def value(x):
            return x@truth+.5*x@J@x
        cover=True
        for i in range(D):
            count=np.count_nonzero(links[i])
            row=np.sort(ballots[:n,0,i])
            covered=(1+np.sum(np.diff(row)>TOL)==2**count)
            if covered:
                assert abs(h[i]+shift[i]-population_fields[i]*start[i])<1e-9
            cover &= covered
        loss=value(target)-value(raw*start)
        corrected=value(target)-value(adj*start)
        assert min(loss,corrected)>-1e-8
        assert not cover or corrected<1e-8
        out.append([cover,max(0.,loss),max(0.,corrected),
                    loss>1e-8,corrected>1e-8,loss>corrected+1e-8,
                    corrected>loss+1e-8])
    return out


def run(path,runs):
    sys.path.insert(0,str(path.resolve()))
    records=[]
    for alpha in (0.,.25,.5,.75,1.):
        draws=np.array([trial(alpha,i) for i in range(runs)])
        for j,n in enumerate(SIZES):
            a=draws[:,j]
            coverage,loss,corrected,m1,m2,better,worse=a.mean(axis=0)
            row=dict(alpha=alpha,voters=n,mean_accuracy=.5,runs=runs,
                coverage=coverage,raw_gap=loss,adjusted_gap=corrected,
                raw_miss=m1,adjusted_miss=m2,better=better,worse=worse,
                improvement=loss-corrected,
                paired_se=(a[:,1]-a[:,2]).std(ddof=1)/np.sqrt(runs))
            records.append(row)
            print(alpha,n,np.round(a.mean(axis=0)[:5],6),flush=True)
    output=Path(__file__).resolve().parents[1]/'results'/'observed-types.csv'
    with output.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    parser.add_argument('--runs',type=int,default=1000)
    args=parser.parse_args()
    assert 2<=args.runs
    run(args.uroc,args.runs)
