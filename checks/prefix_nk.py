"""A fixed-horizon experiment on random pair ballots.

For each queried pair the rule receives three Walsh coefficients on
the two-face. Their inputs are exactly the four mean scores up to an
unknown common offset. No future pairs or unqueried scores are used.
"""
from pathlib import Path
import sys
import argparse
import csv
from itertools import combinations

import numpy as np

from check_nk import project, SPINS
from learning import optimize
from learning_nk import D,VOTERS,TOL


def local_votes(x,pair,h,J):
    i,j=pair
    edge=J[i,j]
    a=h[i]+J[i]@x-edge*x[j]
    b=h[j]+J[j]@x-edge*x[i]
    return a,b,edge


def score(a,b,edge):
    if not edge:
        return (1 if a>0 else -1,1 if b>0 else -1)
    return SPINS[np.argmax([-a-b+edge,-a+b-edge,a-b-edge,a+b+edge])]


def infer(history,x):
    # Each row of the record holds a context and a derivative for one issue.
    direct=np.zeros((D,D))
    seen=np.zeros((D,D),bool)
    rows=[[] for _ in x]
    for old,(i,j),(a,b,edge) in history:
        direct[i,j]=direct[j,i]=edge
        seen[i,j]=seen[j,i]=True
        rows[i].append((old,a+edge*old[j]))
        rows[j].append((old,b+edge*old[i]))
    # Form pairs of reports once. Residuals are linear in the unknown edges.
    changes=[]
    for k,row in enumerate(rows):
        for (u,a),(v,b) in combinations(row,2):
            changes.append((k,(u-v)//2,(a-b)*.5))
    while changes:
        prior=seen.sum()
        candidates={}
        updates={}
        keep=[]
        for i,vec,w in changes:
            z=w-vec@direct[i]
            if abs(z)<TOL:
                for j in np.flatnonzero(vec):
                    seen[i,j]=seen[j,i]=True
                continue
            keep.append((i,vec,w))
            js=np.flatnonzero(vec*(~seen[i]))
            if len(js)==1:
                j=js[0]
                updates[min(i,j),max(i,j)]=z*vec[j]
            for j in js:
                if j<i:
                    bucket=candidates.get((j,i),())
                    if any(abs(z*vec[j]-u)<TOL for u in bucket):
                        updates[j,i]=z*vec[j]
                else:
                    candidates.setdefault((i,j),[]).append(z*vec[j])
        if not updates and seen.sum()==prior:
            break
        for (i,j),z in updates.items():
            seen[i,j]=seen[j,i]=True
            direct[i,j]=direct[j,i]=z
        changes=keep
    h=np.array([row[-1][1]-direct[k]@row[-1][0] if row else 0. for k,row in enumerate(rows)])
    edges={(i,j):z for i,row in enumerate(direct) for j,z in enumerate(row)
           if i<j and abs(z)>TOL}
    xnew=np.array(optimize(h,edges))
    return xnew,h,direct


def procedure(start,pairs,h,J,verify=False,wait=False):
    """Use reports on the realized path. The audit never enters a choice."""
    x=start.copy()
    history=[]
    triggered=not wait
    last={}
    for t,ij in enumerate(pairs):
        terms=local_votes(x,ij,h,J)
        if t<62:
            history.append((x.copy(),ij,terms))
        if not triggered and t<35:
            if abs(terms[2])>TOL:
                triggered=True
            for k,i in enumerate(ij):
                margin=terms[k]+terms[2]*x[ij[1-k]]
                if i in last and abs(last[i]-margin)>TOL:
                    triggered=True
                last[i]=margin
        if t<35 and triggered:
            x[ij]*=-1
        elif t<46 or t>=88:
            x[ij]=score(*terms)
        else:
            if t in (46,62):
                plan,est,learned=infer(history,x)
                active=np.any(learned!=0,axis=1)
                mask=abs(learned)>TOL
                assert np.max(abs((learned-J)[mask]),initial=0)<1e-8
                missed=np.count_nonzero(np.triu((abs(learned-J)>TOL),1))
                exact=np.max(abs(est-h))<1e-8 and missed==0
                if t==62:
                    snapshot=x.copy()
            action=np.asarray(score(*terms)).copy()
            action[active[ij]]=plan[ij[active[ij]]]
            # With one prescribed sign, optimize the free sign on this ballot.
            if active[ij].sum()==1 and terms[2]:
                k=int(active[ij[0]])
                action[k]=1 if terms[k]+terms[2]*action[1-k]>0 else -1
            x[ij]=action
        if t==87:
            before_finish=x.copy()
    if verify:
        # At this point all choices are fixed. Compare with the best reachable
        # outcome over the second period of planned changes on this trajectory.
        offered=np.zeros(D,bool)
        offered[np.array(pairs[62:88]).ravel()]=True
        h0=(h+J@(snapshot*(~offered)))*offered
        sub=J*offered[:,None]*offered[None,:]
        best=np.array(optimize(h0,coefficients(sub)))
        best[~offered]=snapshot[~offered]
        cut=(offered[:,None]!=offered[None,:])
        bound=2*(abs(J-learned).sum()+abs(learned[cut]).sum())
        loss=value(best,h,J)-value(before_finish,h,J)
        assert -1e-8<=loss<=bound+1e-8
        assert value(x,h,J)>=value(before_finish,h,J)-1e-8
    return x,missed,exact,triggered


def coefficients(J):
    return {(i,j):J[i,j] for i,j in zip(*np.nonzero(np.triu(J,1)))}


def value(x,h,J):
    return x@h+.5*x@J@x


def draw(seed,alpha):
    from run_experiment import NKLandscape,build_initial_solutions
    pop,public,private=build_initial_solutions(2*D,VOTERS,.5,seed)
    assert len(np.unique(pop,axis=0))==VOTERS
    np.random.seed(seed+1000)
    nk=NKLandscape(2*D,1)
    nk.set_dependency_matrix(nk.build_split_dependency_matrix(
        nk.N,1,public,private,alpha))
    fields,J=project(nk,pop,public)
    start=2*pop[0,public]-1
    rng=np.random.RandomState(seed+2000)
    labels=np.arange(D)
    pairs=[]
    for _ in range(99):
        rng.shuffle(labels)
        pairs.append(labels[:2].copy())
    return start,pairs,fields,J


def run(path,runs):
    from learning_nk import vote
    sys.path.insert(0,str(path.resolve()))
    results=[]
    for alpha in (0.,.25,.5,.75,1.):
        data=[]
        for r in range(runs):
            start,pairs,fields,J=draw(10000*r,alpha)
            h=fields.mean(axis=0)
            best=value(np.array(optimize(h,coefficients(J))),h,J)
            final,missed,exact,_=procedure(start,pairs,h,J,verify=True)
            triggered,mm,ee,probe=procedure(start,pairs,h,J,verify=True,wait=True)
            other=start.copy()
            for ij in pairs[:35]:
                other[ij]*=-1
            outcomes=[vote(start,fields,J,pairs,False),
                      vote(start,fields,J,pairs,True),
                      vote(other,fields,J,pairs[35:],False),final,triggered]
            losses=[best-value(y,h,J) for y in outcomes]
            assert min(losses)>-1e-8
            data.append([max(a,0.) for a in losses]+[missed,exact,mm,ee,probe])
        z=np.array(data)
        for k,method in enumerate(['Score','Borda','Flip then Score','Memory','Wait for evidence']):
            advantage=z[:,0]-z[:,k]
            row=dict(alpha=alpha,runs=runs,voters=VOTERS,issues=D,votes=99,
                rule=method,mean_loss=z[:,k].mean(),
                loss_se=z[:,k].std(ddof=1)/np.sqrt(runs),
                missed_fraction=(z[:,k]>1e-8).mean(),
                advantage_over_score=advantage.mean(),
                paired_se=advantage.std(ddof=1)/np.sqrt(runs),
                better_than_score=(advantage>1e-8).mean(),
                worse_than_score=(advantage< -1e-8).mean(),
                missing_edges_at_62=z[:,2*k-1].mean() if k>=3 else '',
                all_coefficients_at_62=z[:,2*k].mean() if k>=3 else '',
                exploration_rate=z[:,9].mean() if k==4 else '',
                advantage_over_flip=(z[:,2]-z[:,k]).mean(),
                paired_se_vs_flip=(z[:,2]-z[:,k]).std(ddof=1)/np.sqrt(runs))
            results.append(row)
        print(alpha,'mean losses',np.round(z.mean(axis=0),5),
              'memory vs Score',round(results[-2]['advantage_over_score'],4),
              round(results[-2]['paired_se'],4),flush=True)
    output=Path(__file__).resolve().parents[1]/'results'/'prefix-nk.csv'
    with output.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=results[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    parser.add_argument('--runs',type=int,default=1000)
    args=parser.parse_args()
    assert args.runs>=2
    run(args.uroc,args.runs)
