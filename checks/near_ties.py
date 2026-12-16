"""Evaluate the top-tie constants and finite-sample regret on split NK tables.

Condition on all but one raw table entry for each pair of packages. Both
winner tests then reduce to intervals and integrating the regret is exact.
The same computation obtains the density-weighted contrast at a boundary.
"""
from pathlib import Path
from itertools import combinations
import argparse
import csv
import sys

import numpy as np

N, P = 50, 25
SIZES = (10, 50, 100, 500)
PAIRS = np.asarray(list(combinations(range(4),2)))


def walsh(order):
    a = np.arange(2**order)
    basis = ((a[:,None] >> np.arange(order)) & 1)
    return 1-2*((basis@basis.T)%2)


WALSH = [walsh(i) for i in range(6)]


def contract(nk, state, public):
    # Each column in Z is one distinct nonconstant trait product.
    # Return the coefficient array for each of the four packages, and
    # the derivative of every coefficient wrt a selected uniform entry.
    public_mask = np.zeros(N,bool)
    public_mask[public]=True
    agenda=public[:2]
    bits=np.copy(np.broadcast_to(state[0],(4,N)))
    bits[:,~public_mask]=0
    bits[:,agenda]=[[0,0],[0,1],[1,0],[1,1]]
    z=1-2*state
    flip_set=np.isin(nk.dep_indices,agenda)
    local=np.flatnonzero(flip_set.any(axis=1))
    info=[]
    labels={():0}
    # Each table is averaged over all its private inputs once. Products
    # are indexed in the little-endian order of the local Walsh basis.
    for j in local:
        ids=nk.dep_indices[j]
        active=~public_mask[ids]
        traits=ids[active]
        b=len(traits)
        flat=bits[:,ids]@nk.bit_weights
        plus=(((np.arange(2**b)[:,None] >> np.arange(b)) & 1)
              @nk.bit_weights[active])
        addresses=flat[:,None]+plus
        basis=WALSH[b]
        terms=nk.fitness_mapping[j,addresses]@basis/len(basis)
        cols=[]
        for m in range(2**b):
            key=tuple(sorted(traits[k] for k in range(b) if (m>>k)&1))
            cols.append(labels.setdefault(key,len(labels)))
        # A distinct local score vector identifies its local trait code
        # almost surely, so these means can be grouped by the code.
        labels_in_table=state[:,traits]@(1<<np.arange(b))
        idx=np.unique(labels_in_table,return_index=True)[1]
        local_avg=np.stack([nk.fitness_mapping[j,addresses[:,labels_in_table[idx[idx<n]]]].mean(axis=1)
                            for n in SIZES],axis=1)
        local_slope=np.asarray([np.mean(labels_in_table[idx[idx<n]]==0) for n in SIZES])
        local_seen=np.asarray([(idx<n).sum()==2**b for n in SIZES])
        info.append((b,j,flat,terms,cols,local_avg,local_slope,local_seen))
    orders=np.asarray(list(map(len,labels)))
    G=np.zeros((4,len(labels)))
    deriv=np.zeros((6,4,len(labels)))
    entry=np.zeros(6)
    used=np.zeros(6,bool)
    Hloc=np.zeros((4,len(SIZES)))
    Dloc=np.zeros((6,4,len(SIZES)))
    all_local=np.ones(len(SIZES),bool)
    for b,j,flat,terms,cols,avg,slope,seen in sorted(info,key=lambda x:x[0]):
        Hloc+=avg
        all_local &= seen
        G[:,cols]+=terms
        for index,(x,y) in enumerate(PAIRS):
            if not used[index] and flat[x]!=flat[y]:
                # The selected entry has all its private signs positive.
                deriv[index][:,cols]=(flat==flat[x])[:,None]/(2**b)
                entry[index]=nk.fitness_mapping[j,flat[x]]
                Dloc[index]=(flat==flat[x])[:,None]*slope[None,:]
                used[index]=True
    assert all(used)
    Z=np.ones((len(SIZES),len(labels)))
    for key,col in labels.items():
        if key:
            s=z[:,key].prod(axis=1).cumsum()
            Z[:,col]=s[np.asarray(SIZES)-1]/SIZES
    # All distinct local contrast tables have distinct assignments to
    # the relevant traits almost surely. The codes speed up grouping only.
    relevant=sorted({i for key in labels for i in key})
    type_id=state[:,relevant]@(1<<np.arange(len(relevant)))
    types=np.unique(type_id,return_index=True)[1]
    dedup=np.ones_like(Z)
    coverage=[]
    values=np.ones((len(state),len(labels)))
    for key,col in labels.items():
        if key:
            values[:,col]=z[:,key].prod(axis=1)
    for i,n in enumerate(SIZES):
        seen=types[types<n]
        coverage.append(len(seen)==(1<<len(relevant)))
        dedup[i]=values[seen].mean(axis=0)
    return G,Z,deriv,entry,orders,dedup,coverage,Hloc,Dloc,all_local


def top_tie(G,deriv,entry,orders,k):
    a,b=PAIRS.T
    j=np.arange(len(a))
    slope=deriv[j,a,0]-deriv[j,b,0]
    assert np.all(slope>=2.**(-k))
    offset=-(G[a,0]-G[b,0])/slope
    root=entry+offset
    tie=G[None,:,:]+deriv*offset[:,None,None]
    # Compare with the two outside alternatives, avoiding tie roundoff.
    allowed=np.abs(root)<1
    for i,(x,y) in enumerate(PAIRS):
        for r in range(4):
            if r!=x and r!=y and tie[i,r,0]>tie[i,x,0]:
                allowed[i]=False
    squares=(tie[j,a]-tie[j,b])**2
    values=np.sum((allowed/(2*slope))[:,None]*squares,axis=0)
    return np.bincount(orders,values,minlength=k+1)[1:]


def intervals(u,v):
    # u,v shape [pairs, cases, packages]. Return all winners' intervals
    # for the affine table u+v*t on -1<=t<=1 in each pair-specific slice.
    delta=u[:,:,:,None]-u[:,:,None,:]
    slope=v[:,:,:,None]-v[:,:,None,:]
    # At slope zero this comparison either holds throughout or nowhere.
    cut=np.divide(-delta,slope,out=np.zeros_like(delta),where=slope!=0)
    lo=np.where(slope>0,cut,np.where((slope==0)&(delta<0),2.,-1.)).max(axis=3)
    hi=np.where(slope<0,cut,1.).min(axis=3)
    return np.maximum(-1,lo),np.minimum(1,hi)


def regret(G,deriv,entry,P0,Q0):
    def affine(weights):
        slope=deriv@weights.T
        slope=slope.transpose(0,2,1)
        return (weights@G.T)[None,:,:]-slope*entry[:,None,None],slope
    truth,dt=affine(Q0)
    plan,dp=affine(P0)
    lt,ht=intervals(truth,dt)
    lp,hp=intervals(plan,dp)
    out=0.
    for a,b in [PAIRS.T,PAIRS.T[::-1]]:
        j=np.arange(len(a))
        # True winner a, chosen winner b. Their tie set has measure zero.
        lo=np.maximum(lt[j,:,a],lp[j,:,b])
        hi=np.minimum(ht[j,:,a],hp[j,:,b])
        gain=truth[j,:,a]-truth[j,:,b]+(dt[j,:,a]-dt[j,:,b])*(hi+lo)/2
        assert np.all(gain[hi>lo]>=-2e-9)
        out=out+(np.maximum(hi-lo,0)*np.maximum(gain,0)).sum(axis=0)/2
    return out


def trial(k,alpha,r,verify):
    from run_experiment import NKLandscape,build_initial_solutions
    seed=r*10000
    state,public,private=build_initial_solutions(N,max(SIZES),.5,seed)
    np.random.seed(seed+1000)
    nk=NKLandscape(N,k)
    nk.set_dependency_matrix(nk.build_split_dependency_matrix(
        N,k,public,private,alpha))
    G,Z,deriv,entry,orders,dedup,coverage,Hloc,Dloc,all_local=contract(nk,state,public)
    L=top_tie(G,deriv,entry,orders,k)
    W=[]
    for population in ('common','mixed'):
        rate=.5**orders if population=='common' else np.where(orders,.5,1.)
        W.append(rate*Z)
    Q0=np.vstack(W)
    P0=np.tile(Z,(2,1))
    if verify:
        x=[]
        for choice in ((0,0),(0,1),(1,0),(1,1)):
            t=state.copy()
            t[:,public[:2]]=choice
            x.append(nk.calculate_fitness_batch(t).cumsum()[np.asarray(SIZES)-1]/SIZES)
        truth=np.array(x).T
        est=Z@G.T
        assert np.max(abs(truth-truth[:,:1]-est+est[:,:1]))<1e-8
        # Check the distinct-ballot grouping directly using the reported
        # package differences, with no trait information, on these trials.
        scores=[]
        for choice in ((0,0),(0,1),(1,0),(1,1)):
            t=state.copy()
            t[:,public[:2]]=choice
            scores.append(nk.calculate_fitness_batch(t))
        diff=np.asarray(scores).T
        diff-=diff[:,:1].copy()
        for index,n in enumerate(SIZES):
            observed=np.unique(diff[:n].round(9),axis=0).mean(axis=0)
            est=G@dedup[index]
            assert np.max(abs(est-est[0]-observed))<1e-8
        assert max(abs(regret(G,deriv,entry,Q0,Q0)))<1e-9
    actual=regret(G,deriv,entry,P0,Q0)
    shrink=regret(G,deriv,entry,P0*np.where(orders,.5,1.),Q0)
    if k==1:
        assert max(shrink)<1e-10
    assert max(shrink[len(SIZES):])<1e-10
    # For a fixed scalar correction on all nonconstant terms, the common
    # and mixed accuracy lists have the same means but different high moments.
    levels=np.arange(1,k+1)
    constants=np.array([np.dot((1-.5**levels)**2,L),.25*L.sum()])/2
    approx=np.repeat(constants,len(SIZES))
    truth=np.vstack([Z*(orders==0),Z])
    half=.5*(P0+np.tile(dedup,(2,1)))
    baseline=regret(G,deriv,entry,P0,truth)
    practical=regret(G,deriv,entry,half,truth)
    known=regret(G,deriv,entry,P0*np.where(orders,.5,1.),truth)
    assert max(abs(baseline[len(SIZES):]))<1e-9
    # Extra columns encode each population-size-specific baseline. Each
    # baseline is itself affine in the table entry being integrated out.
    ident=np.tile(np.eye(len(SIZES)),(2,1))
    local=regret(np.column_stack([G,Hloc]),np.concatenate([deriv,Dloc],axis=2),
                 entry,np.column_stack([P0,ident])*.5,
                 np.column_stack([truth,np.zeros_like(ident)]))
    complete=np.tile(all_local,2)
    assert np.max(abs((local-known)[complete]),initial=0.)<1e-8
    extra=np.r_[np.tile(coverage,2),np.tile(SIZES,2)*baseline,
                np.tile(SIZES,2)*practical,np.tile(SIZES,2)*known,complete,np.tile(SIZES,2)*local]
    return np.concatenate([L,approx,np.tile(SIZES,2)*actual,np.tile(SIZES,2)*shrink,extra])


def run(path,runs):
    sys.path.insert(0,str(path.resolve()))
    rows=[]
    endpoints=[]
    for k,alpha in [(1,.5),(2,.5),(3,.5),(3,.75),(4,.5)]:
        data=np.array([trial(k,alpha,i,i<3) for i in range(runs)])
        L=data[:,:k].mean(axis=0)
        expected,observed,shrink,cover,raw,adj,known,local_cover,local=np.split(data[:,k:],9,axis=1)
        def se(y):
            return y.std(ddof=1)/np.sqrt(runs)
        for i,n in enumerate(SIZES*2):
            e=expected[:,i]
            o=observed[:,i]
            s=shrink[:,i]
            endpoints.append(dict(K=k,alpha=alpha,landscapes=runs,voters=n,
                accuracy=0 if i<len(SIZES) else 1,full_coverage=cover[:,i].mean(),
                prediction=L.sum()/8,n_raw=raw[:,i].mean(),n_adjusted=adj[:,i].mean(),
                n_known_center=known[:,i].mean(),adjusted_se=se(adj[:,i]),
                improvement_se=se(raw[:,i]-adj[:,i]),
                local_coverage=local_cover[:,i].mean(),n_local=local[:,i].mean(),
                local_se=se(local[:,i])))
            rows.append(dict(K=k,alpha=alpha,landscapes=runs,voters=n,
                rates='common' if i<len(SIZES) else 'mixed',
                constant=e.mean(),constant_se=se(e),
                n_regret=o.mean(),n_regret_se=se(o),difference=(o-e).mean(),
                paired_se=se(o-e),n_shrunk_regret=s.mean(),n_shrunk_se=se(s),
                **{f'order_{t+1}':L[t] if t<k else 0. for t in range(4)}))
        print(k,alpha,'tie coefficients',np.round(L,4),'prediction',
              np.round(expected.mean(axis=0)[::len(SIZES)],5),
              'observed',np.round(observed.mean(axis=0),5),flush=True)
    dest=Path(__file__).resolve().parents[1]/'results'/'near-endpoints.csv'
    with dest.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=endpoints[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(endpoints)
    dest=Path(__file__).resolve().parents[1]/'results'/'near-ties.csv'
    with dest.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    parser.add_argument('--runs',type=int,default=2500)
    args=parser.parse_args()
    assert args.runs>=2
    run(args.uroc,args.runs)
