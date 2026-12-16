"""Reconstruct missing forecast types from a scalar report at each voter.

Only the decoder's input y is available to the rule. Remaining arrays are
used to generate data and verify the outputs. A resource limit on search
falls back to the mean over distinct observations.
"""
import argparse
import csv
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import qr


def relations(y):
    """Constraints u_i+u_j = u_k+u_l at equal sums of reports."""
    i, j = np.triu_indices(len(y))
    s = y[i]+y[j]
    p = s.argsort()
    paired = s[p[:-1]] == s[p[1:]]
    a, b = p[:-1][paired], p[1:][paired]
    A = np.zeros((len(a),len(y)))
    rows = np.arange(len(a))
    for v in (i, j):
        A[rows,v[a]] += 1
        A[rows,v[b]] -= 1
    return A


@lru_cache(None)
def unit_signs(q):
    """One from each antipodal pair in dimension q. First sign fixed."""
    code = np.arange(2**(q-1),dtype=np.int32)
    bits = 1-2*((code[:,None] >> np.arange(q-1)) & 1)
    return np.column_stack([np.ones(len(code)),bits])


def sign_rows(M,q):
    """Enumerate C such that C M.T is signed, with C[:,0]=1."""
    cand=unit_signs(q)
    # Test a few rows at a time. A failed check discards the candidate.
    order=np.argsort(-np.sum(abs(M)>1.e-8,axis=1))
    for step in range(0,len(order),5):
        val = cand@M[order[step:step+5]].T
        cand=cand[np.max(np.abs(np.abs(val)-1.),axis=1)<1.e-6]
    return cand


def decode(y, cap=16):
    """Return distinct reports including inferred completions and search size.

    The numerical linear algebra is for simulation. The mathematical
    decoder uses real subspaces defined by integer matrices.
    """
    y=np.unique(y)
    R=relations(y)
    # Construct interpolation from free rows of L' = null(R).
    if len(R):
        _,U,order=qr(R,mode="economic",pivoting=True)
        rank=np.sum(abs(np.diag(U))>1.e-7)
    else:
        rank,order=0,np.arange(len(y))
    q=len(y)-rank
    if q>cap:
        return y,q
    M=np.zeros((len(y),q))
    M[order[rank:]]=np.eye(q)
    if rank:
        M[order[:rank]]=np.linalg.solve(U[:rank,:rank],-U[:rank,rank:])
    # The first free row is set to +1 to eliminate the global sign.
    F = np.rint(M@sign_rows(M,q).T)
    assert np.max(abs(R@F),initial=0.)<1.e-7
    # The signs need only span a subspace of L'. Take the constant
    # first, and extend it to a basis of span(F).
    _,U,idx=qr(F-F.mean(axis=0),mode="economic",pivoting=True)
    h=int(np.sum(abs(np.diag(U))>1.e-7))
    X=np.column_stack([np.ones(len(y)), F[:,idx[:h]]])
    transformation=np.linalg.lstsq(X,F,rcond=None)[0].T
    assert np.max(abs(X@transformation.T-F))<1.e-6
    targets=sign_rows(transformation,h+1)
    # Every target on the signs represents one possible evaluation.
    c=np.linalg.lstsq(X,y.astype(float),rcond=None)[0]
    assert np.max(abs(X@c-y))<1.e-9*max(1.,np.max(abs(y)))
    # Inputs are integers. Numerical tolerances apply only to simulation.
    completed=np.unique(np.rint(targets@c).astype(np.int64))
    assert np.all(np.isin(y,completed))
    return completed,q


def design(p,groups):
    masks={0}
    for i in range(p):
        masks.add(1<<i)
    for group in groups:
        masks |= {sum(b<<i for b,i in zip(bits,group))
                  for bits in product((0,1),repeat=len(group))}
    masks=sorted(masks)
    return np.array([[(-1)**((mask&j).bit_count()) for mask in masks]
                     for j in range(2**p)],dtype=np.int64)


def trial(rng,X,n):
    # Uniform grid coefficients yield exact sums in signed 64-bit integers.
    # The common margin is integrated out. Translating all y commutes
    # with each estimator, so it need not be sampled.
    scale=2**38
    c=rng.integers(-scale,scale+1,size=X.shape[1])
    c[0]=0
    truth=X@c
    assert len(np.unique(truth))==len(truth)
    obs=truth[rng.integers(0,len(X),n)]
    original=np.unique(obs)
    out,q=decode(obs)
    # Verify every extrapolated type against the unobserved full table.
    assert np.all(np.isin(out,truth))
    factor=(X.shape[1]-1)*scale
    losses=np.square(np.array([obs.mean(),original.mean(),out.mean()])/factor)/8
    return [len(original)==len(truth),len(out)==len(truth),
            len(original)/len(truth),len(out)/len(truth),q>16,
            *losses,losses[1]-losses[2]]


def run(reps):
    rng=np.random.default_rng(17359)
    designs={"linear-8":design(8,[]),"linear-10":design(10,[]),
             "four-pairs":design(8,[(i,i+1) for i in range(0,8,2)]),
             "path":design(6,[(i,i+1) for i in range(5)]),
             "triple":design(7,[(0,1,2)])}
    results=[]
    for name,X in designs.items():
        for n in (24,48,96):
            a=np.array([trial(rng,X,n) for _ in range(reps)])
            labels=("observed_all","completed_all","observed_share",
                    "completed_share","fallback","score","distinct","completed","gain")
            row=dict(design=name,types=len(X),terms=X.shape[1],voters=n,trials=reps)
            row.update(dict(zip(labels,a.mean(axis=0))))
            row["gain_se"]=a[:,-1].std(ddof=1)/np.sqrt(reps)
            results.append(row)
            print(name,n,np.round(a.mean(axis=0)[:5],3),flush=True)
    return results


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trials",type=int,default=400)
    ap.add_argument("--output",type=Path,default=Path(__file__).resolve().parents[1]/"results"/"completion.csv")
    args=ap.parse_args()
    results=run(args.trials)
    with args.output.open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=results[0],lineterminator="\n")
        out.writeheader()
        out.writerows(results)
