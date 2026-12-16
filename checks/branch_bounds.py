"""Finite lower games and interval-robust LPs for the two-branch three-block problem."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def bound(m, left, right, n):
    """If right=None, necessary point constraints on a mesh at fixed D=left.
    Otherwise use a single policy for every D between left and right with
    fresh randomization. Check endpoints using worst signs of each coefficient.
    """
    upper = right is not None
    if not upper:
        right = left
    alpha = 1-1/m if m else 1.0
    xs = np.linspace(left,1,n+1)
    lo = xs[:-1] if upper else xs
    hi = xs[1:] if upper else xs
    # variables p0,p1,R, then blocks of r_i(x) and L_i(x)
    records = np.arange(3,3+4*len(lo)).reshape(2,2,-1)
    r,L = records
    count = int(records.max())+1
    ii,jj,v = [],[],[]
    rows = 0

    def add(*terms):
        nonlocal rows
        for col, value in terms:
            ii.append(rows)
            jj.append(col)
            v.append(value)
        rows += 1

    for i,d in enumerate([0., right]):
        j=1-i
        for k,(a,b) in enumerate(zip(lo,hi)):
            add((r[i,k],1),(i,-1))
            # Risk for baseline and for a single unobserved peak.
            add((i,b),(r[i,k],d-b),(L[i,k],-1))
            add((j,1-a),(L[j,k],1),(r[i,k],alpha*(1-a+d)),(2,-1))
            if k:
                add((L[i,k-1],1),(L[i,k],-1))
                if upper:
                    add((r[i,k-1],1),(r[i,k],-1))
    add((L[0,-1],1),(L[1,-1],1),(2,-1))
    A=coo_matrix((v,(ii,jj)),shape=(rows,count)).tocsr()
    c=np.zeros(count)
    c[2]=1
    unit=np.zeros((1,count))
    unit[0,:2]=1
    res=linprog(c,A,np.zeros(rows),unit,[1],method="highs",
                options={'primal_feasibility_tolerance':1.e-9,
                         'dual_feasibility_tolerance':1.e-9})
    assert res.success, res.message
    assert (A @ res.x).max()<1.e-8
    assert abs(res.eqlin.marginals[0]-res.fun)<1.e-8
    if upper and not m:
        # Exact endpoint verification of one interval for every alpha<=1.
        # This uses integer weights, after solving in floating point.
        from fractions import Fraction
        prob_scale = 10**8
        weights = np.rint(res.x*prob_scale).astype(np.int64)
        weights[1] = prob_scale - weights[0]
        assert 0 <= weights[0] <= prob_scale
        choices = [np.maximum.accumulate(weights[idx].clip(0,weights[i]))
                   for i,idx in enumerate(r)]
        start,stop = [Fraction(float(t)).limit_denominator(1000) for t in (left,right)]
        assert 0 <= start < stop <= Fraction(1,2)
        assert start.denominator <= 100 and stop.denominator <= 100
        assert stop-start == Fraction(1,100) and (start*100).denominator == 1
        limits=[Fraction(0),Fraction(0)]
        target = Fraction(51,100)*prob_scale
        for k in range(n):
            a = start + (1-start)*k/n
            b = start + (1-start)*(k+1)/n
            for i,gap in enumerate([0,stop]):
                c_i = int(choices[i][k])
                assert 0 <= c_i <= weights[i]
                limits[i] = max(limits[i],int(weights[i])*b - c_i*(b-gap))
            for i,gap in enumerate([0,stop]):
                assert int(weights[1-i])*(1-a)+limits[1-i]+int(choices[i][k])*(1-a+gap) <= target
        assert sum(limits) <= target
    return res.fun


def sweep(m, intervals, steps):
    d = np.linspace(0,.5,intervals+1)
    out = []
    if not m:
        assert intervals==50 and np.max(np.abs(100*d-np.arange(51))) < 1.e-9
    for lo,hi in zip(d,d[1:]):
        lower=bound(m,lo,None,steps)
        upper=bound(m,lo,hi,steps)
        assert lower <= upper+1.e-8
        out.append((m,lo,hi,steps,lower,upper))
    print(m, intervals, steps, max(r[-2] for r in out), max(r[-1] for r in out),
          flush=True)
    return out


if __name__=='__main__':
    rows = []
    for m in (2,3,10,1000):
        rows.extend(sweep(m,50,256))
    # m=0 in the CSV denotes alpha=1, the all-miss upper bound.
    rows.extend(sweep(0,50,256))
    print("Integer check passed for R=51/100 across all intervals.")
    with (Path(__file__).resolve().parents[1]/"results/branch-bounds.csv").open("w",newline="") as f:
        w=csv.writer(f, lineterminator="\n")
        w.writerow(["rows","D_left","D_right","steps","lower_left","upper_interval"])
        w.writerows(rows)
