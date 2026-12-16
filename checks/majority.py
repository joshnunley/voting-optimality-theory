"""Check binary minimax elections by polynomial optimization and independent LPs."""
import csv
from itertools import product
from math import comb, exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from scipy.optimize import linprog, brentq
from scipy.special import ndtr
from scipy.stats import binom


def optimize(n,r):
    """Inspect every piece, stationary value and endpoint in the exact formula."""
    m = n/2
    best = (0., 0, .5)
    if r == 1:
        return best
    for a in range(int(m)+1):
        j = n-a
        lo = (m-a)/j
        q = Polynomial([0., 1.])
        terms = []
        cuts = [lo,1.]
        for k in range(a,int(m)+1):
            prob = comb(j,k-a) * q**(k-a) * (1-q)**(n-k)
            gap = (1-r)*(a+j*q-m)+r*(k-m)
            cut = -gap.coef[0]/gap.coef[1]
            if lo < cut < 1:
                cuts.append(cut)
            terms.append((cut,prob*gap*((1 if k==m else 2)/n)))
        cuts.sort()
        for x,y in zip(cuts,cuts[1:]):
            f = sum((t for c,t in terms if c < (x+y)/2),Polynomial([0.]))
            pts=[x,y]
            pts.extend(t.real for t in f.deriv().roots() if abs(t.imag)<1.e-7 and x<t.real<y)
            for z in pts:
                # Evaluate directly to avoid cancellation in power coefficients.
                score=sum((1 if k==m else 2)/n*comb(j,k-a)*z**(k-a)*(1-z)**(n-k)
                          *max(0,(1-r)*(a+j*z-m)+r*(k-m))
                          for k in range(a,int(m)+1))
                if score > best[0]+1.e-12:
                    best=(score,a,z)
    return best


def check_named(n,r,a,q,target):
    """Independent LP with all 2^n choice probabilities, no assumed symmetry.

    Include every labeled joint law with probabilities in {0,1/4,1/2,3/4,1}
    and correlations at the floor or 1. Add every labeled version of the two
    optimizing lists. Conditional expected welfare uses voter-specific rates.
    """
    types=[(p,rr) for p in [0.,.25,.5,.75,1.] for rr in ([r,1.] if p not in [0,1] else [r])]
    ballots=np.array(list(product([0.,1.],repeat=n)))
    voters=np.array(list(product(types,repeat=n)))
    pairs=np.array([[[(1. if b else q,r) for b in bits] for bits in ballots if sum(bits)==a]])[0]
    reflected=pairs.copy()
    reflected[:,:,0]=1-reflected[:,:,0]
    voters=np.concatenate([voters,pairs,reflected])
    ps,rs=voters[:,None,:,0],voters[:,None,:,1]
    prob=np.prod(np.where(ballots,ps,1-ps),axis=2)
    assert np.max(abs(1-prob.sum(axis=1))) < 1e-12
    # Build the benchmark via both expected correct fractions at every profile.
    true_one=(ps+rs*(ballots-ps)).mean(axis=2)
    benchmark=(prob*np.maximum(true_one,1-true_one)).sum(axis=1)
    base=(prob*(1-true_one)).sum(axis=1)
    diff=prob*(2*true_one-1)
    majority=(1+np.sign(ballots.sum(axis=1)-n/2))/2
    actual=(benchmark-base-diff@majority).max()
    opt=linprog(np.r_[np.zeros(len(ballots)),1.],
                np.column_stack((-diff,-np.ones(len(voters)))),base-benchmark,
                bounds=(0,1),method="highs")
    assert opt.success
    assert abs(actual-target)<1.e-9 and abs(opt.fun-target)<1.e-8,(n,r,a,q,target,actual,opt.fun)
    return len(voters),max(0,opt.fun)


def check_scores(n):
    """Minimize regret directly on ternary reports, including nonbinary laws."""
    target, a, q = optimize(n, 0)
    # All ternary laws in quarters, rate 0 or 1, plus the extremal binary laws.
    laws = {(i/4, j/4, (4-i-j)/4) for i in range(5) for j in range(5-i)}
    laws.update([(1-q, 0., q), (q, 0., 1-q)])
    types = [(law, rate) for law in sorted(laws) for rate in (0., 1.)
             if not rate or max(law) < 1.]
    assignments = np.array(list(product(range(len(types)), repeat=n)))
    profiles = np.array(list(product(range(3), repeat=n)))
    probability = np.ones((len(assignments), len(profiles)))
    advantage = np.zeros_like(probability)
    for i in range(n):
        law = np.array([x for x, _ in types])[assignments[:, i]]
        rate = np.array([r for _, r in types])[assignments[:, i], None]
        probability *= law[:, profiles[:, i]]
        advantage += (rate * (profiles[:, i]-1)
                      + (1-rate) * (law[:, 2:3] - law[:, 0:1])) / n
    difference = probability * advantage
    oracle = np.maximum(0., difference).sum(axis=1)
    # Zeros become fair votes. Other observations are already endpoints.
    certain = (profiles == 2).sum(axis=1)
    coins = (profiles == 1).sum(axis=1)
    policy = binom.sf(n//2-certain, coins, .5)
    if n % 2 == 0:
        policy += .5*binom.pmf(n//2-certain, coins, .5)
    worst = np.max(oracle - difference @ policy)
    lp = linprog(np.r_[np.zeros(len(profiles)), 1.],
                 np.column_stack((-difference, -np.ones(len(assignments)))),
                 -oracle, bounds=(0, 1), method="highs")
    assert lp.success and abs(lp.fun-target) < 1.e-8
    assert abs(worst-target) < 1.e-8
    print('Intensity ballots', n, 'voters,', len(assignments), 'lists, regret', worst)


def density(z):
    return exp(-z*z/2)/sqrt(2*pi)


def continuous(r):
    def solve(z):
        return (ndtr(-z)-(0 if r==0 else ndtr(-z/r)))-(1-r)*z*density(z)
    z=brentq(solve,.0001,4.)
    val=z*(ndtr(-z)-(0 if r==0 else ndtr(-z/r)))-r*(density(z)-(0 if r==0 else density(z/r)))
    return z,val


def lattice(lam,even):
    ans = 0.
    w,s = 0.,0.
    for j in range(100):
        d = j if even else j+.5
        wt = .5 if d==0 else 1.
        w += wt
        s += 2*d*wt/lam
        z = (s/w+sqrt((s/w)**2+4))/2
        z = max(2*d/lam,min(2*(d+1)/lam,z))
        ans = max(ans,2*density(z)*(w*z-s))
    return max(ans,exp(-1) if even else 0.)


def direct_sum(n,r,z):
    p=.5+z/(2*sqrt(n))
    k=np.arange(n//2+1)
    gap=np.maximum(0,(1-r)*z*sqrt(n)/2+r*(k-n/2))
    return (binom.pmf(k,n,p)*np.where(k==n/2,1,2)*gap/n).sum()


def run():
    for n in (1, 2, 3):
        check_scores(n)
    output=Path(__file__).resolve().parents[1]/"results"
    total=0
    with (output/'majority.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['voters','floor','regret','certain_ones','other_probability',
                    'lp_lists','lp_value'])
        for n in range(1,13):
            for r in [0,.1,.25,.5,.75,.9,.95,1.]:
                val,a,q=optimize(n,r)
                if val>1.e-9:
                    assert a+(n-a)*q-n/2 >= 1-q-1e-6
                    pmf=binom.pmf(np.arange(n+1)-a,n-a,q)
                    assert all(pmf[k]>pmf[n-k] for k in range(n//2+1,n+1))
                if n%2 and r>=n/(n+1):
                    assert val < 1.e-10
                if n%2==0 and r>=n/(n+2):
                    m=n//2
                    assert abs(val-(1-r)/n*(m/(m+1))**(m+1))<1.e-10
                size,lp=check_named(n,r,a,q,val) if n<=5 else ('','')
                if size:
                    total+=size
                w.writerow([n,r,val,a if val else '',q if val else '',size,lp])
    print('Verified 96 formula cases and 40 unrestricted finite LPs covering', total,'lists')
    with (output/'majority-limits.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['comparison','parameter','z','prediction','n','homogeneous_scaled'])
        for r in [0,.1,.25,.5,.75,.9]:
            z,v=continuous(r)
            for n in (100,101,10000,10001,100000,100001):
                val=sqrt(n)*direct_sum(n,r,z)
                if n>=100000:
                    assert abs(val-v)<.001
                w.writerow(['fixed',r,z,v,n,val])
            print('Fixed',r,z,v)
        for lam in [.25,.5,.75,1.,1.25,1.5,2.,3.]:
            w.writerow(['even',lam,'',lattice(lam,True),'',''])
            w.writerow(['odd',lam,'',lattice(lam,False),'',''])
            print('Tie scale',lam,lattice(lam,True),lattice(lam,False))


if __name__=='__main__':
    run()
