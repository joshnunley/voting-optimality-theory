"""Check the sharp hierarchy of moments in the confidence-flag model.

Finite values use full count probabilities. The limiting constants come
from integrating a two-component Hermite polynomial in a single normal.
"""
import csv
from math import comb, exp, factorial, fsum, hypot, pi, sqrt
from pathlib import Path

from flags import counts, payoff


def population(k, parity):
    return [j/k for j in range(parity,k+1,2) for _ in range(comb(k,j))]


def distance(k,n,lam):
    assert n%(1<<(k-1))==0
    a,b=[population(k,j)*(n//(1<<(k-1))) for j in (0,1)]
    for j in range(k):
        assert abs(fsum(r**j for r in a)-fsum(r**j for r in b))<1.e-10
    mass=n/2
    p,g=counts(a,lam)
    r,d=counts(b,lam)
    value=0.
    for h in range(n+1):
        l=n-h
        c=abs(g[h]-d[h])/h if h else 0.
        v=abs(mass*(p[h]-r[h])-(g[h]-d[h]))/l if l else 0.
        if max(c,v)<1.e-25:
            continue
        # Symmetry of both sign sums absorbs the two signs separately.
        # This computes the absolute signed first moment at each count.
        value+=payoff(h,l,c,v,c,v)/n
    return value


def hermite(k,x):
    a,b=1.,x
    for j in range(k):
        a,b=b,x*b-(j+1)*a
    return a


def limiting(k,lam):
    m,q=.5,(k+1)/(4*k)
    sd=sqrt(1-(lam*m)**2)
    flag=lam/sqrt(1-lam**2*q)
    weight=lam*(q-m*m)/sd
    def integrand(x):
        u=(-flag)**(k-2)*lam/sd*hermite(k-2,x)
        v=(-1)**(k+1)*flag**k/k*hermite(k,x)
        return hypot(m*v,u+weight*v)*exp(-x*x/2)
    # E|a G + b G'| conditional on a third independent normal.
    steps=16000
    h=10./steps
    integral=h/3*fsum(integrand(i*h)*(1 if i in (0,steps) else (4 if i%2 else 2))
                      for i in range(steps+1))
    delta=factorial(k)/(k**k*2**(k-1))
    return delta*2/pi*integral


if __name__=="__main__":
    rows=[]
    for j in (3,4,5,6):
        target=limiting(j,.8)
        for n in (32,64,128,256,512):
            d=distance(j,n,.8)
            scaled=d*n**((j-1)/2)
            print(j,n,"%.8g %.8g %.6f"%(scaled,target,scaled/target))
            rows.append(dict(first_difference=j,n=n,strength=.8,
                             maximum_difference=d,scaled=scaled,limit=target))
        assert abs(scaled/target-1)<.025
    with (Path(__file__).resolve().parents[1]/"results"/"flag-moments.csv").open(
            "w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
