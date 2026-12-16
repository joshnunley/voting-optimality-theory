"""Exact tests and finite count summation for a confidence ballot."""
from bisect import bisect_left, bisect_right
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import atan, comb, cos, fsum, sin, sqrt
from pathlib import Path


def counts(rates, strength):
    """Return P(H=h) and E[sum of high rates 1{H=h}]."""
    p, g = [1], [0]
    for r in rates:
        b = (1+strength*r)/2
        new_p = [0]*(len(p)+1)
        new_g = [0]*(len(p)+1)
        for h,(w,u) in enumerate(zip(p,g)):
            new_p[h] += w*(1-b)
            new_p[h+1] += w*b
            new_g[h] += u*(1-b)
            new_g[h+1] += (u+r*w)*b
        p,g = new_p,new_g
    return p,g


def test_conditioning():
    # Enumerate independently over every choice of high flags by type.
    for n in range(1,7):
        r = [Q(i+1,n+1) for i in range(n)]
        strength=Q(4,5)
        ps,hs=counts(r,strength)
        exp_p=[0]*(n+1)
        exp_r=[0]*(n+1)
        for tags in product((-1,1),repeat=n):
            p=Q(1)
            for t,u in zip(tags,r):
                p *= (1+t*strength*u)/2
            h=tags.count(1)
            exp_p[h]+=p
            exp_r[h]+=p*sum(u for t,u in zip(tags,r) if t==1)
        assert exp_p==ps and exp_r==hs
        for h in range(1,n):
            assert hs[h]/h >= (ps[h]*sum(r)-hs[h])/(n-h)
    print("Exact confidence posteriors agree with enumeration through six voters.")


@lru_cache(None)
def signs(n):
    vals=list(range(-n,n+1,2))
    p=[comb(n,k)/2**n for k in range(n+1)]
    # Tail of the probability and first moment, computed from the
    # positive end. Only nonnegative high sums will be needed.
    sums,first=[0.]*(n+2),[0.]*(n+2)
    for j in range(n,-1,-1):
        sums[j]=sums[j+1]+p[j]
        first[j]=first[j+1]+p[j]*vals[j]
    return vals,p,sums,first


def payoff(h,l,high,low,a,b):
    # Expected sign(a*S_h+b*S_l)*(high*S_h+low*S_l).
    # By symmetry keep the positive high sums and the zero high sum.
    x,p,_,_=signs(h)
    y,_,upper,first=signs(l)
    if a==0 and b==0:
        return 0.
    if b==0:
        return high*fsum(w*abs(s) for s,w in zip(x,p))
    total=0.
    for j in range((h+1)//2,h+1):
        s=x[j]
        cut=-a*s/b
        left=bisect_left(y,cut-1.e-10)
        right=bisect_right(y,cut+1.e-10)
        # Using symmetry about zero to evaluate the left tail.
        pos=upper[right]
        neg=upper[len(y)-left]
        slope=first[right]+first[len(y)-left]
        total+=p[j]*(1+(s>0))*(high*s*(pos-neg)+low*slope)
    return total


def test_gain():
    for h,l in product(range(7),repeat=2):
        for a,b in ((0,0),(1,0),(0,2),(1,1),(2,1),(2,5)):
            brute=0.
            for x,px in zip(*signs(h)[:2]):
                for y,py in zip(*signs(l)[:2]):
                    d=a*x+b*y
                    brute+=px*py*((d>0)-(d<0))*(.3*x+.4*y)
            assert abs(brute-payoff(h,l,.3,.4,a,b))<1.e-11
    print("Checked binomial half-space sums on 294 counts and weight pairs.")


def weights(m,strength):
    t=atan(strength*(1-m)/sqrt(1-(strength*m)**2))/2
    scale=sin(t)/sqrt(1-(strength*m)**2)
    return cos(t)+scale*(1-strength*m),cos(t)-scale*(1+strength*m)


def evaluate(rates,strength):
    ps,hs=counts(rates,strength)
    n=len(rates)
    sr=sum(rates)
    assert abs(sum(ps)-1)<2.e-12
    values=[0.,0.,0.]
    for h,(p,w) in enumerate(zip(ps,hs)):
        if p<1.e-23:
            continue
        l=n-h
        high=w/p/h if h else 0.
        low=(sr-w/p)/l if l else 0.
        assert min(high,low)>-1.e-9
        m=max(0.,min(1.,(2*h/n-1)/strength))
        for j,(a,b) in enumerate(((high,low),(1.,1.),weights(m,strength))):
            values[j]+=p*payoff(h,l,high,low,a,b)/n
    oracle,majority,bisector=values
    assert min(oracle-majority,oracle-bisector)>-1.e-10
    expected=(sr/n)*comb(n-1,(n-1)//2)/2**(n-1)
    assert abs(majority-expected)<1.e-11
    return oracle,majority/oracle,bisector/oracle


def table():
    strength=.8
    rows=[]
    for n in (5,11,25,51,101,201,401):
        for label,rates in (("equal",[.2]*n),("one",[1.]+[0.]*(n-1)),
                            ("mixed",[1.]*(n//5)+[0.]*(n-n//5))):
            oracle,maj,bisector=evaluate(rates,strength)
            m=sum(rates)/n
            q=sum(x*x for x in rates)/n
            phi=atan(strength*(q-m*m)/m/sqrt(1-strength**2*m*m))
            psi=atan(strength*(1-m)/sqrt(1-strength**2*m*m))
            rows.append(dict(n=n,rates=label,strength=strength,mean=m,second=q,
                             known_list=oracle,majority_ratio=maj,
                             bisector_ratio=bisector,normal_majority=cos(phi),
                             normal_bisector=cos(phi-psi/2)))
    path=Path(__file__).resolve().parents[1]/"results"/"flags.csv"
    with path.open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print("Computed",len(rows),"finite confidence elections.")


if __name__=="__main__":
    test_conditioning()
    test_gain()
    table()
