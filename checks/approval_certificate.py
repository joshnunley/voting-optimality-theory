"""Rational checks for the shared approval-set theorem. Standard library only."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import csv


def value(m,k):
    return Q(1,k)+Q((k-1)**2,k*(m-1))


def verify(m, a, c, d, g, multiplier, root, rational):
    """Certify a + c F - d q - g M >= 0, conditional on F <= v."""
    v=min(value(m,k) for k in range(1,m+1))
    b2=Q((root-1)**2,root) if root else rational**2
    worst=Q(1000)
    for k in range(1,m+1):
        prod2=b2*Q((k-1)**2,k)
        h=10**12
        low=Q(isqrt((prod2.numerator*h*h)//prod2.denominator),h)
        if k==root:
            low=b2
        lower=Q(1,k)+(2*low-b2)/(m-1)
        slack=a+(c+multiplier)*lower-Q(d,k)-g*Q(k,m)-multiplier*v
        worst=min(worst,slack)
    return worst


def certificates():
    rows=[]
    for m in range(3,64):
        if m in (3,4,8,9):
            v=min(value(m,k) for k in range(1,m+1))
            tests=[(-v,1,0,0)]
        elif m in (5,6,7,12):
            l=3 if m==12 else 2
            tests=[(Q(1,l),0,0,1),(-1,2*l,l,l-1)]
        else:
            tests=[(0,2,1,2)]
        for test in tests:
            if m in (3,4,8,9):
                mult,root,rational=0,(2 if m < 5 else 3),0
            elif m in (5,6,7,12):
                mult,root,rational={
                  5:[(12,0,Q(79,100)),(0,0,Q(71,100))],
                  6:[(Q(9,4),3,0),(0,0,Q(71,100))],
                  7:[(3,0,Q(115,100)),(8,0,Q(106,100))],
                  12:[(Q(15,4),4,0),(0,0,Q(115,100))],
                }[m][tests.index(test)]
            elif m in (10,11):
                mult,root,rational={10:(14,0,Q(118,100)),11:(15,0,Q(129,100))}[m]
            else:
                # Find a supporting line from a short rational list.
                found=False
                k0=min(range(1,m+1),key=lambda k:value(m,k))
                for root in (k0,k0+1,k0-1):
                    for mult in [2,4,6,8,10,12,14,16,1,3,5,7,9]:
                        if verify(m,*test,mult,root,0) >= 0:
                            found=True
                            break
                    if found:
                        break
                assert found,m
                rational=0
            margin=verify(m,*test,mult,root,rational)
            assert margin>=0,(m,test,mult,root,rational,margin)
            rows.append((m,*test,mult,root,rational,margin))
    return rows


if __name__=="__main__":
    rows=certificates()
    with (Path(__file__).resolve().parents[1]/"results/approval-certificate.csv").open('w',newline='') as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(['m','constant','F','minus_q','minus_M','multiplier','root_index','rational','slack'])
        writer.writerows(rows)
    print("Approval inequalities passed on",len(rows),"supporting lines.")
