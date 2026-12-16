"""Rational tests for the common-margin model, message and coverage results."""
from fractions import Fraction as Q
from itertools import product


def chi(mask, z):
    return (-1)**((mask & z).bit_count())


def integral(a, b):
    """Integrate over a uniform common margin by splitting at both thresholds."""
    assert -1 <= a <= 1 and -1 <= b <= 1
    cuts = sorted([-1, -a, -b, 1])
    total = Q(0)
    for left,right in zip(cuts,cuts[1:]):
        if right > left:
            mid = Q(left+right,2)
            chosen = 1 if mid+b > 0 else -1
            total += (right-left)*(abs(mid+a)-chosen*(mid+a))/2
    return total


def compare_moments():
    # Two trait bits, one term of each nonzero character, any assignment.
    c = (Q(1,2), Q(1,3), Q(1,6))
    for n in range(1,5):
        r = [Q(i+1,n+1) for i in range(n)]
        m = [sum(u**j for u in r)/n for j in range(5)]
        def predicted(t):
            return sum(coef**2*(t-m[b.bit_count()])**2
                       for b,coef in enumerate(c,1))/(2*n)
        for t in (Q(0),Q(1,2),Q(1)):
            loss = Q()
            for z in product(range(4),repeat=n):
                margins = [coef*sum(chi(b,x) for x in z)/n for b,coef in enumerate(c,1)]
                for signs in product((-1,1),repeat=3):
                    a = sum(s*v*m[b.bit_count()]
                            for b,(s,v) in enumerate(zip(signs,margins),1))
                    b = sum(s*v*t for s,v in zip(signs,margins))
                    loss += integral(a,b)
            assert loss/(8*4**n) == predicted(t)
    print("Verified the exact loss by integrating over common margins for 12 electorates and tallies.")


def binary_messages():
    weights = [Q(i+1,40) for i in range(7)]
    best = Q()
    winners = []
    for bits in product((0,1),repeat=8):
        k = sum(bits)
        if k==0 or k==8:
            continue
        power = [Q(sum(b*chi(mask,z) for z,b in enumerate(bits))**2,k*(8-k))
                 for mask in range(1,8)]
        assert sum(power)==1
        value = sum(l*v for l,v in zip(weights,power))
        if value > best:
            best = value
            winners = []
        if value==best:
            winners.append(bits)
    assert best==max(weights) and len(winners)==2
    assert all(len({bits[z] for z in range(8) if chi(7,z)>0})==1 for bits in winners)
    print("Exhausted all 256 binary questions on three proxy traits.")


def repeated_types():
    # Any repeated or reordered complete support gives the same distinct mean.
    # One scalar contrast per individual, with three independent signs.
    fields=[Q(1,5),Q(1,8),Q(1,13)]
    center=Q(5,7)
    signs=list(product((-1,1),repeat=len(fields)))
    for repeats in product((1,2,3),repeat=8):
        reports=[center+sum(a*b for a,b in zip(fields,z))
                 for z,k in zip(signs,repeats) for _ in range(k)]
        assert len(set(reports))==8
        assert sum(set(reports))/8==center
    print("Distinct means matched the population contrast for 6561 multiplicity patterns.")


def finite_calibration():
    # H uniform [-1,1], A uniform [-2,2]. Integrate for each |A| range.
    def distribution_value(p):
        # First portion integrates (1+p^2 a^2)/2 against density 1/2.
        cut = min(Q(2), 1/p) if p else Q(2)
        return cut/4 + p*p*cut**3/12 + p*(4-cut**2)/4

    def slope(p):
        cut = min(Q(2), 1/p) if p else Q(2)
        return p*cut**3/6 + (4-cut**2)/4

    opt = Q(7,16)
    secant = distribution_value(Q(1))-distribution_value(Q(0))
    assert slope(opt)==secant==Q(7,12)
    def regret(p,r):
        return distribution_value(r)-distribution_value(p)-(r-p)*slope(p)
    assert regret(opt,Q(0))==regret(opt,Q(1))
    grid = [Q(i,64) for i in range(65)]
    values = [max(regret(p,r) for r in grid) for p in grid]
    assert [p for p,v in zip(grid,values) if v==min(values)]==[opt]
    print("Verified the 7/16 minimax coefficient and its endpoint certificate.")

if __name__=='__main__':
    compare_moments()
    binary_messages()
    repeated_types()
    finite_calibration()
