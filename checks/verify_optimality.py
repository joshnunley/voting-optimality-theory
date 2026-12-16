"""Exact finite tests for general-optimality.md. Standalone standard library.
Optionally check the constructed K=2 example with --uroc DIR (requires NumPy).
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import csv
import sys

ROOT = Path(__file__).resolve().parents[1] / "results"


def abs_walk(n):
    p = Counter()
    for k in range(n+1):
        p[abs(2*k-n)] += comb(n,k)
    return p


def minimax(n):
    # F(g) = F(0) + sum_b w[b] (g - b)_+ in units of 1/(n*4^n).
    p = abs_walk(n)
    scale = n*4**n
    base = sum(a*c for a,c in p.items()) * 2**n
    mass = Counter()
    for a,pa in p.items():
        for b,pb in p.items():
            if a < b:
                mass[F(a,b)] += pa * pb * b
    slope = sum((1-b) * w for b,w in mass.items())
    before = 0
    for cutoff,w in sorted(mass.items()):
        if before+w >= slope:
            mix = (slope-before)/w
            break
        before += w
    else:
        raise ValueError("Use M >= 2")

    def endpoint_losses(g, tie):
        # At |A| = g |B| with conflicting signs, choose the high-g side
        # with probability 'tie'. A zero A is included by continuity.
        l0 = sum(b*w for b,w in mass.items() if b<g) + g*mass[g]*tie
        l1 = sum((1-b)*w for b,w in mass.items() if b>g) + (1-g)*mass[g]*(1-tie)
        return l0/scale,l1/scale

    lo,hi = endpoint_losses(cutoff,mix)
    assert 0 <= mix <= 1 and lo == hi
    # Lower bound from the prior putting probability cutoff on G=1.
    gap = (slope*cutoff - sum(w*max(F(0),cutoff-b) for b,w in mass.items()))/scale
    assert lo == gap
    b_lo, b_hi = endpoint_losses(F(1,3),F(1,2))
    if n == 100:
        # Recompute both endpoint losses directly from signed margins.
        # This bypasses the absolute-value reduction and its slope formula.
        probs = {2*i-n: comb(n,i) for i in range(n+1)}
        for g,tie,worst in [(cutoff,mix,(lo,hi)),(F(1,3),F(1,2),(b_lo,b_hi))]:
            regret = [F(0), F(0)]
            for a,pa in probs.items():
                for b,pb in probs.items():
                    margin = a*g.denominator + b*g.numerator
                    vote = ((1 if margin>0 else -1) if margin else
                            (2*tie-1)*((b>0)-(b<0)))
                    for i,z in enumerate((a,a+b)):
                        regret[i] += pa*pb*(abs(z)-vote*z)
            assert tuple(x/scale for x in regret) == worst
        print("Checked both rules and both endpoints on all 10,201 signed margin pairs.")
    return dict(voters=n, cutoff=str(cutoff), second=str((1+cutoff)/2),
                third=str((1-cutoff)/2), high_side_tie_probability=float(mix),
                optimal_regret=float(gap), borda_regret=float(max(b_lo,b_hi)),
                optimum_at_zero=base/scale, optimum_at_one=float((base+slope)/scale))


def check_ordinal():
    xy=list(product((-1,1),repeat=2))
    votes = list(product((-1,1),repeat=3))  # x sign, y sign, x stronger?
    # Verify the ranking identity and optimum value directly for all profiles.
    for n in range(1,5):
        for g in (F(1,9),F(1,3),F(7,15),F(3,4)):
            den = 2*g.denominator
            w = [den, g.denominator+g.numerator, g.denominator-g.numerator, 0]
            scores, expected = {},{}
            for ballot in votes:
                sx,sy,r=ballot
                utilities=[(3+r)*sx*x+(3-r)*sy*y for x,y in xy]
                ranks=[sum(v>u for v in utilities) for u in utilities]
                scores[ballot]=[w[k] for k in ranks]
                expected[ballot]=[(g.denominator+r*g.numerator)*sx*x+
                                  (g.denominator-r*g.numerator)*sy*y for x,y in xy]
                assert all(2*a-den==b for a,b in zip(scores[ballot],expected[ballot]))
            total=0
            for profile in product(votes,repeat=n):
                s=[sum(row) for row in zip(*(scores[v] for v in profile))]
                q=[sum(row) for row in zip(*(expected[v] for v in profile))]
                assert all(q[i]==max(q) for i in range(4) if s[i]==max(s))
                total+=max(q)
            p=abs_walk(n)
            formula=sum(ma*mb*max(a,b*g) for a,ma in p.items() for b,mb in p.items())
            assert F(total,8**n*g.denominator) == 2*formula/(4**n)
    print('Checked all current ordinal profiles for M=1..4 and four dispersion levels.')


def history_check():
    # Enumerate all comparison histories for one voter's three issue magnitudes.
    # Ranks are 1 (weakest), 2, 3. The votes are on (x,z), then (x,y).
    options=defaultdict(list)
    for x,y,z in permutations([1,2,3]):
        options[x>z,x>y].append(x)
    weights={k:F(sum(v),4*len(v)) for k,v in options.items()}
    assert weights[False,True]==weights[True,False]==F(1,2)
    assert 2*2-3*1>0
    s = 2*weights[False,True]-3*weights[True,False]
    assert 2*abs(s)/5==F(1,5)
    # Average gain with memory over current-only, per first and second
    # different pair. For each of the 3 issues identify its final observation.
    # Reports of past magnitude comparisons are linked by voter.
    def last_information(n):
        # Terminal x and y use both observations. z was set once at t=1.
        v=F(0)
        for target in (0,1):
            cells=defaultdict(list)
            for x,y,z in permutations([1,2,3]):
                cells[x>z,x>y].append((x,y)[target])
            outcomes=Counter()
            for ranks in cells.values():
                for sign in (-1,1):
                    outcomes[sign*F(sum(ranks),4*len(ranks))]+=len(ranks)
            dp=Counter({F(0):1})
            for _ in range(n):
                nxt=Counter()
                for x,p in dp.items():
                    for y,q in outcomes.items():
                        nxt[x+y]+=p*q
                dp=nxt
            v+=sum(abs(x)*p for x,p in dp.items())/(n*12**n)
        return v

    for n in (3,5,10,100):
        p=abs_walk(n)
        borda=sum(ma*mb*max(a,F(b,3)) for a,ma in p.items() for b,mb in p.items()) / (n*4**n)
        # Uniform [0,1] magnitudes. Two touched issues with mean 1/2.
        delta=last_information(n)-borda
        assert delta>0
        print('Memory gain, distinct pairs, M=%d: %.9f' % (n,float(delta)))


def nk_example():
    # Four voters, two traits used by the x term. Code t_j as a sign.
    # Compare all-1/2 and random permutations of (0,0,1,1).
    prox=list(product((-1,1),repeat=2))
    homogeneous=[(F(1,2),)*4]
    split=sorted(set(permutations((0,0,1,1))))
    gaps=Counter()
    for i,rs in enumerate((homogeneous,split)):
        for j,ts in enumerate(product(prox,repeat=4)):
            avg=F(sum(a*b for a,b in ts),4)
            # Marginalize every assignment and both true bits of every voter.
            z=F(0)
            for reliabilities in rs:
                for (a,b),r in zip(ts,reliabilities):
                    z+=sum(F((1+r*a*u)*(1+r*b*v),4)*u*v for u,v in prox)
            slope=z/(4*len(rs))-F(3,16)
            assert slope==avg*(F(1,4) if i==0 else F(1,2))-F(3,16)
            if avg==F(1,2):
                assert slope==(-1 if i==0 else 1)*F(1,16)
                gaps[i]+=abs(slope)/256
    assert gaps[0]==gaps[1]==F(1,64)
    # Every space of deterministic policies for every horizon is bounded by
    # the expected payoff conditional on a touched x. Check agenda frequencies.
    for t in range(1,8):
        touched=sum(0 in seq or 1 in seq for seq in product(range(3),repeat=t))
        assert F(touched,3**t)==1-F(1,3**t)
    print('All 256 proxy populations verified. Conditional-on-touch ex ante minimax regret 1/64.')


def check_uroc(path):
    sys.path.insert(0,str(path.resolve()))
    import numpy as np
    from NKLandscape import NKLandscape
    # Scaled by 1/2. Policy x reads traits 0 and 1. Other terms can
    # ignore their two additional arguments. All dependencies cross.
    dep=np.eye(6,dtype=int)
    dep[:3,3:5]=1
    dep[3:,:2]=1
    triples=np.array(list(product((-1,1),repeat=3)))
    x,a,b=triples.T
    tab=np.zeros((6,8))
    tab[0]=x*(a*b-3/16)/2
    tab[1]=x/64
    tab[2]=x/128
    nk=NKLandscape(N=6,K=2,dependency_matrix=dep,fitness_mapping=tab)
    states=np.array(list(product((0,1),repeat=6)))
    x,y,z,a,b,c=(2*states-1).T
    assert np.array_equal(nk.calculate_fitness_batch(states)*2,
                          x*(a*b-3/16)+y/32+z/64)
    print('Checked the full 64-state table with UROC NKLandscape.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path)
    args=parser.parse_args()
    check_ordinal()
    history_check()
    nk_example()
    if args.uroc:
        check_uroc(args.uroc)
    rows=[minimax(n) for n in (2,3,4,5,7,10,15,25,50,99,100,101,501)]
    assert rows[1]['cutoff']=='1/3' and rows[1]['optimal_regret']==1/24
    assert rows[-3]['cutoff']=='7/15'
    with (ROOT/'optimality-coefficients.csv').open('w',newline='') as fh:
        writer=csv.DictWriter(fh,fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(rows[-3])
