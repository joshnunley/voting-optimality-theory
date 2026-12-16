"""Independent finite checks of agenda commutation, proxy moments and calibration."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement, permutations
import random


def check_agendas():
    rng = random.Random(247)
    values = [(0,1),(0,1,2),(0,1),(0,1)]
    states = list(product(*values))
    menus = [frozenset(x) for k in (1,2,3) for x in combinations(range(4), k)]
    passed = failed = 0
    for trial in range(50):
        if trial % 4 == 0:
            order = states.copy()
        else:
            order = rng.sample(states, len(states))
        w = {x:k for k,x in enumerate(order)}
        family = rng.sample(menus, 3)
        choices = {}
        greedy = {}
        for x,block in product(states, family):
            choices[x,block]=[y for y in states if all(y[j]==x[j] or j in block for j in range(4))]
            greedy[x,block]=max(choices[x,block],key=w.get)
        commute = all(greedy[greedy[x,a],b]==greedy[greedy[x,b],a]
                      for x in states for a,b in combinations(family,2))
        stable = all(greedy[x,a][j] == greedy[y,a][j]
                     for a,b in permutations(family,2) for j in a-b
                     for x in states for y in choices[x,b])
        assert stable == commute
        ok=True
        for start in states:
            for agenda in product(family,repeat=3):
                path = start
                reachable = {start}
                for a in agenda:
                    path=greedy[path,a]
                    reachable={v for prev in reachable for v in choices[prev,a]}
                if path!=max(reachable,key=w.get):
                    ok=False
                    break
            if not ok:
                break
        assert ok==commute
        passed+=ok
        failed+=not ok
    print("Commuting and noncommuting families checked:",passed, failed)


def check_proxy_moments():
    # A three-policy, three-trait table with deliberately nonadditive terms.
    rng=random.Random(701)
    cube=list(product((-1,1),repeat=3))
    terms=[(a,b,rng.randrange(-5,6)) for a in cube for b in cube
           if a.count(1)+b.count(1)<=4]
    def chi(mask,x):
        y=1
        for k,z in zip(mask,x):
            if k==1:
                y*=z
        return y
    def f(x,t):
        return sum(c*chi(a,x)*chi(b,t) for a,b,c in terms)
    tab={(x,t):f(x,t) for x,t in product(cube,repeat=2)}
    levels=(F(0),F(1,2),F(1))
    def transition(t,proxy,r):
        p=F(1)
        for x,y in zip(t,proxy):
            p*=(1+r*x*y)/2
        return p
    prob={(t,u,r):transition(t,u,r) for t,u,r in product(cube,cube,levels)}
    tests=0
    for _ in range(20):
        people=rng.choices(cube,k=3)
        start=rng.choice(cube)
        x=start
        for _ in range(6):
            j=rng.randrange(3)
            x=max((s for s in cube if s[j]==x[j]),key=lambda s:sum(tab[s,t] for t in people))
        coeff=[F(0)]*4
        for a,b,c in terms:
            if a.count(1):
                coeff[b.count(1)]+=c*(chi(a,x)-chi(a,start))*F(sum(chi(b,t) for t in people),3)
        for rates in ((levels),(F(1,2),)*3,(F(0),)*3,(F(1),)*3):
            pred=sum(c*sum(r**k for r in rates)/3 for k,c in enumerate(coeff))
            # Direct posterior over all 8 possible latent types of each voter.
            true=sum((tab[x,t]-tab[start,t])*prob[t,u,r] for perm in permutations(rates)
                     for r,u in zip(perm,people) for t in cube)/18
            assert pred==true
            tests+=1
    print('Nonadditive, six-round exact posterior comparisons:',tests)


def check_accuracy_uncertainty():
    # Each row gives the true payoff of a fixed rule on homogeneous populations
    # in the power basis. Test convexity and grid error on a finite problem.
    rng = random.Random(805)
    fine = [F(i,12) for i in range(13)]
    tests = 0
    for order in range(1,6):
        rows = [tuple(rng.randrange(-10,11) for _ in range(order+1)) for _ in range(8)]
        def payoff(row, r):
            return sum(a*r**k for k,a in enumerate(row))
        pure = [[payoff(row,r) for r in fine] for row in rows]
        best = [max(vals) for vals in zip(*pure)]
        populations = list(combinations_with_replacement(range(len(fine)),4))
        values = [[sum(col[j] for j in pop)/4 for col in pure] for pop in populations]
        for i,row in enumerate(rows):
            loss = [x-y for x,y in zip(best,pure[i])]
            all_losses = [max(v)-v[i] for v in values]
            assert max(all_losses) == max(loss)
            curvature = max(sum(k*(k-1)*abs(a-b) for k,(a,b) in
                                enumerate(zip(row,other))) for other in rows)
            assert max(loss)-max(loss[::4]) <= curvature*F(1,3)**2/8
            if order <= 2:
                fixed = [v for pop,v in zip(populations,all_losses) if sum(pop)==24]
                mid = populations.index((6,6,6,6))
                extreme = populations.index((0,0,12,12))
                assert max(fixed) == max(all_losses[mid],all_losses[extreme])
            tests += len(populations)
    print("Accuracy lists checked across orders 1 to 5 and eight rules:", tests)


def check_private_matching(allow_equal):
    # Verify the posterior midpoint formula and partial pooling over a finite
    # independent pair of hidden trait effects for every cardinal report.
    rates=(F(0),F(1,4),F(3,4),F(1))
    observations={}
    pairs=product((-3,-1,1,3),repeat=2) if allow_equal else product((-3,3),(-1,1))
    for pair in pairs:
        for proxy in product((0,1),repeat=4):
            reports=tuple(pair[i] for i in proxy)
            targets=observations.setdefault(reports,[])
            for perm in permutations(rates):
                targets.append(sum(((1+r)*pair[u]+(1-r)*pair[1-u])/2
                                    for u,r in zip(proxy,perm))/4)
    for r, targets in observations.items():
        m=F(sum(r),len(r))
        center=F(sum(set(r)),2)
        if len(set(r))==1 and allow_equal:
            # With atoms both hidden effects might coincide. The midpoint
            # changes but the optimum sign on unanimous ballots is identical.
            center=F(9,11)*m
        assert sum(targets)/len(targets) == (m+center)/2
    print('Paired policy-trait model, all possible profiles:',len(observations))


if __name__=='__main__':
    check_agendas()
    check_proxy_moments()
    check_accuracy_uncertainty()
    check_private_matching(False)
    check_private_matching(True)
