"""Exact checks for the scoring and agenda results in the main paper."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod
from random import Random


def order_score(coeffs, count, position):
    """Conditional mean of polynomial calibration at an ascending order statistic."""
    return sum(a*F(comb(position+k-1,k),comb(count+k,k))
               for k,a in enumerate(coeffs))


def order_checks():
    trials = 0
    for m in range(2,15):
        for coeffs in [(2,5),(0,0,1),(0,0,0,1),(-1,2,0,3)]:
            s = [order_score(coeffs,m,j) for j in range(1,m+1)]
            assert all(y>x for x,y in zip(s,s[1:]))
            mean = sum(F(a,k+1) for k,a in enumerate(coeffs))
            cov = sum(a*(F(1,k+2)-F(1,2*k+2)) for k,a in enumerate(coeffs))
            linear = [mean+12*cov*(F(j,m+1)-F(1,2)) for j in range(1,m+1)]
            assert sum(s)==m*mean
            assert sum(a*(F(j)-F(m+1,2)) for j,a in enumerate(s,1))==m*(m-1)*cov
            assert (linear==s) == (m==2 or len(coeffs)==2)
            if m>2:
                smaller=[order_score(coeffs,m-1,j) for j in range(1,m)]
                assert smaller==[F(m-j,m)*s[j-1]+F(j,m)*s[j] for j in range(1,m)]
            trials+=1
    print("Rank calibration and common slope identities:", trials)
    # Exact posterior welfare over every strict ordinal profile of these sizes.
    profiles = 0
    for m,n in [(2,5),(3,4),(4,3)]:
        orders = list(permutations(range(1,m+1)))
        for coeffs in [(0,1),(0,0,1)]:
            table = [order_score(coeffs,m,j) for j in range(1,m+1)]
            scores = {p:[table[r-1] for r in p] for p in orders}
            for rows in product(orders,repeat=n):
                if len(coeffs)==2:
                    tally = [sum(rs) for rs in zip(*rows)]
                else:
                    tally = [sum(r*(r+1) for r in rs) for rs in zip(*rows)]
                welfare = [sum(x) for x in zip(*(scores[p] for p in rows))]
                assert all(welfare[i]==max(welfare) for i in range(m) if tally[i]==max(tally))
                profiles += 1
    print("Positional optima checked on profiles (including both laws):", profiles)


def cube(d):
    return list(product((-1,1),repeat=d))


def apply(x, block, y):
    return tuple(b if j in block else a for j,(a,b) in enumerate(zip(x,y)))


def check_path(states, W, pieces, agenda, start):
    x = start
    after, last = [], {}
    for t,block in enumerate(agenda):
        last.update(dict.fromkeys(block,t))
        x = max((apply(x,block,y) for y in states),key=W.get)
        after.append(x)
    target = max((apply(start,last,y) for y in states),key=W.get)
    # Direct block variation bound. Independently compute each hybrid difference.
    z = x
    eps = direct = 0
    for t in reversed(range(len(agenda))):
        current = {j for j in last if last[j]==t}
        later = {j for j in last if last[j]>t}
        assert z == apply(after[t],later,target)
        updated = apply(z,current,target)
        gain = W[updated]-W[z]
        local = W[apply(after[t],current,target)]-W[after[t]]
        assert local<=0
        c = 4*sum(abs(a) for s,a in pieces.items() if current & s and later & s)
        assert abs(gain-local)<=c
        direct+=c
        eps+=gain
        z=updated
    bound = 4*sum(abs(a)*max(0,len({last[j] for j in s if j in last})-1)
                  for s,a in pieces.items())
    assert z==target and 0<=W[target]-W[x]==eps<=direct==bound
    return eps,bound


def agenda_checks():
    rng=Random(3507)
    tests=0
    for d in (2,3,4,5):
        states=cube(d)
        sets=[frozenset(p) for k in range(1,d+1) for p in combinations(range(d),k)]
        for _ in range(12):
            pieces={s:rng.randint(-4,4) for s in sets}
            W={x:sum(a*prod(x[j] for j in s) for s,a in pieces.items()) for x in states}
            for _ in range(40):
                agenda=rng.choices(sets,k=rng.randint(1,7))
                check_path(states,W,pieces,agenda,rng.choice(states))
                tests+=1
    print("Terminal regret and mixed differences on arbitrary-order landscapes:",tests)
    for e in [F(1,2),F(1,10),F(1,1000)]:
        states=cube(2)
        W={(x,y):(1-e)*x+2*y+x*y for x,y in states}
        pieces={frozenset([0,1]):1}
        assert check_path(states,W,pieces,[{0},{1}],(-1,-1))==(4-2*e,4)
    print("Sharp constant approached with rational two-issue coefficients.")
    for d in (2,3,4):
        for b in range(1,d+1):
            blocks=list(combinations(range(d),b))
            avoid_one=F(d-b,d)
            avoid_both=F(comb(d-2,b),comb(d,b))
            contain_both=F(comb(d-2,b-2),comb(d,b)) if b>=2 else 0
            for T in (1,2,3,4):
                separated=0
                for agenda in product(blocks,repeat=T):
                    last={j:t for t,B in enumerate(agenda) for j in B}
                    separated+=int(0 in last and 1 in last and last[0]!=last[1])
                rate=1-2*avoid_one**T+avoid_both**T-contain_both*(1-avoid_both**T)/(1-avoid_both)
                assert F(separated,len(blocks)**T)==rate
    print("Uniform-agenda probability verified at all block sizes for d=2..4, T=1..4.")


if __name__=='__main__':
    order_checks()
    agenda_checks()
