"""Learning a quadratic electorate from local ballots. No dependency imports.

All sign coordinates are relative to the starting state (+1). The decoder
receives only the signed conditional margins produced by the pair ballots.
This implementation is for the generic pseudoforest theorem. The exact
worst-case design with independent columns is checked separately below.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, log2
from random import Random


def windows(bits):
    """Binary de Bruijn cycle via an Euler tour, rotated to start at 00...0."""
    unused = [[1,0] for _ in range(1 << (bits-1))]
    stack, tour = [(0,None)], []
    while stack:
        vertex,_ = stack[-1]
        if unused[vertex]:
            bit = unused[vertex].pop()
            stack.append(((2*vertex+bit) % len(unused),bit))
        else:
            tour.append(stack.pop()[1])
    word = list(reversed(tour[:-1]))
    start = next(i for i in range(len(word)) if not any((word*2)[i:i+bits]))
    return word[start:]+word[:start]


def schedule(d):
    """Return anchors for the consecutive sweeps and centered context codes."""
    p = 1+ceil(log2(d+2))
    stream = windows(p-1)*2
    patterns = []
    for j in range(d):
        signs = [1]
        for b in stream[d-j:d-j+p]:
            signs.append(signs[-1]*(1-2*b))
        patterns.append(signs)
    anchors = list(zip(*patterns))
    codes = {}
    for i in range(d):
        for j in range(d):
            if i == j:
                continue
            v = patterns[j][int(j<i):int(j<i)+p]
            codes[i,j] = tuple((x-v[0])//2 for x in v[1:])
        unique = {tuple(map(abs,codes[i,j])) for j in range(d) if i!=j}
        assert len(unique)==d-1 and (0,)*(p-1) not in unique
    return anchors,codes


def contrasts(d, welfare, block_size=2):
    """Collect gradients solely from the scores of feasible proposals.

    For each ballot, a path from the old to new package provides all the
    needed contrasts. The callable is queried only on this ballot, before
    implementing its predetermined target. A short final block can be padded.
    """
    anchors,codes = schedule(d)
    margins = [[] for _ in range(d)]
    state = list(anchors[0])
    for target in anchors[1:]:
        for left in range(0,d,block_size):
            old = state[:]
            for i in range(left,min(left+block_size,d)):
                trial = state[:]
                trial[i]=1
                plus = welfare(trial)
                trial[i]=-1
                minus = welfare(trial)
                margins[i].append(Q(plus-minus,2))
                state[i]=target[i]
            assert all(state[j]==old[j] for j in range(d) if not left<=j<left+block_size)
    return margins,anchors,codes


def decode(margins,anchors,codes,eps=0):
    """Peel leaves, then match the common coefficients on residual cycles."""
    d = len(margins)
    active = set(range(d))
    residual = [tuple((x-row[0])/2 for x in row[1:]) for row in margins]
    edges = {}

    def zero(v):
        return all(abs(x)<=eps for x in v)

    def remove(i, j, value):
        edges[min(i,j),max(i,j)] = value
        residual[j] = tuple(a-value*b for a,b in zip(residual[j],codes[j,i]))

    while active:
        for i in sorted(active):
            if zero(residual[i]):
                active.remove(i)
                break
            matches = []
            for j in sorted(active-{i}):
                a = codes[i,j]
                ell = next(k for k,x in enumerate(a) if x)
                v = residual[i][ell] / a[ell]
                if zero(x-v*y for x,y in zip(residual[i],a)):
                    matches.append((j,v))
            if matches:
                assert len(matches)==1
                j,v=matches[0]
                remove(i,j,v)
                active.remove(i)
                break
        else:
            break
    # Every remaining component is a cycle. Try pairs of incident columns.
    possibilities = {(i,j):set() for i in active for j in active-{i}}
    for i in active:
        y = residual[i]
        for j,k in combinations(sorted(active-{i}),2):
            a,b = codes[i,j],codes[i,k]
            u,v = next((s,t) for s,t in combinations(range(len(a)),2)
                       if a[s]*b[t] != a[t]*b[s])
            det = a[u]*b[v]-a[v]*b[u]
            xj = (y[u]*b[v]-y[v]*b[u])/det
            xk = (y[v]*a[u]-y[u]*a[v])/det
            if abs(xj)>eps and abs(xk)>eps and zero(
                    z-xj*x-xk*w for z,x,w in zip(y,a,b)):
                possibilities[i,j].add(xj)
                possibilities[i,k].add(xk)
    for i,j in combinations(sorted(active),2):
        common = [x for x in possibilities[i,j] if any(
            abs(x-y)<=eps for y in possibilities[j,i])]
        if common:
            assert max(common)-min(common)<=2*eps
            edges[i,j] = common[0]
    for i in active:
        assert sum(i in e and set(e)<=active for e in edges)==2
    h = [row[0] for row in margins]
    for (i,j),w in edges.items():
        h[i] -= w*anchors[0][j]
        h[j] -= w*anchors[1][i]
    return h,edges


def evaluate(x, h, edges):
    return sum(a*b for a,b in zip(x,h))+sum(
        x[i]*x[j]*v for (i,j),v in edges.items())


def optimize(h,edges):
    """Eliminate a vertex with at most two neighbors, then replay decisions."""
    h = list(h)
    neighbors = [dict() for _ in h]
    for (i,j),w in edges.items():
        neighbors[i][j]=neighbors[j][i]=w
    active = set(range(len(h)))
    backward = []
    while active:
        i = min(active,key=lambda k:len(neighbors[k]))
        ns = sorted(neighbors[i])
        assert len(ns)<=2
        backward.append((i,h[i],neighbors[i].copy()))
        interactions = []
        for signs in product((-1,1),repeat=len(ns)):
            z = abs(h[i]+sum(neighbors[i][j]*s for j,s in zip(ns,signs)))
            interactions.append((signs,z))
        unit = Q(1,len(interactions))
        for j_index,j in enumerate(ns):
            h[j] += unit*sum(z*s[j_index] for s,z in interactions)
            del neighbors[j][i]
        if len(ns)==2:
            j,k = ns
            shift = unit*sum(z*s[0]*s[1] for s,z in interactions)
            neighbors[j][k]=neighbors[k][j]=neighbors[j].get(k,0)+shift
        active.remove(i)
    x = [1]*len(h)
    for i,h_i,row in reversed(backward):
        if h_i+sum(w*x[j] for j,w in row.items())<0:
            x[i]=-1
    return tuple(x)


def strong_codes(d):
    # Choose binary columns avoiding all zero XORs of sizes 1,...,4.
    cols = []
    forbidden = {0}
    for _ in range(d):
        x = 1
        while x in forbidden:
            x+=1
        forbidden.add(x)
        forbidden.update(x^y for y in cols)
        forbidden.update(x^y^z for y,z in combinations(cols,2))
        cols.append(x)
    return cols


def verify():
    from math import comb
    rng = Random(60913)
    for d in range(2,57):
        schedule(d)
        cols = strong_codes(d)
        assert max(cols)<=sum(comb(d-1,l) for l in range(4))
        assert len({a^b for a,b in combinations([0]+cols,2)})==comb(d+1,2)
    count = 0
    for d in range(2,11):
        for _ in range(20):
            h = [Q(rng.randrange(-1000,1000),109) for i in range(d)]
            edges = {}
            for i in range(d):
                j = rng.randrange(d)
                if j!=i:
                    edges[tuple(sorted((i,j)))] = Q(rng.choice([-1,1])*
                        rng.randrange(10**6,10**9),10**8)
            def welfare(x):
                return evaluate(x,h,edges)
            for b in (1,2,3):
                recovered = decode(*contrasts(d,welfare,b))
                assert recovered == (h,edges)
            optimum = welfare(optimize(*recovered))
            assert optimum == max(map(welfare,product((-1,1),repeat=d)))
            count += 1
    print(f"Exact coefficient recovery and exhaustive terminal optimum on {count} landscapes.")
    print("Context and four-column code checks for 2 through 56 issues.")


if __name__ == '__main__':
    verify()
