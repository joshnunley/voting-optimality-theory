"""Finite checks for conditional rankings and unlabeled tensor completions."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod


def rankings():
    # Integrate directly over the 6^5 equally likely populations and count
    # assignments that produce the observed four rankings.
    scores = list(permutations((2, 1, 0)))
    data = [0, 0, 0, 4]
    joint = [0]*6
    total = 0
    for pop in product(range(6),repeat=5):
        w = prod(pop.count(y) for y in data)
        for y in pop:
            joint[y] += w
        total += w
    assert joint == [23880, 4440, 4440, 4440, 15960, 4440]
    assert total == 11520
    def gap(w):
        return Q(sum(v*(row[0]-row[1]) for v,row in zip(w,scores)),sum(w))
    raw = gap([data.count(i) for i in range(6)])
    baseline = gap(joint)
    assert baseline == Q(-1,16) and raw == Q(1,4)
    assert -baseline/(raw-baseline) == Q(1,5)
    print("Enumerated 7,776 ranking populations and the crossover at 1/5.")


def plurality():
    tests = 0
    for m in (2,3,4):
        for M in (2,3,4):
            prior = Counter(tuple(pop.count(j) for j in range(m))
                            for pop in product(range(m),repeat=M))
            for c in product(range(5),repeat=m):
                if not any(c):
                    continue
                post = [0]*m
                for k,w in prior.items():
                    likelihood = w * prod(v**u for v,u in zip(k,c))
                    for j in range(m):
                        post[j] += k[j]*likelihood
                if sum(post):
                    assert all(a<=b or x>=y for a,x in zip(c,post)
                               for b,y in zip(c,post))
                    tests += 1
    print("Posterior counts preserve plurality order in",tests,"profiles.")


def orientation():
    # Test the entire permutation group on the small cube, then the
    # projection-kernel adjacency criterion and orbit weights in higher d.
    for p in range(2,14):
        for k in range(1,p-1):
            values = [sum((-1)**j*comb(d-1,j)*comb(p-d,k-j)
                          for j in range(k+1)) for d in range(1,p+1)]
            assert [d+1 for d,v in enumerate(values) if v==max(values)] == (
                [1] if k%2 else [1,p])
            if k%2==0:
                for t in range(2,k+1,2):
                    subsets = list(combinations(range(p+1),t))
                    assert Q(sum(p in B for B in subsets),len(subsets))==Q(t,p+1)
    cube = list(product((-1,1),repeat=3))
    aut = sum(all(sum(a!=b for a,b in zip(cube[i],cube[j]))==1
                  for i,j in edges) for edges in (
                      [(perm[i],perm[j]) for i in range(8)
                       for j in range(i) if (i^j).bit_count()==1]
                      for perm in permutations(range(8))))
    assert aut==48
    print("Checked the cube automorphisms at p=3 and the kernel through p=13.")


def completion():
    # Work in the unknown character basis as an independent check of
    # the evaluation step. Every subset of the 8 possible rows is tested.
    trials = complete = 0
    for masks in ((0,1,2,4),(0,1,2,3,4),(0,1,2,3,4,6)):
        features = [tuple((-1)**((s&j).bit_count()) for s in masks)
                    for j in range(8)]
        candidates = [(1,)+z for z in product((-1,1),repeat=len(masks)-1)]
        truth = set(features)
        for sample in range(1,256):
            observed = [v for j,v in enumerate(features) if sample>>j&1]
            # Select pivot rows and invert by exact row operations.
            q=len(masks)
            aug=[list(map(Q,v))+[Q(i==j) for j in range(len(observed))]
                 for i,v in enumerate(observed)]
            for k in range(q):
                pivot=next((i for i in range(k,len(aug)) if aug[i][k]),None)
                if pivot is None:
                    break
                aug[k],aug[pivot]=aug[pivot],aug[k]
                aug[k]=[v/aug[k][k] for v in aug[k]]
                for j in range(len(aug)):
                    if j!=k and aug[j][k]:
                        aug[j]=[a-aug[j][k]*b for a,b in zip(aug[j],aug[k])]
            else:
                def valid(row,beta):
                    return abs(sum(a*b for a,b in zip(row,beta)))==1
                # The reverse map of a consistent sign vector is given
                # by the first q rows of the augmented elimination.
                signed = []
                for s in product((-1,1),repeat=len(observed)-1):
                    vals=(1,)+s
                    if any(sum(a*b for a,b in zip(v[q:],vals))
                           for v in aug[q:]):
                        continue
                    beta=[sum(a*b for a,b in zip(v[q:],vals)) for v in aug[:q]]
                    signed.append(beta)
                out={r for r in candidates if all(valid(r,b) for b in signed)}
                assert set(observed)<=out<=truth
                assert (out==truth)==all(valid(r,b) for b in signed for r in truth)
                complete += out==truth
                trials += 1
    print("No false completions on",trials,"full-rank samples.",
          complete,"covered all types.")


if __name__=="__main__":
    rankings()
    plurality()
    orientation()
    completion()
