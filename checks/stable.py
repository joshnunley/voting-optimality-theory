"""Test the gradient linear program on sparse tensors with bounded errors."""
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog


def test(d, degree, rng):
    # Use a full factorial design plus one duplicate, yielding small
    # nonzero correlations. The proof also permits smaller random designs.
    D = 2
    states = np.array(list(product((-1., 1.), repeat=d)))
    anchors = np.vstack([states, states[0]])
    terms = [s for j in range(1, degree+1) for s in combinations(range(d), j)]
    m = len(terms)
    payoffs = np.column_stack([states[:, s].prod(axis=1) for s in terms])
    # All singleton terms, plus at most one extra term owned by each issue.
    support = set(range(d))
    blocks = []
    for i in range(d):
        idx = [j for j, s in enumerate(terms) if i in s]
        support.add(int(rng.choice([j for j in idx if j >= d])))
        X = np.column_stack([anchors[:, [k for k in terms[j] if k != i]].prod(axis=1)
                             for j in idx])
        gram = X.T @ X / len(X)
        assert np.max(abs(gram-np.eye(len(idx)))) <= 1/(4*D*degree)
        blocks.append((idx, X, gram))

    losses = []
    for noise in (0., .001, .05):
        c = np.zeros(m)
        c[sorted(support)] = rng.uniform(-1, 1, len(support))
        # Variables are the positive and negative parts, then d residual bounds.
        rows, bounds = [], []
        for i,(idx, X, gram) in enumerate(blocks):
            y = X @ c[idx] + rng.uniform(-noise, noise, len(X))
            corr = X.T @ y / len(X)
            for sign in (-1,1):
                block = np.zeros((len(idx), 2*m+d))
                block[:, idx] = sign*gram
                block[:, np.array(idx)+m] = -sign*gram
                block[:, 2*m+i] = -1
                rows.append(block)
                bounds.append(sign*corr)
        result = linprog(np.r_[np.ones(2*m), np.full(d,2*D)],
                         A_ub=np.vstack(rows), b_ub=np.hstack(bounds),
                         method="highs")
        assert result.success, result.message
        fit = result.x[:m]-result.x[m:2*m]
        error = np.abs(fit-c).sum()
        assert error <= 8*D*d*noise + 1e-7
        for rate in (1., .75, .5):
            weights = np.array([rate**len(s) for s in terms])
            truth = payoffs @ (c*weights)
            outcome = np.argmax(payoffs @ (fit*weights))
            loss = truth.max()-truth[outcome]
            assert loss <= 2*error+1e-7
            losses.append(loss)
    return losses


if __name__ == "__main__":
    rng = np.random.default_rng(12349)
    results = np.array([test(d, r, rng) for d in (5,6,7)
                        for r in (2,3) for _ in range(4)])
    print("Verified coefficient and welfare bounds on", results.size,
          "weighted optimization problems.")
