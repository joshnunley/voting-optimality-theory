"""Monte Carlo checks for tensor-voting.md and voting-axioms.md.

Python 3, NumPy, SciPy. No original repository or archived results needed.
All randomness is reproducible. Raw units are used throughout.
"""
import csv
import itertools as it
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parents[1] / "results"
SPINS = np.array(list(it.product((-1, 1), repeat=3)))
FEATURES = np.c_[SPINS, SPINS[:, 0]*SPINS[:, 1], SPINS[:, 0]*SPINS[:, 2],
                 SPINS[:, 1]*SPINS[:, 2]]
# Face order is --,-+,+-,++ in ascending order of the two editable indices.
FACES = np.array([np.flatnonzero(SPINS[:, j] == z)
                  for j in range(3) for z in (-1, 1)])
FACE_BASIS = np.array([[x, y, x*y] for x, y in it.product((-1, 1), repeat=2)])
SEED = 462137
N = 250_000


def save(name, rows):
    with (ROOT / name).open('w', newline='') as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def se(x):
    return x.std(ddof=1) / np.sqrt(len(x))


def constructed():
    """Simulate individuals' ballots without using predicted winners."""
    offsets = np.array([[-2, 3, -1], [-2, -1, 3], [2, 3, -1], [3, 2, -1],
                        [2, 1, 3], [1, -14, 2], [-4, 6, -5]])
    fields = np.array([-1, 2, 2]) + 16 * offsets
    rng = np.random.default_rng(SEED)
    results = []
    for t, j in [(2, .25), (2, .75), (2, 1.5), (2, 3), (2, 3.75),
                 (2, 4), (2, 4.25), (2, 5), (3, 5)]:
        u = fields @ SPINS.T + j * FEATURES[:, 3:].sum(axis=1)
        profiles = u[:, FACES]
        ranks = profiles.argsort(axis=2).argsort(axis=2)
        score = FACES[np.arange(6), profiles.sum(axis=0).argmax(axis=1)]
        borda = FACES[np.arange(6), ranks.sum(axis=0).argmax(axis=1)]
        initial = rng.integers(8, size=N)
        agenda = rng.integers(3, size=(t, N))
        values = {}
        for method, sequence in [('Score', [score]*t), ('Borda', [borda]*t),
                                 ('Hybrid', [borda]*(t-1) + [score])]:
            state = initial
            for frozen, table in zip(agenda, sequence):
                state = table[2*frozen + (SPINS[state, frozen] > 0)]
            values[method] = u.mean(axis=0)[state]
        # Predictions from the note or direct enumeration for each nonoptimal rule.
        n = 3**t
        pred_b = 3+3*j - (12*j+6)/(2*n)
        if j < .5:
            pred_s = 5*(1-1/n)-j*(1-2/n)
        elif j < 1:
            pred_s = 3+3*j-((2*t-1)*(4*j-2)+2*(4*j+2))/(2*n)
        elif j > 2:
            pred_s = 3*j
        else:
            assert t == 2 and j == 1.5
            pred_s = 11/2
        pred = {'Score':pred_s, 'Borda':pred_b}
        if j > .5:
            pred['Hybrid'] = 3+3*j-(min(4*j-2, 6)+2*min(4*j+2, 6))/(2*n)
        else:
            pred['Hybrid'] = 145/36
        values['Borda - Score'] = values['Borda'] - values['Score']
        pred['Borda - Score'] = pred_b - pred_s
        for name, x in values.items():
            err = se(x)
            results.append(dict(T=t, J=j, runs=N, method=name,
                                theory=pred[name], estimate=x.mean(), se=err,
                                low95=x.mean()-1.96*err, high95=x.mean()+1.96*err))
            assert abs(pred[name]-x.mean()) <= 5*err+1e-12
        print('Constructed', t, j, 'gap', pred_b-pred_s, x.mean(), err, flush=True)
    save('constructed.csv', results)


def pdf(x):
    return np.exp(-x*x/2) / np.sqrt(2*np.pi)


NODES, WEIGHTS = leggauss(10)


def bvn(a, b, corr):
    """Bivariate standard normal CDF by integrating the correlation derivative."""
    val = ndtr(a)*ndtr(b)
    ss, ab = a*a+b*b, a*b
    for node, weight in zip(NODES, WEIGHTS):
        r = (1+node)*corr/2
        val += weight*corr/(4*np.pi*np.sqrt(1-r*r))*np.exp((r*ab-.5*ss)/(1-r*r))
    return val


def expected_max(m, u, v, tau):
    """Mean max(m, U, V), with common Gaussian variance 4 and private 2*tau^2."""
    sigma = np.sqrt(4 + 2*tau*tau)
    r = tau / sigma
    a, b, c = (u-m)/sigma, (v-m)/sigma, (u-v)/(2*tau)
    k = np.sqrt(1-r*r)
    return (m + (u-m)*bvn(a, c, r) + (v-m)*bvn(b, -c, r)
            + sigma*pdf(a)*ndtr((c-r*a)/k) + sigma*pdf(b)*ndtr((-c-r*b)/k)
            + 2*tau*pdf(c)*ndtr((u+v-2*m)/(2*np.sqrt(4+tau*tau))))


def continuation(w, g):
    """Conditional second-round welfare given only centered current totals."""
    a, b, c = (w @ FACE_BASIS / 4).T
    rho = (1-g*g)/(1+g*g)
    tau = 2*g/np.sqrt(1+g*g)

    def edge(a, b, s):
        m = a*s + abs(b+c*s)
        return expected_max(m, rho*(s*a+b)+s*c, rho*(s*a-b)-s*c, tau)

    fx = np.stack([edge(a, b, s) for s in (-1, 1)], axis=1)
    fy = np.stack([edge(b, a, s) for s in (-1, 1)], axis=1)
    return (w.max(axis=1)[:, None] + fx[:, [0,0,1,1]] + fy[:, [0,1,0,1]]) / 3


def verify_integral():
    from scipy.integrate import quad
    cases = [(0., 0., 0., 1.), (1., 3., -2., 1.8), (-1., .5, 1., .25),
             (3., -2., 1., 2.), (-4., 1., 4., 1.5), (2., -.2, 5., .9)]
    for m, u, v, tau in cases:
        sd = np.sqrt(4+tau*tau)
        def integrand(z):
            delta = (u+v)/2 + abs((u-v)/2 + tau*z) - m
            return (delta*ndtr(delta/sd) + sd*pdf(delta/sd))*pdf(z)
        cut = (v-u)/(2*tau)
        integral = m+sum(quad(integrand, l, r, epsabs=1e-12, epsrel=1e-12)[0]
                         for l, r in [(-np.inf, cut), (cut, np.inf)])
        assert abs(expected_max(m,u,v,tau) - integral) < 1e-10
    print('Quadrature cross-check passed.')


def pareto(ballots):
    # Strict preferences almost surely. A proposal loses if another beats it
    # for all voters in this realization.
    return ~np.all(ballots[:, :, :, None] < ballots[:, :, None, :], axis=1).any(axis=2)


def random_batch(rng, size, g):
    voters = 5
    scale = np.array([1,1,1,g,g,g])
    welfare = rng.normal(size=(size, 6)) * scale
    deviations = rng.normal(size=(size, voters, 6)) * scale
    indiv = welfare[:, None, :] + deviations - deviations.mean(axis=1, keepdims=True)
    u = indiv @ FEATURES.T
    w_all = welfare @ FEATURES.T
    assert np.allclose(u.mean(axis=1), w_all)
    # By signed permutation invariance, freeze policy 3 at + in vote one.
    ballots = u[:, :, FACES[5]]
    w = ballots.mean(axis=1)
    w -= w.mean(axis=1, keepdims=True)
    q = continuation(w, g)
    ok = pareto(ballots)
    idx = np.arange(size)
    greedy = w.argmax(axis=1)
    optimal = q.argmax(axis=1)
    admissible = np.where(ok, q, -np.inf).argmax(axis=1)
    stationary = np.where(ok, q + 2*w, -np.inf).argmax(axis=1)
    assert ok[idx, greedy].all()
    if g == 1:
        assert np.array_equal(optimal, greedy)
    second = rng.integers(3, size=size)

    def finish(first, fixed=False):
        state = FACES[5, first]
        face = FACES[2*second + (SPINS[state, second] > 0)]
        values = w_all[idx[:, None], face]
        if not fixed:
            return values.max(axis=1)
        last = np.take_along_axis(u, face[:, None, :], axis=2)
        obs = last.mean(axis=1)
        obs -= obs.mean(axis=1, keepdims=True)
        q2 = continuation(obs, g)
        pick = np.where(pareto(last), q2 + 2*obs, -np.inf).argmax(axis=1)
        return values[idx, pick]

    baseline = finish(greedy)
    return np.column_stack([
        baseline, q[idx, greedy],
        q[idx, optimal]-q[idx, greedy], finish(optimal)-baseline,
        q[idx, admissible]-q[idx, greedy], finish(admissible)-baseline,
        (q[idx, stationary]-q[idx, greedy])+2*(w[idx, stationary]-w[idx, greedy]),
        finish(stationary, True)-baseline,
        optimal != greedy, admissible != greedy, stationary != greedy
    ])


def gaussian():
    rows = []
    for i, g in enumerate([.25, .5, 1., 2., 4., 8.]):
        rng = np.random.default_rng(SEED+100+i)
        vals = np.concatenate([random_batch(rng, min(10000, N-j), g)
                               for j in range(0, N, 10000)], axis=0)
        for name, pred, obs, flip in [('Score level', 1, 0, None),
                                    ('Optimal gain', 2, 3, 8),
                                    ('Pareto gain', 4, 5, 9),
                                    ('Fixed gain', 6, 7, 10)]:
            x, y = vals[:, pred], vals[:, obs]
            assert np.min(x) >= -1e-12 or flip is None
            if name != 'Fixed gain':
                assert abs((y-x).mean()) < 5*se(y-x)+1e-12
            else:
                assert (y-x).mean() > -5*se(y-x)-1e-12
            row = dict(g=g, runs=N, statistic=name, comparison='lower bound' if pred==6 else 'prediction',
                       conditional=x.mean(), conditional_se=se(x),
                       direct=y.mean(), direct_se=se(y), paired_residual_se=se(y-x),
                       change_rate=(vals[:, flip].mean() if flip is not None else 0.))
            rows.append(row)
            print(f"{g:4g} {name:14s} {x.mean():10.6f} {y.mean():10.6f} +- {se(y):.6f}"
                  f"  changed {row['change_rate']:.3%}", flush=True)
    save('gaussian.csv', rows)


if __name__ == '__main__':
    constructed()
    verify_integral()
    gaussian()
