"""Test whether individual ballots add information beyond current mean welfare."""
import numpy as np
from scipy.special import expit

from compare_voting import (N, SEED, FACES, SPINS, FEATURES, FACE_BASIS,
                            continuation, pareto, save, se)


def infer(ballots):
    # Independent coordinates are the mean and an orthonormal basis for
    # deviations. Sum squared coordinates in the latter equals the squared
    # length of the de-meaned vector, with no division by voter count.
    abc = ballots @ FACE_BASIS / 4
    center = abc.mean(axis=1)
    spread = ((abc-center[:, None, :])**2).sum(axis=1)
    factors = np.array([.3, .3, 1.875])
    p_full = expit(-abc.shape[1]*np.log(16)+(center**2 + spread) @ factors)
    p_mean = expit(-np.log(16)+center**2 @ factors)
    w = center @ FACE_BASIS.T
    q_lo, q_hi = continuation(w, .5), continuation(w, 2.)
    return p_full, q_lo+p_full[:, None]*(q_hi-q_lo), q_lo+p_mean[:, None]*(q_hi-q_lo)


def example():
    mean = np.array([-.24,.25,.5])
    shift = np.array([[1,-.9,0],[-1,.9,0],[0,0,0]])
    u = np.stack([(mean + t*shift) @ FACE_BASIS.T for t in (1,5)])
    p, full, collapsed = infer(u)
    assert np.array_equal(u[0].argsort(),u[1].argsort())
    assert np.allclose(u[0].mean(axis=0),u[1].mean(axis=0))
    assert np.allclose(collapsed[0],collapsed[1])
    assert pareto(u).all()
    assert list(full.argmax(axis=1)) == [1,2]
    print('Two profiles',u,'\nPosterior probability of strong interactions',p,
          '\nExpected terminal welfare by action',full)


def sample(rng, n):
    high = rng.random(n)<.5
    scale = np.ones((n,6))
    scale[high,3:] = 2.
    scale[~high,3:] = .5
    w = rng.normal(size=(n,6))*scale
    dev = rng.normal(size=(n,3,6))*scale[:,None,:]
    u = (w[:,None,:]+dev-dev.mean(axis=1,keepdims=True)) @ FEATURES.T
    welfare = w @ FEATURES.T
    profile = u[:,:,FACES[5]]
    p, full, means = infer(profile)
    allowed = pareto(profile)
    idx = np.arange(n)
    vote_two = rng.integers(3,size=n)
    def realized(action):
        state = FACES[5,action]
        face = FACES[2*vote_two+(SPINS[state,vote_two]>0)]
        return welfare[idx[:,None],face].max(axis=1)

    decisions = [full.argmax(axis=1), means.argmax(axis=1),
                 np.where(allowed,full,-np.inf).argmax(axis=1),
                 np.where(allowed,means,-np.inf).argmax(axis=1),
                 profile.mean(axis=1).argmax(axis=1)]
    outcomes = [realized(x) for x in decisions]
    return np.column_stack([data for a,b in [(0,1),(2,3),(2,4),(0,4)]
                            for data in (full[idx,decisions[a]]-full[idx,decisions[b]],
                                         outcomes[a]-outcomes[b],decisions[a]!=decisions[b])])


if __name__=='__main__':
    example()
    rng = np.random.default_rng(SEED+355)
    data = np.concatenate([sample(rng,min(10000,N-i)) for i in range(0,N,10000)])
    rows = []
    for j, label in enumerate(['Full vs mean', 'Pareto full vs masked mean heuristic',
                               'Pareto full vs Score', 'Full vs Score']):
        pred, actual, freq = data[:,3*j:3*j+3].T
        assert pred.min()>-1e-10
        assert abs((pred-actual).mean()) < 5*se(pred-actual)
        rows.append(dict(test=label, runs=N, expected_gain=pred.mean(), prediction_se=se(pred),
                         simulated_gain=actual.mean(), simulation_se=se(actual), change_rate=freq.mean()))
        print(rows[-1])
    save('electorate.csv',rows)
