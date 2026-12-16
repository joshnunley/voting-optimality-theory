"""Test the incomplete-understanding model in voter-alignment.md. Requires NumPy."""
import csv
import itertools
from pathlib import Path

import numpy as np

N, BATCH = 250_000, 10_000
SEED = 368251
SCENARIOS = {
    'specialists': [[.8, .2], [.2, .8]],
    'equal': [[.5, .5], [.5, .5]],
    'concentrated': [[.8, .8], [.2, .2]],
    'perfect': [[1., 1.], [1., 1.]],
}


def basis(n):
    x = np.array(list(itertools.product((-1,1), repeat=n)))
    j, k = np.triu_indices(n, 1)
    return x, np.column_stack([x, x[:,j]*x[:,k]]), j, k


def draw(rng, skills, n):
    # Randomly allocate ability profiles before drawing any effects or errors.
    m, d = skills.shape
    assignment = rng.random((n, m)).argsort(axis=1)
    understood = rng.random((n, m, d)) < skills[assignment]
    j, k = np.triu_indices(d, 1)
    visible = np.concatenate([understood, understood[:,:,j] & understood[:,:,k]], axis=-1)
    true = rng.normal(size=visible.shape)
    guesses = rng.normal(size=visible.shape)
    perceived = np.where(visible, true, guesses)
    return true, perceived


def exact_example():
    _, b, _, _ = basis(2)
    coeff = np.array([[1.2, 1.5, -1.], [1.2, -.5, -1.]])
    profile = coeff @ b.T
    assert set(profile.argmax(1)) == {2, 3}
    for name, winner in [('specialists', 3), ('concentrated', 2)]:
        q = np.array(SCENARIOS[name])
        posterior = np.zeros(4)
        for probs in (q, q[::-1]):
            for bits in itertools.product((0, 1), repeat=4):
                mask = np.array(bits).reshape(2, 2)
                mass = np.prod(np.where(mask, probs, 1-probs)) / 2
                known = np.c_[mask, mask.prod(axis=1)]
                posterior += mass * (coeff*known).mean(axis=0) @ b.T
        assert posterior.argmax() == winner
        assert np.isclose(posterior[winner], .69)
        assert np.isclose(posterior[[2,3]].min(), .51)
        print(name, 'same reports',profile.tolist(), 'posterior',posterior)


def one_election(rng, skills, n):
    _, b, _, _ = basis(2)
    true, perceived = draw(rng, skills, n)
    actual = true.mean(axis=1) @ b.T
    reports = perceived @ b.T
    coeff = reports.mean(axis=1) @ b / 4
    weights = np.r_[skills.mean(axis=0), skills.prod(axis=1).mean()]
    posterior = (coeff*weights) @ b.T
    greedy = reports.mean(axis=1).argmax(axis=1)
    optimal = posterior.argmax(axis=1)
    idx = np.arange(n)
    assert np.all(posterior[idx, optimal] >= posterior[idx, greedy])
    return np.column_stack([optimal != greedy,
                            posterior[idx, optimal] - posterior[idx, greedy],
                            actual[idx, optimal] - actual[idx, greedy]])


def repeated(rng, skills, n, t=5):
    x, b, j, k = basis(3)
    true, perceived = draw(rng, skills, n)
    faces = np.array([np.flatnonzero(x[:,a]==v) for a in range(3) for v in (-1,1)])
    values = perceived @ b.T
    idx = np.arange(n)
    initial = rng.integers(len(x),size=n)
    agenda = rng.integers(3, size=(t,n))
    score, borda = initial, initial
    for frozen in agenda:
        def options(state):
            ids = faces[2*frozen + (x[state,frozen]>0)]
            return ids, np.take_along_axis(values,ids[:,None,:],axis=2)
        ids, u = options(score)
        score = ids[idx,u.sum(axis=1).argmax(axis=1)]
        ids, u = options(borda)
        ranks = u.argsort(axis=2).argsort(axis=2)
        # A random number smaller than one only breaks integer ties.
        borda = ids[idx,(ranks.sum(axis=1)+rng.random((n,4))).argmax(axis=1)]
    weights = np.r_[skills.mean(axis=0), (skills[:,j]*skills[:,k]).mean(axis=0)]
    delta = b[borda]-b[score]
    return np.column_stack([score != borda, (delta*weights*perceived.mean(axis=1)).sum(axis=1),
                            (delta*true.mean(axis=1)).sum(axis=1)])


def evaluate():
    exact_example()
    rng = np.random.default_rng(SEED)
    rows = []
    for name, profiles in SCENARIOS.items():
        skills = np.tile(profiles,(2,1))
        for fn in (one_election, repeated):
            if fn is repeated:
                if name == 'specialists':
                    continue
                skills = np.repeat(skills[:, :1],3,axis=1)
            data = np.concatenate([fn(rng, skills, min(BATCH,N-i)) for i in range(0,N,BATCH)])
            changed, predicted, actual = data.T
            se = lambda x: x.std(ddof=1)/np.sqrt(len(x))
            assert abs((actual-predicted).mean()) <= 5*se(actual-predicted)+1e-12
            if fn is one_election and name == 'perfect':
                assert not changed.any()
            rows.append(dict(experiment=fn.__name__, ability=name, voters=4, draws=N,
                             comparison='optimal minus Score' if fn is one_election else 'Borda minus Score',
                             different_outcome=changed.mean(), predicted=predicted.mean(),
                             predicted_se=se(predicted), simulated=actual.mean(), simulated_se=se(actual),
                             residual_se=se(actual-predicted)))
            print(rows[-1],flush=True)
    with (Path(__file__).resolve().parents[1] / 'results' / 'alignment.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    evaluate()
