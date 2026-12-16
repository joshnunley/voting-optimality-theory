"""A pathwise optimality test and two-vote experiment on the original K=1 model."""
import argparse
import csv
import itertools as it
import sys
from pathlib import Path

import numpy as np

SPINS = np.array(list(it.product((-1, 1), repeat=2)))
ROWS = np.array(list(it.product(range(4), repeat=2)))


def threshold(h, interaction):
    """Largest open interval from zero on which all agendas attain their maximum."""
    if not np.all(h):
        return 0.
    z = np.sign(h)
    j = interaction * np.outer(z, z)
    i, k = np.triu_indices(len(h), 1)
    abs_rows = np.abs(j).sum(axis=1)
    # One-bit deviations with every possible other member of the pair.
    one = abs_rows[:, None] - abs(j) - j
    np.fill_diagonal(one, 0.)
    # Two-bit deviations on the same pair.
    two = np.abs(j[i]+j[k]).sum(axis=1)-2*np.abs(j[i,k])
    inv = max(np.max(one.max(axis=1)/abs(h)), np.max(two/(abs(h[i])+abs(h[k]))))
    return 1/inv if inv > 0 else np.inf


def value(s, h, interaction):
    return (s*(h+.5*(s @ interaction))).sum(axis=-1)


def exhaustive():
    rng = np.random.default_rng(9281)
    for n in range(3, 8):
        x = np.array(list(it.product((-1, 1), repeat=n)))
        faces = []
        for pair in it.combinations(range(n), 2):
            rows = np.moveaxis(np.arange(2**n).reshape((2,)*n), pair, (-2, -1)).reshape(-1,4)
            faces.append(rows)
        for _ in range(40):
            h = rng.normal(size=n)
            j = np.triu(rng.normal(size=(n,n)), 1)
            j += j.T.copy()
            critical = threshold(h, j)
            for scale in [.999, 1.001]:
                w = value(x, h, j*critical*scale)
                u = [w[r].argmax(axis=1) for r in faces]
                assert all(np.all(a==a[0]) for a in u) == (scale < 1)
    print('Verified the threshold on all pair contexts of 200 small landscapes.')


def project(nk, pop, policies):
    """Walsh contract the local two-spin tables, averaging over fixed traits."""
    a, b = nk.dep_indices.T
    terms = nk.fitness_mapping @ np.c_[np.ones(4), SPINS, SPINS.prod(axis=1)]/4
    linear = np.zeros(nk.N)
    j = np.zeros((nk.N,nk.N))
    np.add.at(linear, a, terms[:,1])
    np.add.at(linear, b, terms[:,2])
    np.add.at(j, (a,b), terms[:,3])
    j = j+j.T
    traits = 2*pop-1
    traits[:,policies] = 0
    fields = (linear + traits @ j)[:, policies]
    return fields, j[np.ix_(policies, policies)]


def agendas(rng, start, fields, j, repeats):
    # Every ordered pair is equally likely. The first 4 trials for each
    # sampled agenda are possible initial decisions. Each has 4 successors.
    h = fields.mean(axis=0)
    pair = rng.random((2, repeats, len(h))).argsort(axis=2)[:, :, :2]
    first = np.broadcast_to(start, (repeats, 4, len(h))).copy()
    for i in range(2):
        first[np.arange(repeats), :, pair[0,:,i]] = SPINS[:, i]
    w = value(first, h, j)
    pick = w.argmax(axis=1)
    # For K=1, heterogeneity is entirely in the voter-specific linear fields.
    u = (first @ (fields-h).T) + w[:,:,None]
    unanimous = np.zeros((repeats,4), dtype=bool)
    votes = u.argmax(axis=1)
    conflict = (votes != votes[:, :1]).any(axis=1)
    for a,b in it.permutations(range(4),2):
        unanimous[:,a] |= (u[:,b,:] > u[:,a,:]).all(axis=1)
    assert not unanimous[np.arange(repeats),pick].any()
    last = np.repeat(first, 4, axis=1)
    for i in range(2):
        last[np.arange(repeats), :, pair[1,:,i]] = SPINS[ROWS[:,1], i]
    best = value(last,h,j).reshape(repeats,4,4).max(axis=2)
    actual = best[np.arange(repeats),pick]
    allowed = np.where(unanimous,-np.inf,best).max(axis=1)
    return best.max(axis=1)-actual, allowed-actual, conflict


def run(path, runs=1000, repeats=64):
    sys.path.insert(0, str(path.resolve()))
    from run_experiment import NKLandscape, build_initial_solutions
    from VoteModel import VoteModel
    out = []
    for alpha in (0., .25, .5, .75, .9, .95, 1.):
        certified, interactive, missed, gap = [], [], [], []
        conflicts, room, allowed_gaps = [], [], []
        offset = 0
        while len(certified) < runs:
            seed = offset*10000
            offset += 1
            pop, ids, private = build_initial_solutions(50,100,.5,seed)
            if len(np.unique(pop, axis=0)) < len(pop):
                continue
            np.random.seed(seed+1000)
            nk = NKLandscape(50,1)
            nk.set_dependency_matrix(nk.build_split_dependency_matrix(50,1,ids,private,alpha))
            fields, j = project(nk,pop,ids)
            h = fields.mean(axis=0)
            x = 2*pop[0,ids]-1
            certified.append(threshold(h,j)>1)
            interactive.append(np.any(j))
            # Check against VoteModel before using the smaller welfare tensor.
            vote = VoteModel(nk,pop,possible_vote_indices=ids,vote_type='total_score')
            uroc = vote._calculate_proposal_fitnesses(ids[:2])
            try_states = np.tile(x,(4,1))
            try_states[:,:2] = SPINS
            v = value(try_states,h,j)+(fields-h)@try_states.T
            assert np.allclose(v-v[:, :1], uroc-uroc[:, :1], rtol=0, atol=1e-11)
            regret, allowed, conflict = agendas(np.random.default_rng(seed+2000), x, fields, j, repeats)
            conflicts.append(conflict.mean())
            room.append((allowed>1e-10).mean())
            allowed_gaps.append(allowed.mean())
            assert (allowed<=regret+1e-10).all()
            if certified[-1]:
                assert regret.max() < 1e-10
            missed.append((regret>1e-10).mean())
            gap.append(regret.mean())
        row = dict(alpha=alpha, landscapes=runs, agendas_per_start=repeats,
                   certified=sum(certified), has_interaction=sum(interactive),
                   conflict=np.mean(conflicts), conflict_se=np.std(conflicts,ddof=1)/np.sqrt(runs),
                   pareto_improvable=np.mean(room), pareto_se=np.std(room,ddof=1)/np.sqrt(runs),
                   pareto_gap=np.mean(allowed_gaps),
                   misses=np.mean(missed), miss_se=np.std(missed,ddof=1)/np.sqrt(runs),
                   mean_gap=np.mean(gap), gap_se=np.std(gap,ddof=1)/np.sqrt(runs),
                   skipped_duplicate_runs=offset-runs)
        print(row,flush=True)
        out.append(row)
    with (Path(__file__).resolve().parents[1] / 'results' / 'nk_k1.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(out[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc', type=Path)
    args = parser.parse_args()
    exhaustive()
    if args.uroc:
        run(args.uroc)
