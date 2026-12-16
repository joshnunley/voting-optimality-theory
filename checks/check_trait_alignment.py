"""Test the hidden-trait prediction with the original UROC random NK generator.

Run with python3 -B check_trait_alignment.py --uroc ../voting-optimization/src/UROC
"""
from pathlib import Path
import argparse
import csv
import sys

import numpy as np

M, T, RUNS = 100, 20, 600
OPTIONS = np.array([[0,0],[0,1],[1,0],[1,1]])
RULES = ('total_score','borda')


def experiment(nk, pop, public, private, agenda, rng, model_type, check, *, curve=None):
    # Start from uniform proxy traits. By symmetry the posterior for actual
    # traits is the same product channel as the forward proxy generator.
    weights = np.zeros((50,50),dtype=int)
    weights[np.arange(50)[:,None], nk.dep_indices] = nk.bit_weights
    base = pop[:,private] @ weights[:,private].T
    initial = pop[0,public] @ weights[:,public].T
    rows = np.arange(50)
    end = []
    for rule in RULES:
        voter = model_type(nk,pop,possible_vote_indices=public,vote_type=rule)
        s = pop[0].copy()
        config = initial.copy()
        for pair in agenda:
            touched = np.flatnonzero(weights[:, pair].any(axis=1))
            diff = (OPTIONS - s[pair]) @ weights[touched][:,pair].T
            idx = (base[:,None,touched] + config[touched] + diff)
            u = nk.fitness_mapping[touched,idx].sum(axis=2)
            winner = voter._vote(u)
            if check:
                v = voter._calculate_proposal_fitnesses(pair)
                assert np.allclose(u-u[:, :1],v-v[:, :1],rtol=0,atol=1e-11)
                assert winner==voter._vote(v)
                voter.solutions[:,pair] = OPTIONS[winner]
            s[pair] = OPTIONS[winner]
            config[touched] += diff[winner]
        end.append(config)

    def gains(table, trait_index):
        ix = np.array([initial]+end)[:,None,:] + trait_index
        w = table[rows,ix].sum(axis=2).mean(axis=1)
        return w[1:]-w[0]

    # Conditional mean for homogeneous reliability r. Each private table
    # index is independently reversed with probability (1-r)/2.
    def conditional(r):
        tab = nk.fitness_mapping.copy()
        cols = np.arange(tab.shape[1])
        for w in weights[:,private].T:
            ix = np.flatnonzero(w)
            tab[ix] += .5*(1-r)*(tab[ix[:,None],cols ^ w[ix,None]]-tab[ix])
        return gains(tab,base)

    if curve is not None:
        curve(conditional)
    uniform = conditional(.5)
    low, high = conditional(.2),conditional(.8)
    mixture = .5*(low+high)
    assert np.allclose(conditional(1),gains(nk.fitness_mapping,base))
    if nk.K==1:
        assert np.allclose(uniform,mixture,atol=1e-12,rtol=0)
    # Independently test expectations by sampling latent true traits using
    # common uniforms across population compositions and rules.
    u = rng.random((M,len(private)))
    def realized(r):
        actual = pop[:,private] ^ (u < (1-r)/2)
        return gains(nk.fitness_mapping,actual @ weights[:,private].T)

    group = rng.permutation(np.repeat([.2,.8],M//2))[:,None]
    return np.stack([uniform,mixture,realized(.5),realized(group),low,high])


def run(uroc):
    sys.path.insert(0,str(uroc.resolve()))
    from run_experiment import NKLandscape, build_initial_solutions
    from VoteModel import VoteModel
    results = []
    for k in (1,2,4):
        cells = []
        for run_id in range(RUNS):
            seed = run_id*10000
            pop,public,private = build_initial_solutions(50,M,.5,seed)
            np.random.seed(seed+1000)
            nk = NKLandscape(50,k)
            nk.set_dependency_matrix(nk.build_split_dependency_matrix(50,k,public,private,.5))
            rng = np.random.default_rng(seed+2000)
            agenda = [rng.choice(public,2,replace=False) for _ in range(T)]
            cells.append(experiment(nk,pop,public,private,agenda,rng,VoteModel,run_id<3))
        raw = np.array(cells)
        for j,rule in enumerate(RULES):
            a,b,c,d,lo,hi = raw[:,:,j].T
            se = lambda x: x.std(ddof=1)/np.sqrt(len(x))
            assert abs((d-c-b+a).mean()) < 5*se(d-c-b+a)+1e-12
            row = dict(K=k,alpha=.5,rule=rule,voters=M,rounds=T,runs=RUNS,
                       uniform_conditional=a.mean(),mixed_conditional=b.mean(),
                       difference=(b-a).mean(),difference_se=se(b-a),
                       direct_difference=(d-c).mean(),direct_se=se(d-c),
                       residual_se=se(d-c-b+a),max_abs_conditional_difference=max(abs(b-a)),
                       expected_low_group_gain=lo.mean(),expected_high_group_gain=hi.mean(),
                       expected_group_gap=(hi-lo).mean(),group_gap_se=se(hi-lo))
            results.append(row)
            print(k,rule,'predicted',row['difference'],'direct',row['direct_difference'],
                  'se',row['direct_se'],flush=True)
    with (Path(__file__).resolve().parents[1] / 'results' / 'trait-alignment.csv').open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=list(results[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(results)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc',type=Path,required=True)
    run(parser.parse_args().uroc)
