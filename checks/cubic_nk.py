"""Evaluate two fixed rules at every extremal reliability list, K=3.

Use the sibling checkout described in README.md. This estimates rule values
on the sampled environments. Population optimization here comes after averaging
environments and involves only the two named candidates.
"""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
import sys

import numpy as np

from accuracy import cubic_lists, moments
from check_trait_alignment import M, T, RUNS, experiment


def run(path):
    sys.path.insert(0, str(path.resolve()))
    from run_experiment import NKLandscape, build_initial_solutions
    from VoteModel import VoteModel

    nodes = np.linspace(0., 1., 4)
    basis = np.vander(nodes, increasing=True)
    populations = cubic_lists(M, Fraction(1,2))
    design = np.array([[1., *moments(M,p)] for p in populations], dtype=float)
    samples = []
    discrepancies = []

    def evaluate(conditional):
        coeff = np.linalg.solve(basis, np.stack([conditional(r) for r in nodes]))
        for r in (.125, .5, .8):
            discrepancies.append(max(abs(conditional(r) - r**np.arange(4) @ coeff)))
        samples.append(design @ coeff)

    for trial in range(RUNS):
        seed = 10000*trial
        pop, public, private = build_initial_solutions(50, M, .5, seed)
        assert len(pop) == M
        np.random.seed(seed+1000)
        nk = NKLandscape(50, 3)
        nk.set_dependency_matrix(nk.build_split_dependency_matrix(50, 3, public, private, .5))
        rng = np.random.default_rng(seed+2000)
        agenda = [rng.choice(public, 2, replace=False) for _ in range(T)]
        experiment(nk, pop, public, private, agenda, rng, VoteModel, trial<3, curve=evaluate)

    print("Maximum absolute interpolation discrepancy:", max(discrepancies))
    assert max(discrepancies) < 1e-10
    values = np.stack(samples)
    delta = values[:,:,0]-values[:,:,1]
    avg = delta.mean(axis=0)
    se = delta.std(axis=0, ddof=1)/np.sqrt(RUNS)
    rows = []
    for j,(z,c,o) in enumerate(populations):
        rows.append(dict(zeros=z,interior_count=M-z-o,interior_value=c if z+o<M else '',
                         ones=o,score=values[:,j,0].mean(),borda=values[:,j,1].mean(),
                         difference=avg[j],paired_se=se[j]))
    print("Smallest estimated Score advantage:", rows[avg.argmin()])
    print("Largest estimated Score advantage:", rows[avg.argmax()])
    with (Path(__file__).resolve().parents[1]/'results'/'cubic-nk.csv').open('w',newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc', type=Path, required=True)
    run(parser.parse_args().uroc)
