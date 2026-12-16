# Voting optimality theory

How much welfare can a voting rule secure when voters disagree, policy choices interact, and sincere forecasts can be wrong?

This is a working research project on repeated decisions over parts of a common policy. We compare rules with the same ballot information, and state explicitly when a benchmark sees more. The project builds on [Democracy on Rugged Landscapes](https://arxiv.org/abs/2606.02813) and its [simulation code](https://github.com/joshnunley/voting-optimization).

**Research status.** These are mathematical drafts with reproducible checks. The proofs, code and exposition were developed with AI assistance. They await independent review. No claim of priority or universal optimality for a named rule is intended.

## Reading guide

| Question | Note | Scope |
|---|---|---|
| What should a voting model explain? | [Model criteria](notes/voting-model.md) | Interests, feedback, conflict and welfare |
| When is greedy Score globally optimal? | [General results](notes/general-optimality.md) | Complete edits on arbitrary blocks, distinct welfare levels |
| What can a ranking of four packages reveal? | [Ordinal rules](notes/ordinal-optimality.md) | Four packages on two additive issues, current ballots or linked history |
| How does forecast accuracy matter? | [Voter alignment](notes/voter-alignment.md) | Persistent mistaken forecasts and issue expertise |
| Can individual ballots improve on policy means? | [Two elections](notes/voting-axioms.md) | Gaussian fields and a test in the split NK model |
| Can the best stationary rule change with interaction strength? | [Constructed example](notes/tensor-voting.md) | A particular three-policy family |

The notes use different information sets. In particular, the 100-voter scores (15, 11, 4, 0) require the specified randomized tie rule and minimize worst expected regret in the **current-ranking additive benchmark**. General interacting landscapes remain an open problem.

## Reproduction

Run commands from the repository root with Python 3.10 or later. The first two checks need only the standard library.

~~~sh
python3 -B checks/verify_structure.py
python3 -B checks/verify_optimality.py
~~~

The second command rebuilds the [ordinal coefficient table](results/optimality-coefficients.csv). The [checks](checks/) directory includes exact enumeration, numerical tests and separate Monte Carlo experiments. The [results](results/) directory contains generated outputs. Keep assertions enabled.

### Optional simulations

The research environment used Python 3.12, NumPy 1.26.4, SciPy 1.16.3 and Matplotlib 3.10.8. Use an isolated environment. Floating-point results can vary by library and platform.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r checks/requirements.txt
python -B checks/check_voting.py
python -B checks/check_nk.py
python -B checks/check_alignment.py
python -B checks/compare_voting.py
python -B checks/electorate.py
~~~

For the original landscape generator, use a separate checkout of [voting-optimization at 7051bac](https://github.com/joshnunley/voting-optimization/tree/7051bac757991c46e6ea64d8293fe24fd3530917) as a sibling of this project. The scripts import the code in that checkout. They write results only here. The last three commands run the longer model comparisons and regenerate the diagnostics plot.

~~~sh
UROC=../voting-optimization/src/UROC
python -B checks/verify_optimality.py --uroc "$UROC"
python -B checks/check_voting.py --uroc "$UROC"
python -B checks/check_nk.py --uroc "$UROC"
python -B checks/check_trait_alignment.py --uroc "$UROC"
python -B checks/plot_diagnostics.py
~~~
