# Voting optimality theory

How much welfare can a voting rule secure when voters disagree, policy choices interact, and sincere forecasts can be wrong?

This is a working research project on repeated decisions over parts of a common policy. We compare rules with the same ballot information, and state explicitly when a benchmark sees more. The project builds on [Democracy on Rugged Landscapes](https://arxiv.org/abs/2606.02813) and its [simulation code](https://github.com/joshnunley/voting-optimization).

**Research status.** These are mathematical drafts with reproducible checks. The proofs, code and exposition were developed with AI assistance. They await independent review. No claim of priority or universal optimality for a named rule is intended.

## Working paper 01

**[How much should a ballot ask? Choosing priorities across public decisions](output/pdf/priority-ballots.pdf)** · [LaTeX source](paper/main.tex) · [Worked ballot](examples/README.md) · [Model calculations](results/priority-ballots.csv) · [Simulation](results/priority-nk.csv)

When several proposals can be decided independently, what extra information should a ballot request? Our benchmark asks people to give a direction on every issue and to identify their priorities. Everyone gets the same number of marks.

* **Design.** For independent voters with additive, exchangeable stakes and independent fair directions, consider any symmetric priority question whose possible replies can all be obtained by relabeling the issues. With a limit on the number of replies, an optimum sorts stakes into groups of fixed sizes. A tally using average stakes within each group is optimal among all tallies of that ballot.
* **Example.** Six decisions, 100 voters and independent uniform stakes. Asking for three priorities captures 78.7% of the extra expected welfare a full priority ranking provides over separate majority votes. Asking for three ordered pairs captures 92.1%. These are fractions of a modeled improvement. Actual impacts, voting costs and distributional consequences need separate measurement.
* **Revision.** When choices can be reopened and the information and agenda processes are exogenous, evaluate each option over the period it will govern. The paper specifies the separability assumptions and shows how to estimate the value of retaining an earlier ballot.
* **Simulation.** Using the original split NK generator, three priority marks improved the sample mean over separate majorities in six settings. The estimate in the most uncertain setting is only 1.2 paired standard errors above zero. The experiment uses one six-issue ballot, 1,000 paired draws per setting and a specified reporting convention for interacting policies.

For a hands-on introduction, run the fictional ballot with `python3 examples/tally.py`. The design builds on earlier [work on bonus votes in referenda](https://econ.columbia.edu/wp-content/uploads/sites/18/2017/10/referenda.jpube_.pdf). The paper identifies the precise optimization class and gives proofs, a numerical comparison and pilot considerations.

## Further research notes

| Question | Note | Scope |
|---|---|---|
| How can a designer compare rules if voter accuracy varies? | [Accuracy tests](notes/accuracy-tests.md) | Product traits, finite population tests and a 100-voter simulation |
| What should a voting model explain? | [Model criteria](notes/voting-model.md) | Interests, feedback, conflict and welfare |
| When is greedy Score globally optimal? | [General results](notes/general-optimality.md) | Complete edits on arbitrary blocks, distinct welfare levels |
| What can a ranking of four packages reveal? | [Ordinal rules](notes/ordinal-optimality.md) | Four packages on two additive issues, current ballots or linked history |
| How does forecast accuracy matter? | [Voter alignment](notes/voter-alignment.md) | Persistent mistaken forecasts and issue expertise |
| Can individual ballots improve on policy means? | [Two elections](notes/voting-axioms.md) | Gaussian fields and a test in the split NK model |
| Can the best stationary rule change with interaction strength? | [Constructed example](notes/tensor-voting.md) | A particular three-policy family |

The notes use different information sets. In particular, the 100-voter scores (15, 11, 4, 0) require the specified randomized tie rule and minimize worst expected regret in the **current-ranking additive benchmark**. General interacting landscapes remain an open problem.

## Reproduction

Run commands from the repository root with Python 3.10 or later. The four core checks need only the standard library. Run all four with `make check`, or run these commands individually.

~~~sh
python3 -B checks/priorities.py
python3 -B checks/accuracy.py
python3 -B checks/verify_structure.py
python3 -B checks/verify_optimality.py
~~~

These rebuild the paper’s ballot calculations, the [100 accuracy lists](results/cubic-100.csv) and the [ordinal coefficient table](results/optimality-coefficients.csv). The [checks](checks/) directory includes exact enumeration, numerical tests and separate Monte Carlo experiments. The [results](results/) directory contains generated outputs. Keep assertions enabled.

### Building the paper

The PDF is included. Rebuilding it requires a full TeX installation with latexmk and pdfLaTeX, plus ReportLab for the vector figure. The paper reads the checked-in results. The main source includes [the simulation section](paper/interactions.tex).

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r paper/requirements.txt
make paper
~~~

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

For the original landscape generator, use a separate checkout of [voting-optimization at 7051bac](https://github.com/joshnunley/voting-optimization/tree/7051bac757991c46e6ea64d8293fe24fd3530917) as a sibling of this project. The scripts import the code in that checkout. They write results only here. The first command reproduces Table 2 of the paper. The remaining commands reproduce companion checks, simulations and the diagnostics plot.

~~~sh
UROC=../voting-optimization/src/UROC
python -B checks/priority_nk.py --uroc "$UROC"
python -B checks/cubic_nk.py --uroc "$UROC"
python -B checks/verify_optimality.py --uroc "$UROC"
python -B checks/check_voting.py --uroc "$UROC"
python -B checks/check_nk.py --uroc "$UROC"
python -B checks/check_trait_alignment.py --uroc "$UROC"
python -B checks/plot_diagnostics.py
~~~
