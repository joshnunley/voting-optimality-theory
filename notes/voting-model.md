# Structure of repeated voting models

A repeated election concerns a fixed set of voters and a sequence of partial assignments to a shared policy vector. The [split NK model](https://arxiv.org/abs/2606.02813) combines persistent individual traits, a common utility landscape and an agenda that repeatedly selects subsets of the policy coordinates.

## Distinguishing properties of the environment

| Property | Mathematical content | Consequence |
|---|---|---|
| Persistence | Each person's utility is a fixed function of the state. | Returning to a state restores every utility. |
| Conflict | Citizens can disagree on the best available state. | Unanimity alone need not select a winner. |
| Limited agendas | Each vote can revise only a subset of coordinates. | Some values from an earlier vote survive to the end. |
| Interaction | The optimum on one block can depend on other coordinates. | Greedy maximization can lose welfare on a later ballot. |
| Current Pareto efficiency | Feasible outcomes exclude alternatives dominated on the present ballot. | Some paths to a larger terminal payoff become unavailable. |
| Forecast accuracy | Perceived utility can differ from realized utility. | Sincere ballots can contain persistent errors. |
| Information | A rule observes specified ballot data, with or without past votes and agenda information. | Optimal values across information classes can differ. |
| Objective | Terminal welfare, cumulative welfare and variance of individual gains are distinct functionals. | Optimality is always relative to the specified functional. |

The calculations below assume accurate forecasts. The [alignment model](voter-alignment.md) relaxes this assumption.

## Two elections on a split NK landscape

The experiment uses the original dependency generator, trait initialization and fitness tables at $K=1$, with 25 shared policy bits, 25 trait bits and 100 voters. Each of seven interaction settings has 1,000 landscapes and populations, one start per landscape and 64 independent two-vote agendas. Seeds are paired across settings. Each of the four first moves is followed by the best available final choice. On one ballot per landscape, the reduced pairwise model is checked against the original individual utility profiles.

![Three diagnostics for the split NK model](../results/nk-diagnostics.png)

| $\alpha$ | Different favorites | Score misses the reachable best | A Pareto-efficient first move can beat Score |
|---:|---:|---:|---:|
| 0 | 0% | 4.63% | 0% |
| 0.25 | 30.00% | 3.71% | 0.55% |
| 0.50 | 54.90% | 2.58% | 0.76% |
| 0.75 | 74.05% | 1.35% | 0.55% |
| 1 | 86.68% | 0% | 0% |

“Different favorites” means at least two voters have different first choices. A Pareto-efficient proposal has no alternative that would improve at least one person's utility without hurting anyone else. Here individual ties occur with probability zero. The last two columns allow the evaluator to see the second agenda. The last column bounds the frequency of improvements attainable with a Pareto-efficient first move. At $\alpha=0.5$ the estimate is $0.7625\%$ with a standard error of $0.0403$ percentage points across landscapes. The average available improvement over all agendas is 0.00428 fitness units. The effect is small over two votes. The simulation horizon is two votes.

The endpoint zeros follow analytically. At $\alpha=0$, every citizen's utility is a common function of the policies plus a personal constant. At $K=1,\alpha=1$ each table reads at most one policy, so every utility is additive in the policies. Score then sets each visited policy to its mean-optimal value. There can be abundant disagreement and no improvement over Score. At intermediate settings both phenomena can occur on the same agenda. The highest point of the measured curve does not establish an exact maximizing $\alpha$.

This also identifies a limitation of treating $\alpha$ as a one-dimensional complexity measure. At $K=1$ it simultaneously creates voter heterogeneity and removes interactions between policies. The quadratic model below separates these effects.

## Pairwise interactions

Consider the binary state space with individual utilities

$$
u_i(s)=b_i+\sum_j h_{ij}s_j+\sum_{j<k}J_{ijk}s_js_k,\qquad s_j\in\{-1,+1\}.
$$

The $h$ terms describe persistent individual stakes. The $J$ terms describe how a policy changes the effects of another. A common component plus voter-specific deviations permits aligned interests, conflicts over single policies, and conflicts over how policies fit together. Grouped traits can induce correlated deviations.

This form follows exactly if changing a third policy never changes the interaction between a given pair. It is the lowest interaction order that permits interdependence. Every fixed-trait $K=1$ instance in the project belongs to this family. In those instances the pair terms are common to everyone because a two-input table that reads two policies has no remaining input for a trait. Even $K=2$ allows trait-dependent pair effects.

- **Three policies** are minimal if a ballot can edit two binary policies and must leave something outside it. Two policies suffice for single-bit ballots.
- **Two votes** are minimal for a decision today to change a later opportunity.
- **Two citizens** suffice for disagreement. Three are the smallest group that also allows a strict two-against-one majority. The theorems use arbitrary population sizes as specified in the appendix.
- **Four proposals** distinguish a favorite from a complete ranking. With two proposals, Borda and Plurality coincide under strict rankings.

The reference model uses binary choices, an exogenous uniform agenda, sincere reporting and a terminal mean. The [mathematical appendix](voting-axioms.md) shows what additional symmetry and aggregation assumptions select a Gaussian benchmark.

## Classes of voting rules

For a given information set, an unrestricted randomized rule specifies a probability distribution over the four assignments. Anonymity, symmetry under relabeling coordinates and their values, invariance to individual utility baselines, and current Pareto efficiency define further restrictions. The agenda, incumbent and ballot history can supply distinct signals. A stationary rule that uses only the current profile has less information than a rule that also knows the horizon and full history.

Full cardinal observations determine both the rankings and proposal means. Therefore, with the same other information and constraints, the best cardinal rule attains at least the value of the best rule in either smaller class. This comparison concerns optima over classes. It leaves open which of two particular rules wins.

## What makes the electorate consequential?

The appendix gives an optimal rule over the entire time-aware family for a known two-vote model. It also identifies a weakness in the simplest Gaussian benchmark. Once the mean utilities on the current ballot are known, individual deviations add no information about future **mean** welfare in a fixed known Gaussian environment. They can still restrict which moves are Pareto-efficient.

A small modification changes the answer. Let the strength of interactions be shared and initially uncertain. The same uncertainty affects everyone, just as citizens in the original model share an unknown dependency structure. Now the spread of opinions helps infer which environment they inhabit. Two example electorates have **the same four means, identical rankings for every voter and the same Pareto set**. The optimal first decision reverses. In a simulation of 250,000 random electorates the unrestricted rule using full ballots differed from the optimal means-only rule in 3.99% of first votes. The expected gain estimated from conditional values was 0.00169 welfare units. The corresponding direct simulation estimate was 0.00175 with standard error 0.00063. This is evidence for the existence of a mechanism, with modest consequences in this calibration.

The predictive question within a fixed pair of landscape parameters is whether the full ballot profile changes the posterior ranking of continuation values conditional on the current means. Variation across parameter settings alone does not answer this question.

The model is related to [multi-issue voting](https://www.sciencedirect.com/science/article/pii/S0165489608001261) and [dynamic social choice](https://procaccia.info/wp-content/uploads/2020/03/dynamic.pdf).

### Supporting material

[Proofs and replication instructions](voting-axioms.md) · [Original constructed example](tensor-voting.md) · [NK data](../results/nk_k1.csv) · [Constructed experiment](../results/constructed.csv) · [Gaussian experiment](../results/gaussian.csv) · [Uncertain interaction experiment](../results/electorate.csv)
