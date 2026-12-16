# What would make a voting model compelling?

**Proposed research question.** When the same citizens repeatedly choose partial changes to a shared policy, which voting rule best serves them over time, given what their ballots reveal and what outcomes the rule is permitted to select?

Consider a town choosing whether to fund a bus route, allow denser housing and build a parking facility. A route may be worth more with denser housing. A resident who cannot drive faces different consequences from someone who commutes by car. This month the council can revise two decisions. A future council can reopen some of them. The example motivates a model of **collective choice with interdependent consequences**. The model makes no claim that actual policy agendas are uniform or that these three decisions have particular payoffs.

We use the [split NK model](https://arxiv.org/abs/2606.02813) as the substantive model. Use the smallest analytically tractable case to identify a mechanism, then test it in the larger simulation. The small case earns its place by making a prediction that could fail elsewhere.

## What the model has to earn

Axioms for the environment say what can happen. Axioms for a rule say what it may do. A welfare criterion says what an evaluator values. Keeping these separate prevents a favorite rule from winning by definition.

| Proposed criterion | Operational test | Why it matters |
|---|---|---|
| **Persistent consequences** | Holding the population and environment fixed, returning to a policy package restores each person's utility. | A vote changes the world the next vote inherits. Persistent traits are a particularly attractive feature of the paper. |
| **Genuine conflict** | Citizens sometimes disagree over their favorite available change. Check the fraction and size of dissent, including the same subgroups over time. | With unanimous strict rankings every rule respecting unanimous preference makes the same choice. |
| **Limited and revisable agendas** | The status quo is feasible. Some policies remain fixed each round. Agendas can overlap, and earlier choices can survive to the end. | One election over all possible packages collapses a terminal mean objective to static maximization. |
| **Consequential interactions** | On some realizations the best choice on a pair changes when a third policy changes. Measure the loss from taking the immediate best option. | Nonzero interaction coefficients alone can leave every relevant decision unchanged. |
| **Democratically feasible alternatives** | Sometimes a different first choice can improve terminal welfare without being unanimously dominated now. | A planner could ask everyone to take a loss. A voting rule subject to current Pareto efficiency may be unable to do so. |
| **Forecast accuracy** | Separate each person’s expected effects from realized welfare. Vary accuracy independently of interests and measure gains by accuracy group. | A sincere ballot may reflect a mistaken forecast. The same overall welfare gain can hide unequal benefits. |
| **Limited information** | Compute how much of the attainable improvement can be predicted from the ballot before the next agenda is revealed. Compare means, rankings and full ballots. | An advantage requiring future information is a bound on what a rule could gain. It is not a usable voting procedure. |
| **Independent evaluation** | Generate individual consequences before naming a rule. Use common environments, starts and agendas. Relabel voters, policies and binary values as a check. | The model should be able to disconfirm a proposed mechanism. |
| **Explicit stakes** | Report mean utility, the distribution of individual gains, and at least one measure of interim harm. Check an alternative horizon and utility scaling. | Maximizing the mean at an announced deadline is one particular value judgment. |

The original model and the results below assume accurate forecasts. The [voter alignment extension](voter-alignment.md) develops two alternatives, including an exact result for the split NK model.

For a project about **which information aggregation rule matters**, I would add a stronger test. Can the distribution of individual ballots predict a better decision after the four proposal means are already known? It is a demanding test. Fair representation, political legitimacy or protection of minorities can matter even in a setting where this predictive gain vanishes.

### A useful way to reject a model

- If voters always agree, the experiment isolates a search problem.
- If they disagree but greedy mean maximization reaches the best possible outcome for every agenda, there is no dynamic mean-welfare case for rejecting it.
- If the only better paths require a unanimously dominated step, the debate is over acceptable sacrifices.
- If a better admissible path exists only in hindsight, ask what evidence on the current ballot a real rule can use.
- If a measurable gain disappears when the deadline changes or when interim costs count, describe its dependence on those assumptions.

These are informative controls. A good model family should include them and have a region where the proposed mechanism survives all the relevant tests. A crossover between named methods is never a required property.

## An experiment using the original code

I used the original split dependency generator, trait initialization and fitness tables at $K=1$, with 25 shared policy bits, 25 trait bits and 100 voters. For each of seven $\alpha$ values I drew 1,000 landscapes and populations, each with a start and 64 independent two-vote agendas. The seeds were paired across $\alpha$. For each agenda I evaluated every first choice followed by the best available final choice. I compared the original profile calculation to the reduced pairwise model voter by voter on one ballot per landscape.

![Three diagnostics for the split NK model](../results/nk-diagnostics.png)

| $\alpha$ | Different favorites | Score misses the reachable best | A Pareto-efficient first move can beat Score |
|---:|---:|---:|---:|
| 0 | 0% | 4.63% | 0% |
| 0.25 | 30.00% | 3.71% | 0.55% |
| 0.50 | 54.90% | 2.58% | 0.76% |
| 0.75 | 74.05% | 1.35% | 0.55% |
| 1 | 86.68% | 0% | 0% |

“Different favorites” means at least two voters have different first choices. A Pareto-efficient proposal has no alternative that would improve at least one person's utility without hurting anyone else. Here individual ties occur with probability zero. The last two columns allow the evaluator to see the second agenda. **The last column measures an opportunity, not an achieved gain.** At $\alpha=0.5$ the estimate is $0.7625\%$ with a standard error of $0.0403$ percentage points across landscapes. The average available improvement over all agendas is 0.00428 fitness units. The effect is small over two votes. This experiment does not estimate the paper's long-run rankings.

The endpoint zeros follow analytically. At $\alpha=0$, every citizen's utility is a common function of the policies plus a personal constant. At $K=1,\alpha=1$ each table reads at most one policy, so every utility is additive in the policies. Score then sets each visited policy to its mean-optimal value. There can be abundant disagreement and no improvement over Score. At intermediate settings both phenomena can occur on the same agenda. The highest point of the measured curve does not establish an exact maximizing $\alpha$.

This also identifies a limitation of treating $\alpha$ as a one-dimensional complexity measure. At $K=1$ it simultaneously creates voter heterogeneity and removes interactions between policies. Vary the two independently in a companion model.

## The smallest useful family

I would start with binary policy packages and individual utilities

$$
u_i(s)=b_i+\sum_j h_{ij}s_j+\sum_{j<k}J_{ijk}s_js_k,\qquad s_j\in\{-1,+1\}.
$$

The $h$ terms describe persistent individual stakes. The $J$ terms describe how a policy changes the effects of another. A common component plus voter-specific deviations permits aligned interests, conflicts over single policies, and conflicts over how policies fit together. Grouped traits can induce correlated deviations.

This form follows exactly if changing a third policy never changes the interaction between a given pair. It is the lowest interaction order that permits interdependence. Every fixed-trait $K=1$ instance in the project belongs to this family. In those instances the pair terms are common to everyone because a two-input table that reads two policies has no remaining input for a trait. Even $K=2$ allows trait-dependent pair effects.

- **Three policies** are minimal if a ballot can edit two binary policies and must leave something outside it. Two policies suffice for single-bit ballots.
- **Two votes** are minimal for a decision today to change a later opportunity.
- **Two citizens** suffice for disagreement. Three are the smallest group that also allows a strict two-against-one majority. The theorems use arbitrary population sizes as specified in the appendix.
- **Four proposals** retain the paper's distinction between choosing a favorite, scoring a ranking and comparing finalists. With two proposals, Borda and Plurality coincide under strict rankings.

Binary choices, an exogenous uniform agenda, sincere reporting and a terminal mean are modeling decisions. No general principle of democracy forces those choices. The [mathematical appendix](voting-axioms.md) shows what additional symmetry and aggregation assumptions select a Gaussian benchmark.

## What counts as a voting rule?

For the first comparison, allow **every probability distribution over the four proposals conditional on the permitted information**. Require anonymity, symmetry under relabeling of policy bits and their values, invariance to each voter's utility baseline, and current Pareto efficiency. Allow random tie-breaking. Compare rules that know the remaining horizon separately from rules that use the same mapping every time.

A policy package has public structure. The rule may recognize which proposals differ on one issue. Arbitrary permutations that erase that structure define a narrower comparison. The rule receives the current ballot and the model assumptions, never the realized hidden payoffs or future agenda. Separately compare rankings, full cardinal ballots and the proposal means alone. Full ballots can always reproduce the rankings, so a claim that the *best possible* ordinal rule beats the *best possible* cardinal rule would be incoherent under these nested information sets.

These requirements leave out some reasonable institutions. The paper's Approval implementation also observes the incumbent. A general model should admit that information for all competitors in a separate comparison. Sincere reporting is an assumption, so the results do not establish strategyproofness. A version that can recognize time, or an incumbent, or past ballots should always say so.

## What makes the electorate consequential?

The appendix gives an optimal rule over the entire time-aware family for a known two-vote model. It also identifies a weakness in the simplest Gaussian benchmark. Once the mean utilities on the current ballot are known, individual deviations add no information about future **mean** welfare in a fixed known Gaussian environment. They can still restrict which moves are Pareto-efficient.

A small modification changes the answer. Let the strength of interactions be shared and initially uncertain. The same uncertainty affects everyone, just as citizens in the original model share an unknown dependency structure. Now the spread of opinions helps infer which environment they inhabit. Two example electorates have **the same four means, identical rankings for every voter and the same Pareto set**. The optimal first decision reverses. In a simulation of 250,000 random electorates the unrestricted rule using full ballots differed from the optimal means-only rule in 3.99% of first votes. The expected gain estimated from conditional values was 0.00169 welfare units. The corresponding direct simulation estimate was 0.00175 with standard error 0.00063. This is evidence for the existence of a mechanism, with modest consequences in this calibration.

The key empirical test in the larger NK model is whether observable disagreement predicts continuation gains **within** a given $K,\alpha$ cell after controlling for the four current means. A rule that only infers which experimental cell was sampled would be a much weaker discovery.

## A research standard worth defending

Use the three-policy model for proofs, the original split NK model for larger tests, and an interpretable domain for external validation. A practical design would sample two concrete policy tradeoffs and one contextual issue. Elicit the same respondents' ratings of all eight packages. Hold out the four packages on the other side of the contextual issue. Test whether the patterns of disagreement predict welfare changes on the held-out side better than a model using only means. This requires a defensible common utility scale and repeated respondents. A single cross-sectional ranking dataset cannot validate that mechanism.

Before comparing rule winners, specify the estimand and alternatives. I would report terminal mean, discounted flow welfare, the share of people who lose relative to the starting state, and the bottom decile of individual changes. Use a common externally chosen horizon or a random stopping time. In the paper, iterations increase with $K$, so cross-regime comparisons also vary the search budget. A fixed-horizon replication would separate these effects.

This design connects to [multi-issue voting](https://www.sciencedirect.com/science/article/pii/S0165489608001261), [dynamic social choice](https://procaccia.info/wp-content/uploads/2020/03/dynamic.pdf), [experimental design in computational social choice](https://www.ijcai.org/proceedings/2024/0881.pdf) and [validation using multiple empirical patterns](https://onlinelibrary.wiley.com/doi/full/10.1111/brv.12729). The criteria here are a research proposal. Neither the simulations nor the literature check establish external validity or priority.

### Supporting material

[Proofs and replication instructions](voting-axioms.md) · [Original constructed example](tensor-voting.md) · [NK data](../results/nk_k1.csv) · [Constructed experiment](../results/constructed.csv) · [Gaussian experiment](../results/gaussian.csv) · [Uncertain interaction experiment](../results/electorate.csv)
