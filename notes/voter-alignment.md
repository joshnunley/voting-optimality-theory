# When sincere preferences and welfare diverge

An extension to the [model criteria](voting-model.md). The [earlier proofs](voting-axioms.md) assume voters know their payoffs exactly. This note separates the information problem from differences in people's interests.

## The additional criterion

**Voters may differ in how well they anticipate what a policy will do for them.** A testable model should vary this ability separately from the stakes of a policy, the diversity of interests and the ballot format. It should allow genuine disagreement even under perfect understanding, and mistaken agreement even when people have different interests.

Consider a bus service change. A rider may know their work schedule perfectly and misunderstand whether a proposed route will serve it. Another may correctly anticipate a longer commute and still favor the route because it benefits neighbors. Only the first case is a prediction error under this interpretation.

For voter $i$ distinguish the following objects.

| Object | Example |
|---|---|
| Consequence under a specified welfare criterion $U_i(s)$ | The value of the travel time, cost, access and other outcomes the person cares about |
| Forecast $P_i(s)$ | What the voter expects that package to deliver |
| Preference over packages | How the person evaluates forecasts, uncertainty, other people's welfare and values |
| Ballot | The ranking, score or approval permitted by the institution |

Begin with sincere reports of forecasts, with values held fixed. Treat strategic reporting, altruism and uncertainty about one's values as separate experiments. Define welfare before generating votes. Neither losing an election nor disagreeing with the mean is evidence of poor judgment. The distinction between what drives decisions and what people experience has a related precedent in [Kahneman, Wakker and Sarin](https://personal.eur.nl/wakker/pdfspubld/97.1kwsqje.pdf). Here the welfare metric is an explicit modeling choice.

### A control that prevents a misleading conclusion

Suppose the reported cardinal differences satisfy, for each proposal relative to a common baseline,

$$
\mathbb E[U_i(a)-U_i(b)\mid \text{all available reports}]
=P_i(a)-P_i(b).
$$

Then summing reports maximizes conditional expected **immediate** mean welfare, even if some voters have much higher residual uncertainty. Sum the equality over citizens. Calibration conditional only on one's own forecast need not suffice if others know something relevant. This control explains why ability differences alone do not justify unequal voting weights.

## A direct extension of the split NK model

Keep the actual common landscape $F$, policies $s$, and fixed true traits $t_i$. A voter forecasts using a proxy $\tilde t_i$ for how the policy applies to them. The proxy represents the applicability of a policy to circumstances. Someone can know their own circumstances and still select the wrong reference case.

For each trait independently, retain the true bit with probability $r_i$ and otherwise draw a fresh fair bit. Hold the resulting proxy fixed throughout the run. The chance that a bit matches is $(1+r_i)/2$. Thus $r_i$ is a correlation in signed coding, not a percentage of correct predictions. Use

$$
U_i(s)=F(s,t_i),\qquad P_i(s)=F(s,\tilde t_i).
$$

The rule sees the permitted representation of $P_i$ and the simulation evaluates $U_i$. The published setup is recovered at $r_i=1$. At $r_i=0$ a voter still knows every policy effect common to all citizens. This is a model of a persistently mistaken point forecast. A voter who recognizes their uncertainty could instead average over plausible circumstances.

### An exact result for any number of elections

Assume independent uniform true traits, independent noise, and a fixed list of abilities assigned by a random permutation independently of the landscape and start. Voters are retained even if proxy traits repeat. A fixed rule may use ballot history, the incumbent, an exogenous agenda and independent randomization. It does not see the abilities or get feedback from actual welfare. Use the same rule and information in all populations.

Expand $F$ in policy and trait Walsh products,

$$
F(s,t)=\sum_{A,B}c_{AB}\chi_A(s)\chi_B(t),\qquad
\chi_A(s)=\prod_{j\in A}s_j.
$$

**Theorem.** For every such rule the expected gain in actual mean welfare has the form

$$
\mathbb E[W(s_T)-W(s_0)]=\sum_{b=0}^{K} C_b\,m_b,\qquad
m_b=\frac1M\sum_i r_i^b,\quad m_0=1.
$$

The $C_b$ depend on the model, rule and horizon but are independent of the ability list.

**Proof.** Every proxy string is uniform at every reliability. Even the complete proxy population reveals nothing about the assigned abilities. By symmetry the conditional law of a true bit given its proxy is the same channel in reverse. In signed coding each bit has conditional expectation $r_i\tilde t_{ij}$. Independence gives a factor $r_i^{|B|}$ for a trait product. This is the standard [Boolean noise operator](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=55).

Condition on the landscape, proxy population, agenda, start and all rule randomness. The realized policy path is then fixed. Averaging over the hidden assignment replaces $r_i^{|B|}$ by $m_{|B|}$. Explicitly, the conditional coefficient at order $b$ is

$$
C_b^*=\sum_{A\ne\emptyset,\ |B|=b}c_{AB}
\big(\chi_A(s_T)-\chi_A(s_0)\big)\frac1M\sum_i\chi_B(\tilde t_i).
$$

A table reads at most $K+1$ inputs. Policy-independent terms cancel in the gain, so each surviving term reads at most $K$ traits. Taking expectations gives $C_b=\mathbb E C_b^*$. The same argument applies to a fixed weighted sum of gains along the path.

- At $K=1$ only the mean reliability can matter for expected mean gain. The entire ranking by that criterion is invariant to redistributing reliability at fixed mean.
- At $K=2$ the extra parameter is $m_2=\bar r^2+\operatorname{Var}(r)$ with population variance. At a fixed mean the performance difference of any two fixed rules is affine in the variance. It can cross zero at most once unless identically zero. The coefficient may vanish on a particular dependency graph.
- The theorem concerns averages. The expected gain of an ability group at level $r$ is $\sum_b C_b r^b$ under random assignment. Subgroups can experience different outcomes even when the overall mean is unchanged.

A key limitation is also an identification result. The whole sequence of reported preferences has the same distribution for every ability list under these assumptions. Estimating accuracy from votes alone is impossible here. Observed consequences, external forecasts or structural assumptions linking ability to other data are needed.

### Simulation using the original NK generator

The experiment uses 25 shared and 25 trait bits, 100 voters, 20 actual two-bit elections, $\alpha=0.5$ and 600 paired draws per $K$. Compare an electorate with uniform $r=0.5$ to equal numbers at $0.2$ and $0.8$. The two have the same mean. The values are changes in mean fitness from the initial state. The first difference averages analytically over hidden traits and group assignment conditional on each draw. Direct simulation samples the hidden traits. Parentheses give standard errors across landscapes.

| $K$ | Rule | Mixed minus uniform, conditional | Direct simulation | Higher minus lower group gain in mixed electorate, conditional |
|---:|---|---:|---:|---:|
| 1 | Score | 0 | −0.0024 (0.0058) | 0.0143 (0.0047) |
| 1 | Borda | 0 | −0.0045 (0.0056) | 0.0474 (0.0047) |
| 2 | Score | 0.00164 (0.00046) | −0.0007 (0.0107) | 0.0724 (0.0076) |
| 2 | Borda | 0.00152 (0.00047) | 0.0027 (0.0105) | 0.0956 (0.0078) |
| 4 | Score | 0.00826 (0.00112) | 0.0092 (0.0145) | 0.1120 (0.0097) |
| 4 | Borda | 0.00853 (0.00114) | 0.0017 (0.0145) | 0.1151 (0.0099) |

The largest absolute conditional discrepancy at $K=1$ was below $8\times10^{-15}$. The direct simulations alone are too noisy to resolve the small mean effects. In this calibration Score led Borda on mean gain throughout. At $K=1$ Borda had a larger group gap even though redistributing reliability did not change either rule's overall mean. The sign of a group gap is not guaranteed by the theorem.

The checker uses the original fitness tables, dependency generator, population initializer and vote functions. It computes ballots from the affected tables only and checks these differences against the original implementation on every vote of the first three draws per setting. Drawing proxies first and then latent true traits is exact for this symmetric channel. The code keeps citizen identities fixed and allows duplicate traits.

## A second model for differences in issue expertise

In the proxy model someone can understand a law but misjudge its relevance to them. A different mechanism is misunderstanding the policy itself. Let each voter independently grasp issue $j$ with probability $q_{ij}$ and keep that understanding throughout a run. Suppose a payoff term involving issues $S$ is understood if all its issues are understood. Otherwise the voter substitutes an independent plausible effect drawn from the same prior. Use independent centered payoff coefficients across voters and modes. Sincere voters act on these point estimates. This is a second benchmark, not a claim about shared NK tables.

Given anonymous random assignment of a known set of expertise profiles, even complete perceived coefficients reveal nothing about who understood what. The posterior mean of a true coefficient is the perceived coefficient multiplied by $M^{-1}\sum_i\prod_{j\in S}q_{ij}$. Indeed, conditional on misunderstanding, the unseen true coefficient has mean zero. The likelihood of the perceived table is the same for each understanding mask, so the posterior probability of understanding a term equals its prior probability.

For one election over two issues let the mean reported table be $a x+b y+cxy$ up to a constant. The optimal anonymous cardinal rule for expected immediate mean welfare maximizes

$$
\overline{q_x}\,a x + \overline{q_y}\,b y + \overline{q_xq_y}\,cxy.
$$

This is optimal among all mappings from the observed table of individual reports to a lottery over outcomes under these assumptions. If current reported Pareto efficiency is required, maximize over the undominated set. Actual Pareto efficiency cannot generally be checked from reports. No voter gets extra weight. The interaction receives its own weight because understanding both issues is a different event.

**An example where the winner switches.** Two voters report coefficient triples $(1.2,1.5,-1)$ and $(1.2,-0.5,-1)$. Their favorite packages are respectively $++$ and $+-$. Consider two possible populations.

| Expertise profiles | Mean on each issue | Mean probability of grasping both | Expected payoff of $++$ | Expected payoff of $+-$ |
|---|---:|---:|---:|---:|
| $(0.8,0.2),(0.2,0.8)$ | 0.5 | 0.16 | **0.69** | 0.51 |
| $(0.8,0.8),(0.2,0.2)$ | 0.5 | 0.34 | 0.51 | **0.69** |

Every ballot and the distribution of expertise on each individual issue are identical across cases. The optimal decision changes with who understands both issues. The rule needs population-level information on that overlap from outside the ballots.

In 250,000 single-election trials per setting with four voters, two copies of each profile and independent standard normal true coefficients and guesses, the optimal rule differed from raw Score in 16.58% of trials with specialists and 5.64% when expertise was concentrated. The simulated gains were 0.0173 and 0.0025 welfare units respectively. With perfect understanding it coincided with Score in every trial. A separate five-vote check in the CSV evaluates fixed Borda and Score paths. The single-election maximization is not a dynamic optimality claim.

## What to test next

Keep distinct controls for perfect information, uncertainty recognized by the voter, unrecognized prediction errors and shared sources of error. Separately vary whether citizens learn from outcomes and whether uncertainty is correlated with who bears the largest consequences. These changes break assumptions behind the exact formulas. Measure forecast error on policy contrasts, preference reversals weighted by the individual's actual stakes, and realized gains by group. Keep reliability hidden from voting methods unless the information is independently available.

### Reproduce

~~~sh
python3 -B checks/check_trait_alignment.py --uroc "../voting-optimization/src/UROC"
python3 -B checks/check_alignment.py
~~~

[Original NK experiment](../checks/check_trait_alignment.py) · [NK data](../results/trait-alignment.csv) · [Issue expertise experiment](../checks/check_alignment.py) · [Expertise data](../results/alignment.csv)
