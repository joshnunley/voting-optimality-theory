# Optimal ordinal voting over pairs of binary policies

A companion proof to [general optimality under uncertainty](general-optimality.md). The aim is to optimize over every admissible way of using the rankings, rather than preselect a list of named methods. The conclusions below apply to an additive benchmark. Interacting random NK landscapes require additional arguments.

## The result in one sentence

When a voter ranks the four assignments of two additive issues, the ranking reveals which of the two stakes is larger. **The optimal weight on that information is a measure of the dispersion of stakes.** When dispersion is unknown there is an exact minimax-regret rule. Past ballots make a different decision possible because they reveal additional comparisons.

## 1. Model and information

There are $M$ voters, $d\ge2$ binary policies with signs $x_j$, and any finite number of votes. Each ballot reassigns two policies, and voters strictly rank all four assignments. The agenda sequence is exogenous and independent of the electorate. It can be fixed or random, even with correlations across time. Interests and forecasts persist. Vote for expected terminal mean welfare.

Let each voter perceive utility $\sum_j X_{ij}x_j$ up to a baseline, with $X_{ij}=\epsilon_{ij}L_{ij}$. Voters are independent draws. The signs are independent fair signs, independent of all magnitudes. Each person's vector of positive magnitudes is exchangeable across issues, has finite mean $\mu>0$ in each coordinate and no ties almost surely. It can be highly dependent within a person.

True effects may differ. The assumption needed for the main results is

$$
\mathbb E[W(x)\mid X]=b(X)+\frac{\lambda}{M}\sum_{ij}X_{ij}x_j,\qquad \lambda>0 .
$$

There is no hidden-outcome feedback. For example, each voter can have a different unobserved probability of correctly grasping an individual effect. Randomly assign these probabilities independently of true effects. On a mistake the voter substitutes a fresh draw from the same independent centered prior. With independent true coefficients, mistakes and proxy draws as in the [alignment model](voter-alignment.md), the displayed condition holds with $\lambda$ equal to mean accuracy. More generally this condition is about calibration after conditioning on the full profile. It need not hold when reliability is visible, correlated with preferences, or systematically different for main effects and interactions.

For now allow **every randomized rule using just the current ranking profile**, the two policy labels, the agenda or time and independent randomization. It has no marker for the incumbent, no previous ballot, no stored choice and no other state signal. This is an anonymous-rule benchmark, but the upper bound even permits voter identities. The optimizer respects anonymity, policy symmetries and reported Pareto efficiency. Section 4 removes the memory restriction.

## 2. Bayes optimality and the precise Borda condition

Choose two distinct issues and put

$$
g=\frac{\mathbb E|L_{i1}-L_{i2}|}{2\mu}.
$$

For independent identically distributed magnitudes this is the population Gini coefficient of absolute issue stakes. With dependence it is the stated normalized within-voter difference, not necessarily the Gini of the marginal distribution. Under the strict assumptions $0<g<1$.

**Theorem 1.** For every population size, policy count, horizon and exogenous agenda, the positional rule with scores from best to worst

$$
\boxed{ \left(1,\ \frac{1+g}{2},\ \frac{1-g}{2},\ 0\right) }
$$

maximizes expected terminal mean welfare over all current-ranking rules. In particular, **Borda is optimal at $g=1/3$**. Among fixed nonconstant positional score vectors, up to a positive affine transformation, the displayed vector is the only one optimal simultaneously for every electorate size. For a single fixed size multiple scores can induce identical decisions.

**Proof.** The top assignment tells us both preferred signs. The runner-up keeps the stronger issue at its preferred sign, identifying which issue is stronger. This exhausts the ranking information in an additive pair. Conditional on this order, the expected larger and smaller magnitudes are the expectations of the maximum and minimum, respectively $\mu(1+g)$ and $\mu(1-g)$.

Writing $P$ and $Q$ for the signed preferred coordinates of the stronger and weaker issues, the expected contribution up to scale is $(1+g)P+(1-g)Q$. Its four values are $2,2g,-2g,-2$. Normalizing to the unit interval gives the displayed rule. The sum maximizes both coordinates separately, and every lottery over four assignments is bounded by its maximum.

Fix a complete agenda. A touched bit's terminal sign is written at its **last occurrence**. At each such occurrence the current-only rule has just the present rankings. Those rankings are independent of the current state, as the other issues add a constant. Neither previous choices nor future agendas supply extra information to this class. Even if the final occurrences are announced, maximizing each coordinate separately meets every upper bound simultaneously. Untouched bits are fixed. Sum across issues and average over agendas. The argument also works for nonnegative weighted sums of interim mean welfare by applying it to every prefix.

For uniqueness, normalize another positional vector as $(1,a,b,0)$. Compare packages $++$ and $-+$, holding the second coordinate positive. For a voter who favors positive on the first coordinate, the four possible score differences are

| First issue | Preferred second sign | Difference |
|---|---|---:|
| Stronger | $+$ | $1-b$ |
| Weaker | $+$ | $1-a$ |
| Stronger | $-$ | $a$ |
| Weaker | $-$ | $b$ |

Reversing only the first preference reverses these differences. The optimal comparison vector has entries proportional to $(1+g,1-g,1+g,1-g)$. If the proposed difference vector is not a positive multiple, some signed linear combination makes the optimal comparison strictly positive and the proposed comparison strictly negative. Indeed two nonparallel linear forms admit such a point, and strict inequalities allow rational approximation. A negative multiple also disagrees, and a zero vector is impossible after normalization. Clear denominators and use opposite first signs for negative counts. Add sufficiently many balanced pairs who both favor the positive second sign and differ only on the first sign. This keeps the two comparisons fixed and makes $++$ the unique welfare optimum. The competitor cannot elect it. Every constructed finite profile has positive probability. Proportionality forces $a+b=1$ and $a/b=(1+g)/(1-g)$, proving the claim.

**Consequences.**

- Uniform $[0,1]$ absolute stakes give $g=1/3$. Exponential stakes give $g=1/2$ and scores $(1,3/4,1/4,0)$.
- Unknown *common* positive calibration factors cancel. For the independent mistake example, changing the spread of hidden competence at a fixed positive mean has no effect on which rule wins.
- In the paper's power family only $p=1$ has its two middle weights sum to one. Thus a fixed $p=0.35$ cannot be universally optimal over all electorate sizes under these assumptions. Its empirical success is a reason to look for departures from this benchmark.
- The conclusion would change if high stakes were better understood. Under a pairwise conditional-mean model with positive expected signed true effects $s\ge w>0$ for the reported stronger and weaker issue, independent of the observed sign pattern and the other voters' reports, the same argument gives $(1,s/(s+w),w/(s+w),0)$. The scalar $g$ then becomes $(s-w)/(s+w)$.

## 3. Minimax regret when dispersion is unknown

Normalize $\lambda\mu=1$, or measure each environment's loss in its own such units. Compare with the best rule having the same ordinal information and knowing $g$. Regret here averages over the randomly drawn electorate before taking the worst case over $g$. It is not a worst-profile distortion ratio.

Every $g\in(0,1)$ is possible, for example by varying $p>0$ in $L=U^p$ for independent uniform $U$ on $[0,1]$, which gives $g=p/(p+2)$. We include 0 and 1 by limits. The distribution of rankings is identical at every dispersion. Even the entire finite history of ranking comparisons has the same law, since only the uniform ordering of magnitudes and the fair signs are observed.

For one touched bit let $\epsilon_i$ be its preferred sign and $\tau_i=+1$ if it is the stronger of the pair, $-1$ otherwise. Define

$$
A=\sum_i\epsilon_i,\qquad B=\sum_i\epsilon_i\tau_i.
$$

The two sums are independent symmetric random walks of length $M$, since $(\epsilon_i,\epsilon_i\tau_i)$ is uniform on four possibilities. The optimal conditional signed total is $A+gB$. Optimal expected welfare per touched bit in the normalized units is

$$
f_M(g)=\frac1M\mathbb E |A+gB|
       =\frac1M\mathbb E\max(|A|,g|B|).
$$

The last equality averages over relative signs. For an unbiased start the expected contribution from untouched bits is zero, and in every case it cancels from regret. Multiply per-bit regret by the expected number of touched bits. For $T$ independent uniform pairs that number is $d[1-(1-2/d)^T]$.

**Theorem 2.** The least worst-case regret per touched bit is exactly

$$
D_M=\max_{0\le g\le1}\left[(1-g)f_M(0)+gf_M(1)-f_M(g)\right].
$$

Use the weights of Theorem 1 with a maximizing $g_*$ and the following tie rule. Where a bit has $A+g_*B=0$, follow the sign of $B$ with probability $t$ and its opposite otherwise. If $A=B=0$, toss a fair coin. Use the same convention on both bits. For a corner with $g_*=0$ take the positive-side limit. The mixing probability is

$$
t=\frac{f_M(1)-f_M(0)-f'_{M,-}(g_*)}
{f'_{M,+}(g_*)-f'_{M,-}(g_*)}
$$

at a genuine kink. On a linear maximizing interval use any interior point. For $M=1$ the favorite always wins.

**Proof.** Each fixed ranking rule has affine expected value in $g$ because its ballot distribution is unchanged and the conditional effects are affine. Its regret is convex, hence worst at an endpoint. An adversary mixing the endpoints with probability $g$ on 1 forces expected regret at least the displayed chord gap. Conversely the two one-sided choices at $g_*$ produce the two supporting lines of slopes $f'_{M,-}$ and $f'_{M,+}$. This follows directly from differentiating the finite sum of absolute values. The maximizing condition puts the chord slope between them. The proposed mixture makes its value line parallel to that chord. Its endpoint regrets both equal the lower bound. Applying it at each vote meets this same bound for every touched bit. This proves minimax optimality among all current-only ranking procedures, including nonpositional ones.

### Numerical values from exact enumeration

Let $p_a=\Pr(|A|=a)$ from the folded binomial distribution. Each breakpoint $u=a/b<1$ carries slope increment $M^{-1}\sum_{a/b=u}p_a p_b b$. Sorting these rational breakpoints gives exact finite results without sampling. “Borda” in the comparison uses fair randomization on ties.

| Voters | Scores up to scale | Probability of taking the higher-$g$ side at a tie | Optimal worst regret | Borda worst regret |
|---:|---|---:|---:|---:|
| 3 | $(3,2,1,0)$ | 0.6667 | 0.04167 | 0.06250 |
| 5 | $(3,2,1,0)$ | 0.6667 | 0.03385 | 0.04688 |
| 25 | $(7,5,2,0)$ | 0.4378 | 0.01429 | 0.02273 |
| 100 | $(15,11,4,0)$ | 0.981606 | 0.006946 | 0.011777 |

For 100 voters the reduction in **worst expected regret** relative to fair-tie Borda is approximately 41.0%. This does not imply a 41% rise in welfare or a win in any given NK simulation. The same weights with a different tie rule need not attain the guarantee. [Full coefficient table](../results/optimality-coefficients.csv)

**Large electorates.** The central limit theorem and bounded second moments imply $\sqrt M f_M(g)\to\sqrt{2/\pi}\sqrt{1+g^2}$. The convergence is uniform on $[0,1]$ because the scaled functions have Lipschitz constants at most $\mathbb E|B|/\sqrt M\le1$. Maximizing the limiting chord gap gives $g/\sqrt{1+g^2}=\sqrt2-1$. Thus all maximizing cutoffs converge to $\sqrt{(\sqrt2-1)/2}\approx0.45509$, and the normalized scores tend to $(1,0.72754,0.27246,0)$.


## 4. The optimum with linked history

Now allow every rule that can associate each voter's rankings across rounds. Symmetry means relabeling people consistently across time. This information is stronger than a stream of unlinked anonymous histograms. Historical ballots can also be used by a trusted aggregator that only releases anonymous totals. The comparison graph is induced by exogenous agendas. All observations are truthful rankings of the persistent perceived additive effects.

For each voter collect the comparisons of absolute stakes into a partial order. The observed preferred sign on an issue stays fixed. Let $p_{ijr}$ be the fraction of total orders extending this partial order in which issue $j$ has increasing rank $r$ for voter $i$. Write $\ell_r=\mathbb E L_{(r)}$ for the expected $r$-th smallest magnitude out of $d$.

**Theorem 3.** At every vote, set each editable bit $j$ to the sign of

$$
\sum_{i=1}^M \epsilon_{ij}\sum_{r=1}^d p_{ijr}\,\ell_r .
$$

This is Bayes optimal among all rules using the linked ordinal history, for every horizon and every exogenous agenda. For independent uniform $[0,1]$ stakes, it suffices to use each issue's expected rank because $\ell_r=r/(d+1)$.

**Proof.** Exchangeability and strict magnitudes make the hidden ordering uniform and independent of the sorted values. Conditioning on the comparisons restricts it to the uniform distribution on their linear extensions. The inner sum is therefore the posterior expected magnitude. Signs carry no additional information about magnitude. Conditional expected welfare again separates by bit. Fix the agenda and apply the last-occurrence argument. Current actions neither affect which comparisons will be seen nor change what those comparisons reveal. Thus no other rule gains by distorting the present decision to obtain information later. These posterior per-voter effects preserve the reported strict order on the current pair, so the optimizer also satisfies reported Pareto efficiency.

**A strict example.** Vote on $(x,z)$ and then $(x,y)$. Assume five voters, uniform $[0,1]$ absolute stakes, and $\lambda=1$. The symbols in the table denote absolute stakes.

| Voters | Preferred sign of $x$ | Comparisons observed |
|---:|:---:|---|
| 2 | $+$ | $z>x>y$ |
| 3 | $-$ | $y>x>z$ |

The current ballot makes the first two voters look stronger on $x$ than the other three. Borda's signed margin is $2\cdot2-3\cdot1=1$, favoring $+$. The history places $x$ second for every voter, with expected magnitude $1/2$. The optimal decision is $-$, for a conditional mean gain of $2(3-2)(1/2)/5=1/5$ on that bit. Take all $y$ signs positive to keep that decision identical. The event has positive probability. By optimality elsewhere the gain is strict in expectation too.

The exact check averages over all compatible comparison patterns and signs for two distinct pairs on three policies. The expected gain over current Borda is approximately 0.006526 for five voters and 0.001316 for 100 voters, in units of uniform $[0,1]$ magnitudes. These are conditional on distinct pairs, not conditional on the example profile. For independent uniform pair draws multiply by $2/3$ because a repeated pair supplies no new comparison.

### Unknown distribution with memory

Normalize the mean magnitude to one and allow any exchangeable, strictly ordered, positive magnitude law. The closure of possible expected order statistics is exactly

$$
0\le\ell_1\le\cdots\le\ell_d,\qquad \sum_r\ell_r=d .
$$

To realize a strictly ordered vector, draw a uniform permutation of its entries. Limits give the boundary. Define $v^k$ to have its last $k$ entries equal to $d/k$ and the rest zero. Every $\ell$ is a mixture of these $d$ vectors with weights $k(\ell_{d-k+1}-\ell_{d-k})/d$, where $\ell_0=0$.

The full ordinal history has a common distribution across all these priors, and every fixed procedure's expected value is linear in $\ell$. Its worst regret is therefore attained as a limit at one of these $d$ cases. If $V(\ell)$ is the known-law optimum given by Theorem 3, the exact minimax regret with memory is

$$
\max_{\alpha\in\Delta_d}
\left[\sum_{k=1}^d\alpha_k V(v^k)-V\left(\sum_{k=1}^d\alpha_k v^k\right)\right].
$$

This follows from [the minimax theorem in the companion note](general-optimality.md). A robust rule can be chosen among mixtures of at most $d$ optimizers for the least favorable mean vector. Ties must be allocated to satisfy the worst-regret bound at all $d$ vertices. This reduces an infinite family of distributions to finitely many tests. Computing the linear-extension probabilities or enumerating histories can still be expensive. For independent rather than exchangeable magnitudes, the same finite test gives an upper bound without a separate attainability proof for those vertices.

## 5. What survives interaction terms?

Theorems 1 and 3 only need the conditional mean of the true welfare *given the full perceived effects* to be additive. Realized interactions that average to zero given those effects are allowed. They do not cover general context-dependent rankings.

There is a quantitative extension when the ordinal observation process remains additive. Suppose instead

$$
\mathbb E[W(s)\mid X]=b(X)+\frac{\lambda}{M}\sum_{i,j} X_{ij}s_j+R_X(s).
$$

An optimizer from the appropriate additive theorem has regret at most $\mathbb E[\max_s R_X(s)-\min_s R_X(s)]$ in its information class. Compare it and a true optimizer on the same exogenous draws. Its additive advantage is nonnegative in expectation, and the residual advantage of the other rule is bounded by the range. One may restrict the range to the reachable subcube for that agenda. For a Walsh expansion the range is at most twice the sum of absolute nonconstant coefficients. No such bound on welfare alone controls changes to the *information* provided by rankings.

These arguments relate to [Boutilier et al. on welfare-optimal scoring from rankings](https://www.cs.toronto.edu/~cebly/Papers/Boutilier_etAl_CHLPS.pdf) and [Lang and Xia on sequential voting](https://www.sciencedirect.com/science/article/pii/S0165489608001261). The calculation here uses eight possible strict rankings induced by a two-bit additive ballot, unequal issue stakes, repeated edits and a specific regret criterion. It does not claim priority or prove optimality in arbitrary elections.

### Reproduce

Run `python3 -B checks/verify_optimality.py` to rebuild the table, check the posterior score identity against every profile up to four voters at four dispersion levels, verify both endpoint regrets against the dual lower bound and recompute the memory examples. For 100 voters the code independently sums both rules' endpoint losses over all 10,201 signed margin pairs. The program uses exact rational arithmetic before reporting decimals. [Source](../checks/verify_optimality.py) · [Results](../results/optimality-coefficients.csv)
