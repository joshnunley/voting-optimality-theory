# Which voting rules are optimal under uncertainty?

Research draft • Direct democracy • Expected mean welfare

The strongest statements here answer three different questions. Can greedy voting always reach the best feasible package? Which ballot rule maximizes expected welfare given limited information? How much is lost when voter accuracy cannot be inferred? Changing the information available to the rule changes the answer.

| Setting | Proven result | Main restriction |
|---|---|---|
| Arbitrary interactions, any number of policies and votes | Score is optimal on every agenda exactly when all pairs of greedy updates commute | Accurate utilities, unique outcomes, complete edits of a block |
| Split NK, hidden forecasting accuracy | Optimal decisions depend on at most the first $K$ accuracy moments. A minimax rule can be obtained from a least favorable mixture of at most $K+1$ populations | Uniform independent traits, hidden random assignment, no actual-welfare feedback |
| Matched policy and trait bits | A blend of the reported mean and a population estimate is optimal even against history-aware rules | Additive policy effects, specified prior |
| Four ranked packages, any number of votes | Optimal positional weights depend on within-person stake dispersion, the Gini coefficient for independent identically distributed stakes. This rule is optimal against all current-ranking rules | Additive perceived stakes, exchangeability, independent fair signs and proportional calibration |
| 100 voters, unknown dispersion of stakes | The minimax-regret scores are proportional to $(15,11,4,0)$ with the tie rule in the [ordinal proof](ordinal-optimality.md) | Same ordinal benchmark, normalized expected stakes, current rankings only |

The [ordinal proof](ordinal-optimality.md) includes the exact computation, a memory extension and the limits of Borda. The [model criteria](voting-model.md) and [alignment model](voter-alignment.md) describe the research motivation. The results below are derivations with finite checks, not a claim of publication priority.

## 1. A complete test for greedy optimality

Let policy states be any finite product $X=\prod_j X_j$. An agenda item $A$ permits every reassignment on the coordinates in $A$ while fixing the rest. The same menu of blocks is available in every state. The electorate has a fixed mean welfare function $W$ on $X$. Under accurate cardinal ballots Score applies the map

$$
P_A x=\arg\max_{y:\ y_{-A}=x_{-A}} W(y).
$$

For the equivalence assume $W$ has distinct values. A common strict tie refinement also works if optimality is judged by that refinement.

**Theorem 1.** These conditions are equivalent.

1. From every start, on every finite agenda, Score achieves the highest terminal welfare reachable by anyone, even a planner told the future agenda.
2. This holds on every two-vote agenda.
3. For every pair of available blocks, $P_A P_B=P_B P_A$ as maps.

**Proof.** First, 1 implies 2. In either order of two votes, the reachable set consists of all assignments on $A\cup B$ with the other coordinates held fixed. Its unique maximum is the same in both orders, proving 3.

Conversely, let $P$ be the composition for an entire agenda. Each $P_A$ is idempotent, so commutation gives $P P_A=P$ for every block present. If two inputs differ only on $A$ then $P_A$ sends them to the same point, hence $P$ does too. Consequently $P$ is constant on the entire reachable set. It fixes the best point of that set because each individual step fixes it. This proves 1. The sufficiency proof only needs single-valued, welfare-maximizing, block-constant maps. Without uniqueness, equal welfare need not mean equal output states, so necessity can fail.

This generalizes the [two-bit test](voting-axioms.md) to unequal, nested or overlapping blocks and nonbinary choices. It requires no NK representation, prior, uniform schedule or limit on interaction order. Failure gives a particular agenda on which a better feasible sequence exists. A rule lacking foresight might still be optimal in expectation.

**A test using individual decisions.** Equivalently, for all $A,B$, the decisions on $A\setminus B$ made by $P_A$ must be insensitive to every change of the starting values on $B$. Necessity follows by moving $P_B$ first. For sufficiency take the best point $y$ reachable on $A\cup B$. The decisions on $A\setminus B$ from $x$ must agree with those from $y$ because $P_A$ ignores the old values on $A$ and these particular decisions also ignore $B$. As $P_A y=y$, the remaining edit on $B$ can now attain $y$. Thus the two-vote test passes.

In particular, suppose for any distinct $i,k$ some available block contains $k$ and excludes $i$. This holds for all blocks of one fixed size strictly between zero and the total number of coordinates. Each decision on $i$ must then ignore every external $k$. Every block must always write the corresponding part of a single fixed target, the global maximizer. A single observed reversal of such a decision as the external context changes disproves the universal guarantee.

## 2. The optimal policy for a known environment law

Fix any finite horizon and finite feasible actions. At a history $h$ the rule observes the permitted reports, public agenda and any other permitted data. It knows a joint law of true effects, reports, agendas and updates. Assume integrable payoffs. Put $C(h)$ equal to the set of choices allowed by the voting axioms. This can, for example, require current reported Pareto efficiency. Work with full recall of the permitted data.

For terminal welfare define $V_{T+1}(h)=\mathbb E[W(s_T)\mid h]$ after the last action, and recursively

$$
Q_t(h,a)=\mathbb E[V_{t+1}(H_{t+1})\mid h,\ \text{implement }a],\qquad
V_t(h)=\max_{a\in C(h)}Q_t(h,a).
$$

The action is set by the rule. Its selection supplies no extra evidence about the hidden environment. The expectations use the law induced by that intervention. Add expected current rewards for a flow welfare objective.

**Theorem 2.** A rule is optimal exactly when it assigns probability one to the maximizing actions at almost every reached history. Its regret from the start is exactly

$$
V^*-V^\pi=\mathbb E_\pi\sum_{t=1}^T
\big[V_t(H_t)-Q_t(H_t,A_t)\big].
$$

**Proof.** Substitute the conditional expectation for each $Q_t$ and telescope. Every summand is nonnegative. A maximizing rule achieves zero and a positive expected loss at any reached stage prevents optimality. Under invariant laws and equivariant constraints, uniform randomization over maximizers respects the matching voter and policy symmetries. This is standard backward induction. It does not solve the extra restriction that the very same memoryless map must be used in every round.

### A restriction on what an optimal rule needs to score

Suppose there is no feedback about realized welfare. The next agenda $B$ is exogenous. The next ballot depends on the environment and on the policies outside $B$. Everything inside $B$ can be overwritten. Subsequent opportunities depend on the past only via the environment, information already held and the new state. There is no incumbent-dependent restriction, switching cost, additional observation of a chosen outcome or interim reward.

For any nonfinal vote on $A$ the optimal continuation score can be written

$$
Q_t(h,a)=\sum_B p(B\mid h)\,g_{h,B}(a_{A\setminus B}).
$$

Indeed, conditional on $B$, two first choices differing only on $A\cap B$ give identical next ballots and feasible successors. Any continuation for one can be reproduced for the other by remembering the corresponding hypothetical choice. Neither action changes the posterior on the hidden environment before seeing the next ballot.

For binary policies take the Walsh coefficient of a nonempty $S\subseteq A$. Summation over a single coordinate in $S\cap B$ cancels that term. If terminal welfare is confined to a common interval of length $L$ then

$$
|\widehat Q_t(S)|\le \tfrac L2\,\Pr(B\cap S=\varnothing\mid h).
$$

For a uniform block of $v$ out of $d$ this probability is $\binom{d-|S|}{v}/\binom{d}{v}$. In particular, if every next vote reopens all but at most one of the current decisions, **the optimal continuation score is additive on the current ballot for every nonfinal vote**, even if true welfare contains arbitrarily high interactions. Feasibility constraints can still couple the choices. On a two-bit ballot with both bits sometimes left untouched, the interaction need not vanish.

## 3. Unknown reliability in the actual split NK model

Write the common fitness function as

$$
F(s,t)=\sum_{A,B} c_{AB}\chi_A(s)\chi_B(t),\qquad
\chi_D(x)=\prod_{j\in D} x_j
$$

in signed binary coding. Draw independent fair true traits. Voter $i$ retains each trait bit independently with probability $r_i\in[0,1]$, otherwise replacing it with a fresh fair draw. They use this fixed proxy $\tilde t_i$ to forecast utility throughout. Assign the ability list by a hidden uniform permutation. Keep every citizen. The landscape, initial state and any exogenous randomness are independent of this assignment and the traits. Rules can condition on ballots, past actions and other allowed data generated from proxies, with no access to actual consequences or the assignment. Feasibility must also be defined from permitted information.

Let $L$ be the greatest number of trait bits in any nonzero term involving at least one policy, or any uniform upper bound on that number. In split NK, $L\le K$ because each table has $K+1$ inputs. Set $m_0=1$ and $m_b=M^{-1}\sum_i r_i^b$. The objective is actual mean gain from the starting state.

**Theorem 3.** Each fixed procedure has a coefficient vector $c^\pi$ independent of the population reliability list, with value

$$
J_\pi(m)=c^\pi_0+\sum_{b=1}^L c^\pi_b m_b .
$$

Hence matching these moments preserves the values of **all** procedures simultaneously, every optimal procedure, and the optimum over any common class. This holds for arbitrary horizon, history, endogenous choices of future blocks based on observable data, and fixed weighted sums of welfare gains. The optimized value $v(m)=\sup_\pi J_\pi(m)$ is convex. For any given procedure the set of moments on which it is optimal is the intersection of linear half-spaces with the feasible moment set.

**Proof.** For every list, the proxy population consists of independent uniform strings. On a common sample of the landscape, proxies and public and private random seeds, any fixed procedure follows the same path. In reverse, conditioning on a proxy gives $\mathbb E[\chi_B(t_i)\mid\tilde t_i,r_i]=r_i^{|B|}\chi_B(\tilde t_i)$ by independence. The assignment remains a uniform permutation. Averaging over it gives the following conditional welfare gain on a given trajectory

$$
\sum_{b=0}^L m_b
\sum_{\substack{A\ne\varnothing\\|B|=b}}
c_{AB}\,[\chi_A(s_T)-\chi_A(s_0)]\,\overline{\chi_B(\tilde t)} .
$$

The bar averages citizens. Take expectations. The remaining assertions follow from maximizing affine functions. A procedure tuned to one list is still one possible map when deployed on another list. With only $M$ voters, the first $M$ power sums also determine the unordered list by Newton's identities, so the information needed is at most $\min(L,M)$ moments even if the affine expression retains more terms.

**More general channels.** The same factorization works with biased or nonbinary traits and with correlated mistakes within a person, provided the observed proxy distribution stays fixed and conditional expectation from true to proxy functions acts diagonally in a common basis. Replace $m_b$ by the population averages of the eigenvalues on the active modes. If the reverse channels are not diagonal but lie in a finite-dimensional linear span, expand them in a basis of operators instead. The proof only uses linearity of conditional expectation, common observable law and hidden exchangeable assignment. If ability can be learned from reports, this proof generally fails.

### A uniform bound on what tuning reliability can buy

Let $\pi'$ be optimal for $m'$ and deploy it at $m$. Under the same assumptions,

$$
0\le v(m)-J_{\pi'}(m)
\le \frac{2}{\sqrt M}\,
\mathbb E_F\sum_{A\ne\varnothing,B\ne\varnothing}
|c_{AB}|\,|m_{|B|}-m'_{|B|}|.
$$

To prove this, compare an optimizer at $m$ with $\pi'$ on the same exogenous draws. Their difference at $m'$ is nonpositive. In the change of that difference, the starting state cancels, the two terminal characters differ by at most two and the empirical mean of each nonconstant trait character has second moment $1/M$. Take absolute values and use Cauchy–Schwarz. The argument is uniform over all procedures and remains valid with suprema and an arbitrarily small optimization error. No factor grows with the number of votes. The bound can be loose on large landscapes and the $M^{-1/2}$ statement holds with fixed integrable spectral mass.

### Equity needs more information

For the expected variance across citizens of their individual gains, a sufficient list is $m_1,\ldots,m_{2L}$. Expand a squared gain. On the same citizen, two trait characters multiply to the character on the symmetric difference, of order at most $2L$. On distinct citizens, average the product of reliability powers over assignment without replacement to get

$$
\mathbb E[r_i^a r_j^b]=\frac{M m_a m_b-m_{a+b}}{M-1}\quad (i\ne j).
$$

Expanding the variance proves the claim for $M\ge2$. The dependence is generally nonlinear in the moments. For the paper's variance of fitness **levels**, subtract the initial variance when optimizing. Pure trait terms multiplied by policy terms can require orders up to $2K+1$ because a pure trait term can involve $K+1$ traits. The mean-welfare robustness statements below do not automatically extend to nonlinear objectives.


## 4. A rule that protects against unknown accuracy

Regret compares a rule with a designer who knows the distribution of accuracy but still sees only the same admissible election information. This differs from comparing with a planner who can see the future agenda or actual individual outcomes.

Let $\Theta$ be a compact set of possible moment vectors, of affine dimension $p$. Permit randomization once at the beginning over procedures. Use a compact convex set of achievable coefficient vectors. This holds for finite observation and action trees with randomized full-recall policies. An extension to continuous reports is given below. A convexified class of stationary procedures permits drawing one rule for the entire run. Requiring independent identical lotteries on every visit is a different restriction.

**Theorem 4.** The smallest worst-case regret has the exact dual form

$$
\boxed{\displaystyle
R^*=\min_\pi\max_{m\in\Theta}\{v(m)-J_\pi(m)\}
=\max_\nu\left\{\int v(m)\,d\nu(m)-v\left(\int m\,d\nu(m)\right)\right\}.}
$$

Here $\nu$ ranges over probability laws on $\Theta$, and $v$ on the convex hull is defined by the same optimization over affine functions. A least favorable law can be chosen on **at most $p+1$ populations**. A robust rule must be optimal at its barycenter. To certify a proposed rule one must also verify that no population exceeds the displayed regret. An arbitrary optimizer at the barycenter need not be robust.

**Proof.** Take the convex hull of the graph $(m,v(m))$ in affine dimension at most $p+1$. Replacing the adversary's pure choices by this hull does not change the maximum against a fixed procedure. The payoff $z-J_\pi(m)$ is affine in both players' vectors. The finite-dimensional minimax theorem interchanges their extrema. For a fixed mixture the best response maximizes $J_\pi$ at the barycenter, giving the formula. At a maximizing point, increasing $z$ with fixed $m$ is impossible. If the graph hull has full dimension, the point is on a supporting face of dimension at most $p$. If it has lower dimension, the whole hull has dimension at most $p$. Carathéodory's theorem on that face yields at most $p+1$ graph points. The saddle inequalities prove the certificate.

Conversely a robust coefficient vector lies on an exposed optimizing face at the barycenter. The effective coefficient space consists of affine functions of $p$ variables, hence dimension at most $p+1$. When the class is the convex hull of a compact collection of base procedures, the same face argument gives a mixture of at most $p+1$ such procedures. In the finite unrestricted tree these can be deterministic contingent plans. If anonymity is required, symmetrize the plans under the model symmetries. A deterministic anonymous tie-break need not exist.

**Continuous reports.** For finite actions, finite horizon, a common exogenous probability space for potential observations, full recall and integrable coefficient payoffs, compactness also follows from realization probabilities. For each action prefix keep a bounded function of the potential observation history on that prefix giving the probability mass sent down it. The root mass is one. Child masses are nonnegative, sum to their parent, use only information available before the child action and vanish for infeasible actions. These constraints are weak-star closed in a finite product of unit balls of $L^\infty$. In particular measurability in a sub-sigma-field is the fixed-point condition for conditional expectation, which is weak-star continuous by duality with $L^1$. Banach–Alaoglu gives compactness. Dividing child by parent recovers the behavioral policy where the parent is positive, and arbitrary admissible actions suffice elsewhere. Integration of the terminal masses against integrable payoffs is weak-star continuous. This argument requires full recall, including past actions. For other nonclosed policy classes the optimal value over the closed convex hull is an infimum that can be approached by finite mixtures.

### With no information about accuracy, a one-dimensional test is exact

**Corollary.** Allow all reliability lists in $[0,1]^M$. For every procedure, the worst regret is attained by a population with **identical** accuracy for every voter. This holds for arbitrary $K$, any finite horizon and any common class, even without randomization. It holds when the comparator can use the full distribution to select its rule.

**Proof.** Write $u(r)=(r,r^2,\ldots,r^L)$ for the moment vector when all voters have accuracy $r$, and $D_\pi(m)=v(m)-J_\pi(m)$. Theorem 3 makes $D_\pi$ convex. Hence

$$
D_\pi\left(\frac1M\sum_i u(r_i)\right)
\le \frac1M\sum_i D_\pi(u(r_i))
\le \max_{0\le r\le1}D_\pi(u(r)).
$$

The reverse inequality for the worst case follows because every homogeneous list is feasible. The same reasoning applies to any common allowed set of individual accuracies, using a supremum when necessary. By Theorem 4 a least favorable mixture can use at most $L+1$ homogeneous populations. Its barycenter can represent a heterogeneous population or a moment vector unattainable by a list of exactly $M$ citizens.

The result gives a simulation strategy. With the hidden assignment and fixed proxy model, draw the proxies and run a rule once per landscape, then retain the $L+1$ spectral sums from Theorem 3. These give an unbiased estimated value polynomial for every homogeneous accuracy simultaneously. They also give values on arbitrary lists by averaging those polynomials over the individual accuracies. Taking an optimum over noisy estimates can introduce selection bias, so separate evaluation runs are still useful.

**A finite accuracy grid with a certified discretization error.** Let

$$
C=\frac{2}{\sqrt M}\,\mathbb E_F
\sum_{A\ne\varnothing,\ |B|\ge 2}|B|(|B|-1)|c_{AB}|.
$$

On a grid including 0 and 1 with largest spacing $\delta$, the true worst regret exceeds the largest true grid regret by at most $C\delta^2/8$. For each fixed challenger $\sigma$, the polynomial $J_\sigma(u(r))-J_\pi(u(r))$ has second derivative bounded in magnitude by $C$, by the same common-draw estimate as in Section 3. Its deviation from its chord on one grid interval is at most $C\delta^2/8$ by linear interpolation. Take the supremum over challengers after applying this bound. This works even at kinks of the optimal value. A grid minimax solution thus has at most that much excess worst regret. This bound covers discretization only. Sampling error and incomplete optimization must be assessed separately. At $K=1$ the two endpoints alone are exact.

### At $K=2$ with known mean, two endpoint populations suffice

Fixing the mean changes the feasible set. The individual homogeneous lists used in the preceding proof may violate that restriction.

Let the known mean be $\mu$ and let $u=m_2$. The possible second moments for a fixed population of size $M$ form an interval with endpoints

$$
u_-=\mu^2,\qquad
u_+=\frac{\lfloor M\mu\rfloor+(M\mu-\lfloor M\mu\rfloor)^2}{M}.
$$

The uniform list minimizes the sum of squares. Pushing two interior entries apart until one meets a boundary increases it, giving the maximum. Continuity on the connected mean slice gives the interval. Each rule's regret is convex in $u$, so the endpoints suffice. For $u_+>u_-$,

$$
R^*=\max_{0\le t\le1}
[(1-t)v(u_-)+t v(u_+)-v((1-t)u_-+tu_+)] .
$$

This is the greatest vertical distance between the chord and the optimal value curve. A single rule is optimal for every feasible distribution at that mean if and only if it is optimal at both endpoints. With a unique interior worst mixture a minimax rule balances the two endpoint regrets. If the endpoints coincide the uncertainty costs zero. The formulas are exact reductions. Solving the underlying history-dependent optimization at a given moment vector can still be computationally expensive.

### A sharp NK example, including a lower bound no rule can evade

Use three policy signs $x,y,z$, three trait signs $a,b,c$, four citizens, and unscaled welfare

$$
F(x,y,z;a,b,c)=x(ab-3/16)+y/32+z/64.
$$

Each policy reads two traits and may ignore either. Each trait table is zero and reads two policies. Divide all tables by two for a valid $K=2,\alpha=1$ instance. The graph and payoff function are known. Voters reveal cardinal contrasts on a uniformly drawn pair each round. Use the proxy channel with mean reliability $1/2$. In unscaled units the posterior coefficient of $x$ when it is offered is

$$
-3/16 + m_2 R,\qquad R=\tfrac14\sum_i\tilde a_i\tilde b_i .
$$

Each report identifies its sign product. The other policies always favor plus. The two endpoint lists are $(1/2,1/2,1/2,1/2)$ and $(0,0,1,1)$.

Only $R=1/2$ gives different strict decisions at the endpoints. This occurs with probability $1/4$. The conditional coefficients are $-1/16$ and $+1/16$. Both signs are compatible with reported Pareto efficiency because the voters split three to one. On this event, choosing the majority sign is optimal at high dispersion and choosing the minority sign is optimal at low dispersion. No observation history distinguishes the two lists. At each opportunity in the disputed case a fair coin is minimax, with conditional regret $1/16$. Equivalently, if the final plus probability is $q$, endpoint regrets are $q/8$ and $(1-q)/8$ on the event given an opportunity. Elsewhere take the common optimum. The chance to edit $x$ at least once in $T$ votes is $1-3^{-T}$. Hence the **exact minimax regret** is

$$
R^*=\frac{1-3^{-T}}{64}
$$

in unscaled units, half this in scaled units. The same lower bound covers history-dependent rules. The optimal coin rule respects anonymity and reported Pareto efficiency. If policy relabeling symmetry is desired, transport the known environment and procedure by the same relabeling.

**Why the moment cutoff is sharp.** For any $1\le k\le K$ and $M\ge\max(3,k)$ choose $k$ distinct reliabilities in $(0,1)$. Perturb only the constant term of their monic root polynomial by a sufficiently small amount. The roots remain real, distinct and interior by continuity at simple roots. Newton's identities preserve the first $k-1$ power sums and change the $k$th. Append identical entries to reach $M$. Use $x(\chi_B(t)-h)$ with $|B|=k$, padding unused inputs to $K$ and choosing enough traits and policies. For the observable event of one negative product and all others positive, place $h$ strictly between the two $k$th moments times $(M-2)/M$. The two optimal signs differ on an event of positive probability, even though ballots have identical laws and the first $k-1$ moments agree. This is a worst-case necessity statement over admissible landscapes, not a typical-case claim.

## 5. An exact rule inside split NK with imperfect forecasts

At $K=1$ the posterior mean of any policy contrast conditional on $F$ and the proxy traits is

$$
\Delta W_{\rm post}=\mu\,\Delta\bar P+(1-\mu)\Delta F_0,\qquad
F_0(s)=\mathbb E_{t\ \mathrm{uniform}}F(s,t).
$$

Here $\bar P$ is the reported cardinal mean. The identity follows from the order-zero and order-one terms in Theorem 3. It also holds given just the public $F_0$ contrast and the reports by conditioning again. This corrects an aggregate towards a population benchmark, without giving individuals unequal voting weights. For one election optimize this contrast over feasible proposals. If all policy terms are additive and this same correction is available whenever an issue appears, writing the corrected sign on every visit is optimal at every horizon for exogenous agendas without a Pareto constraint. The sign remains unchanged and every touched issue ends at its conditional optimum. This includes $K=1,\alpha=1$ with a public benchmark. When a reported Pareto constraint changes the feasible set, this argument requires that the corrected package remain feasible.

**A case requiring no external benchmark.** Pair each policy bit with its own independent fair trait bit, with both rows reading the other. Draw independent continuous, centered lookup entries as in the paper. Each policy has two independent centered effects, one for each trait value. A cardinal ballot reveals the reported effect $d_i$ for each editable issue by differencing. If both effects appear, the population effect is their unweighted midpoint. If only one appears, continuity implies all observed proxies are on the same side almost surely. The unobserved side has mean zero. Thus a rule using only the current reports writes the sign of

$$
\mu\,\bar d+(1-\mu)\frac{\sum_{v\in\mathrm{distinct}(d)}v}{2}.
$$

No other issue's data change this estimate by independence, and repeat observations supply no fresh signal. The rule is optimal even against procedures with full history. The rule respects reported Pareto efficiency for blocks of one or two bits, almost surely. To see this, orient each effect toward the chosen sign. A unanimously preferable single flip would require a negative reported effect for everyone, which contradicts the chosen sign. For a unanimously preferable double flip all voters would have $d_{i1}+d_{i2}<0$. If either issue has a single distinct effect it is positive in this orientation, forcing the other issue negative for everyone. Otherwise write $H_j,L_j$ for the high and low reported effects. Taking the voter highest on each issue implies $H_1+L_2<0$ and $H_2+L_1<0$. Both the sum of the two midpoints and the sum of the two empirical means would be negative, contradicting the two corrected signs. Continuity makes relevant individual ties null. For larger blocks check feasibility separately. With discrete priors the conditional estimate for a single distinct report must also account for the possibility that both hidden effects coincide.

## Checks and context

Run the following from the repository root.

~~~sh
python3 -B checks/verify_structure.py
python3 -B checks/verify_optimality.py --uroc "../voting-optimization/src/UROC"
~~~

[Structure checks](../checks/verify_structure.py) compare the two structural criteria with reachable-state optimization on 50 small block families. They also make 80 exact posterior comparisons on nonadditive paths, test the accuracy reductions on 72,800 rule and population combinations in synthetic polynomial payoff problems, and check finite versions of the matched trait rule. [Exact voting checks](../checks/verify_optimality.py) test all 256 proxy populations in the lower bound, the 64-state UROC embedding and the [ordinal results](ordinal-optimality.md). The finite checks supplement the proofs.

The optimization machinery builds on [dynamic social choice](https://procaccia.info/wp-content/uploads/2020/03/dynamic.pdf), [regret in reward-uncertain planning](https://proceedings.mlr.press/r7/regan09a.html), the [minimax theorem](https://www.columbia.edu/~ck2945/files/s20_8100/lecture_note_3_oco_and_sion.pdf) and the [Boolean noise operator](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=55). The particular applications and proofs here are research drafts. The most important open test is whether the analytical conditions explain the original random $K,\alpha$ phase diagram at the actual simulation horizons.
