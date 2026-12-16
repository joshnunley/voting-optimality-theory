# Optimal voting with two elections and an unknown landscape

Mathematical appendix to [What would make a voting model compelling?](voting-model.md). These are research derivations and numerical checks. The main statements concern different information sets. No general optimality claim for a named rule on the random split NK ensemble follows from the constructed example.

## 1. Axioms for an analytically tractable benchmark

Use $d$ labeled binary policies, $M$ citizens and fixed utility differences. Let $\chi_S(s)=\prod_{j\in S}s_j$ for $s\in\{-1,1\}^d$. Walsh coefficients are normalized by $2^{-d}$. Policy-independent offsets are discarded. Write $Z_S$ for the vector of coefficients of all voters on a nonempty mode $S$.

1. **Bounded interaction order.** Every third mixed finite difference on distinct policy bits vanishes, for each voter in every context. Equivalently, the interaction between a pair is independent of all remaining bits.
2. **Symmetry before drawing the environment.** The joint law is unchanged by permutations of citizens, permutations of policies and independent reversals of the coding of each policy.
3. **Aggregation of independent causes.** The full vector $Z$ of nonconstant coefficients has finite second moments. Combining two independent copies as $(Z+Z')/\sqrt{2}$ reproduces its law.

The first axiom alone gives the individual quadratic model. A mixed difference on a triple annihilates all Walsh monomials except those containing the triple. Orthogonality on the remaining cube forces every surviving coefficient to vanish. Conversely, a quadratic has zero third differences.

The second axiom forces mean zero and zero covariance between distinct modes. Reverse any bit in their symmetric difference. Policy permutations equate covariance matrices for modes of the same order. Voter symmetry makes each such covariance matrix constant on and off the diagonal.

The third axiom is substantive. Iterating gives the same distribution for the normalized sum of $2^k$ independent copies. The multivariate central limit theorem gives a Gaussian law, allowing degeneracy. Thus the modes are independent and the general form for orders $r=1,2$ is

$$
Z_{i,S}=H_S+D_{i,S}-\bar D_S,\quad
H_S\sim N(0,\sigma_r^2),\quad D_{i,S}\sim N(0,\eta_r^2).
$$

Here all primitive draws are independent, $\bar D_S=M^{-1}\sum_iD_{i,S}$, and $H_S$ is exactly the population mean coefficient. For a covariance matrix with diagonal $a$ and off-diagonal $b$, take $\sigma_r^2=[a+(M-1)b]/M$ and $\eta_r^2=a-b$. The converse follows directly. There are four variance parameters before choosing a utility unit. This argument motivates a benchmark conditional on a known environment. A random latent environment can break the third axiom unconditionally.

**What this model omits.** The vector of residual coefficients is independent of the entire mean landscape. Consequently, with known variances and no Pareto restriction, the deviations in a first ballot supply no extra information about future mean welfare. Explicit group structure, unknown dependency graphs and heterogeneous precision need separate study. Averaging unstructured independent causes is a mathematical assumption, not a requirement for a voting model to be credible.

## 2. The optimal family

The following two-vote rule works for any known prior over landscapes with integrable utilities. Each round draws an exogenous agenda. Policies outside the agenda stay fixed. The voter data consist of the individual utility differences on the present face, in common units. The voting rule sees the package labels, knows how many votes remain and does not know the hidden landscape or future agenda.

Allow **all measurable, possibly randomized rules** subject to anonymity, equivariance under the symmetries of the policy cube, and invariance to row offsets. Choose either all proposals or only the Pareto-efficient proposals as the feasible set $C(U)$. Assume the prior and agenda distribution respect those symmetries. Conditional on the first ballot $U$, define

$$
Q(a\mid U)=\mathbb E\!\left[\max_{b\in\mathcal F_2(a)}W(b)\mid U,\ \text{implement }a\right].
$$

Here $\mathcal F_2(a)$ is the random next face after implementing $a$, and $W$ is the actual population mean. The expectation holds the posterior over environments fixed and evaluates the consequences of each action.

**Theorem.** Choose a maximizer of $Q$ over $C(U)$ on the first vote. Choose Score on the final vote. This maximizes expected terminal welfare over the whole specified family. Uniform randomization over tied maximizers preserves symmetry.

**Proof.** Score is optimal on every realized last ballot and respects Pareto efficiency. Every first-round lottery has conditional value bounded by the largest feasible $Q$. Symmetries of the prior make the maximizing rule equivariant. Integrate over ballots. The maximizing formula is an application of backward induction. Its useful content here comes from calculating $Q$ and establishing when it agrees with Score.

For three policies and two editable bits, relabel the first fixed bit as $z=+1$. A current choice is $(x,y)$. With independent uniform agendas,

$$
3Q(x,y\mid U)=\mathbb E[\max_{x',y'}W(x',y',+)\mid U]+F_x(x)+F_y(y),
$$

where $F_x(s)$ is the posterior expectation of $\max_{y',z'}W(s,y',z')$ and similarly for $F_y$. The first term does not depend on the choice. **The continuation payoff is additive in the two editable coordinates for any prior**, even with higher-order interactions in true welfare. The mixed coefficient cancels because the final vote either reopens both decisions or leaves only one of them fixed. With a Pareto constraint evaluate the four sums and discard dominated options.

## 3. A sharp result for a random ensemble

Set $\sigma_1=1,\sigma_2=g>0$. For the Pareto-constrained strict result assume $M\ge2$ and $\eta_1,\eta_2>0$. Take a uniform start independent of the landscape and two independent uniformly chosen policy pairs. Fix only the current centered ballots as data. A voter-specific constant cannot change a decision.

**Theorem.** Score in both elections is Bayes optimal if and only if $g=1$. This is true both in the time-aware class above and when the very same mapping must be used at both votes. The rule in Section 2 solves the time-aware optimization. The stationary argument below proves a strict improvement whenever $g\ne1$ without identifying the best stationary rule. The additive boundary $g=0$ also gives Score optimality.

### Posterior calculation

Write $W=h_x x+h_y y+h_z z+J_{xy}xy+J_{xz}xz+J_{yz}yz$ up to a constant. The centered mean ballot reveals

$$
a=h_x+J_{xz},\qquad b=h_y+J_{yz},\qquad c=J_{xy}.
$$

On the unobserved layer $z=-1$ the main effects are $a'=h_x-J_{xz}$ and $b'=h_y-J_{yz}$. Conditional on the current data they are independent normals with means $\rho a,\rho b$ and common variance $\tau^2$, where

$$
\rho=\frac{1-g^2}{1+g^2},\qquad \tau^2=\frac{4g^2}{1+g^2}.
$$

This follows from the covariance of the sum and difference of two independent normals. The hidden layer offset relative to the current layer is $-2h_z$, independent with variance 4. Subtracting the current offset has zero effect on the action comparison. For $s=\pm1$,

$$
F_x(s)=\mathbb E\max\big\{
as+|b+cs|,\ \rho(sa+b)+cs+Z_+,\ \rho(sa-b)-cs+Z_-
\big\},
$$

where $Z_\pm$ share a centered normal of variance 4 and each has an additional independent centered normal of variance $2\tau^2$. For $F_y$ exchange $a,b$. One can integrate this by conditioning on the normal half-difference of the two unseen options. The implementation uses bivariate Gaussian probabilities and checks against independent scalar quadrature.

### Why the equal-variance point is special

When $g=1$, $\rho=0$. The joint distribution of the two unseen options for either sign $s$ is identical up to exchange. Hence $F_x$ is a strictly increasing function of the best currently observable utility at that sign. The same holds for $F_y$. The current Score winner simultaneously maximizes both terms. In particular, the fact that Score can be trapped on a realized landscape does not imply that another ballot-based rule can profitably predict the trap.

When $g\ne1$, take $a=-b$ and $c\ge b>0$. The observed edge maxima are all $c$. For either choice of $x=s$, order the two unseen alternatives with $y=s$ first. Their means are $c$ and $-c-2s\rho b$. Their noise law is unchanged under this ordering. The expected maximum strictly increases in the second mean because the noise has full support. Thus for $\rho>0$ the best first move is $(-,+)$, and for $\rho<0$ it is $(+,-)$. For $c>b$ Score ties only between the two equal-sign states. By continuity the discrepancy holds on an open set with unique Score winner. Every such open set has positive probability. The individual residuals have full support on the zero-sum subspace. Two voters can have strongly opposite rankings, leaving all four options undominated. This gives a strict gain even under the Pareto restriction. It also shows why no single prior-independent action can be optimal in both environments.

### A rule that needs no countdown

Write $w(a)$ for the current mean, $S$ for Score and $\ell(a)=w(S)-w(a)$. Define $R$ on each ballot to maximize $Q(a)-2\ell(a)$ over feasible choices, with $Q$ computed as if this were vote one. Use the identical map at vote two.

The gain from replacing Score in the first vote alone is $\mathbb E[Q(R)-Q(S)]$. Replacing it in the second vote costs at most $2\mathbb E[\ell(R)]$ under the first-ballot distribution. To see this, condition on the landscape and the index frozen at vote two. The realized sign can depend on earlier choices. Averaging the nonnegative loss over that sign costs at most the sum of its two possible values. The uniform initial sign at vote one gives half that sum, and the frozen index has the same uniform distribution. Therefore

$$
\mathbb E[W_{RR}-W_{SS}]
\ \ge\ \mathbb E[Q(R)-Q(S)-2\ell(R)]\ \ge\ 0.
$$

Strictness follows near $a=-b,c=b>0$, where $++$, $--$ and $-+$ tie for immediate first place. For $\rho>0$, $-+$ beats $++$ in continuation value. For $\rho<0$, $++$ beats $-+$. Perturb toward the inferior one being the unique immediate winner while the cost of switching is arbitrarily small. This describes a nonempty open set, again compatible with Pareto efficiency. The lower bound is then strictly positive. The numerical effect can be too small to resolve in ordinary Monte Carlo.

## 4. When do individual ballots improve the decision?

Draw $g$ once per environment, equally likely to be $1/2$ or $2$. Conditional on it take $\sigma_1=\eta_1=1$ and $\sigma_2=\eta_2=g$. Three people vote. The shared hidden parameter is a simple model of uncertain policy interdependence. The assumption that it also governs cross-person dispersion is testable and is essential to the mechanism in this example.

Let $m=(a,b,c)$ and let $r_i$ be voter $i$'s three ballot coefficients minus $m$. Put $D=m^{\circ 2}+\sum_i r_i^{\circ 2}$, using coordinatewise squares. Conditional on the environment, the mean and the $M-1$ orthonormal contrast directions across voters each have diagonal covariance $(1+g^2,1+g^2,g^2)$. The squared lengths of the contrasts are precisely the summed squared deviations. The log likelihood ratio for $g=2$ over $g=1/2$ is

$$
-M\log 16+0.3(D_1+D_2)+1.875D_3.
$$

Apply the logistic function to obtain the posterior $p$. The optimal first action maximizes $(1-p)Q_{1/2}+pQ_2$ over the chosen feasible set. For a means-only rule without a Pareto constraint the correct posterior instead uses $M=1$ in the likelihood formula and $D=m^{\circ2}$.

**Example.** Set $m=(-0.24,0.25,0.50)$ and take deviations $t(1,-0.9,0)$, $-t(1,-0.9,0)$ and zero. Both $t=1$ and $t=5$ give mean utilities $(0.49,-0.01,-0.99,0.51)$ in order $--,-+,+-,++$. Every individual's strict ranking is unchanged, and no proposal is dominated. The numerical action values are

| $t$ | $p$ | $--$ | $-+$ | $+-$ | $++$ | Optimal |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 0.00120 | 1.2211 | 1.2546 | 1.1968 | 1.2303 | $-+$ |
| 5 | 0.999999996 | 1.6470 | 1.6018 | 1.6940 | 1.6488 | $+-$ |

The example is a numerical illustration. A strict population result also follows analytically. At $a=-b,c=2b$ the two conditional optima are opposite by Section 3. As $b\downarrow0$ their conditional edge preferences have opposite signs and magnitudes proportional to $b$ with positive finite coefficients. This follows by differentiating the expected max with respect to the second unseen mean. The derivative at zero is its positive probability of winning. For the high regime it is at most 1. For the low regime it exceeds $1/4$ because either of two exchangeable nonidentical normals is the positive maximum with probability greater than $1/4$. The two absolute values of $\rho$ coincide. When residuals are of order $b$ the posterior odds tend to $16^{-M}$, so the low-regime preference wins. With residuals large enough the odds can be arbitrarily high and the preference reverses. Take opposite residual rankings using a fixed direction with four distinct proposal scores, scaled first by a sufficiently large multiple of $b$ and then by a large constant. Both profiles can therefore have identical rankings and all options undominated.

By continuity there is an open set of means with two positive-probability sets of residuals leading to strictly different optimal choices, even controlling for rankings. This makes the information inequality strict for the unrestricted comparison

$$
\mathbb E\max_a\mathbb E[G_a\mid U]
>\mathbb E\max_a\mathbb E[G_a\mid \bar U],
$$

where $G_a$ is final welfare after taking action $a$ then Score. The same reasoning works if the restricted observer also sees rankings, including when both parties must honor the observable Pareto set. This argument gives a reason that voting data could help a planner who already knows the four current means. In the simulations the rule that masks the means-only optimizer with a Pareto set is a heuristic. Computing the optimum given both means and rankings would require updating on those rankings too.

## 5. A distribution-free test at any number of policies

Assume $d\ge3$, every pair may be chosen and all welfare values are distinct. The following three statements are equivalent.

1. Score attains the best reachable final welfare for every start, agenda and horizon.
2. It does so for every two-vote agenda on two different pairs that share one policy.
3. For each pair the maximizing assignment on the pair is independent of the other policies.

**Proof.** The first implies the second. In any three-dimensional subcube, vote on a given pair first. A second pair can leave either one of those bits frozen while reopening the third. Every corner of the subcube is reachable over these two votes. To reach its unique best corner either way, both first decisions must agree with that corner. This holds on both opposite starting faces. Changing any one external bit therefore cannot change the first pair's choice, proving the third statement. Under the third statement each pair must write the projection of the global best state, as seen by starting at that state. Every touched bit thus agrees with the global best state. Apply the same argument to the best state on the subcube of touched coordinates with all untouched bits fixed. It agrees on every touched pair, proving the first statement.

For quadratic welfare $W=h\cdot s+\lambda\sum_{i<j}J_{ij}s_is_j$, use symmetric $J$ with zero diagonal, $\lambda\ge0$ and nonzero $h_i$. Define $z_i=\operatorname{sign}(h_i)$ and $B_{ij}=z_i z_j J_{ij}$. The three statements are equivalent to these strict inequalities for every ordered pair of distinct indices $i,j$.

$$
\begin{aligned}
|h_i|&>\lambda\left(\sum_{k\ne i,j}|B_{ik}|-B_{ij}\right),\\
|h_i|+|h_j|&>\lambda\sum_{k\ne i,j}|B_{ik}+B_{jk}|.
\end{aligned}
$$

For a proposed common target $z$, compare writing its two signs to flipping either one or both. Minimize each gap over all external signs and divide by two. This gives the displayed right sides and left sides $z_i h_i$ and $z_i h_i+z_jh_j$. For each $i$ take the partner $j$ with smallest $|J_{ij}|$. The first right side is nonnegative because $d\ge3$, so the target necessarily has $z_i h_i>0$. This proves necessity and sufficiency. The critical $\lambda$ is the smallest left side divided by its positive right-side multiplier, or infinity if none is positive. The equality cases need tie conventions. Failing the test gives an agenda-specific counterexample, without implying that a rule lacking foresight can improve expected welfare.

## 6. Comparing theory and simulation

The [earlier note](tensor-voting.md) gives exact thresholds for a deliberately selected electorate on a fixed triangle. Here are independent random starts and agendas, using the seven-voter construction. The entries are paired Borda minus Score differences, in unscaled welfare units.

| Votes | Coupling $J$ | Exact | Monte Carlo | Standard error |
|---:|---:|---:|---:|---:|
| 2 | 0.25 | −1 | −1.0005 | 0.00094 |
| 2 | 1.5 | 2/3 | 0.6656 | 0.00535 |
| 2 | 3 | 2/3 | 0.6458 | 0.00970 |
| 2 | 4 | 0 | −0.0036 | 0.01223 |
| 2 | 5 | −2/3 | −0.6732 | 0.01492 |
| 3 | 5 | 16/9 | 1.7724 | 0.01048 |

At $J=3$ the observed difference is about 2.15 standard errors below the exact value. This one nominal 95% interval misses the prediction. No parameters were fitted to the simulations.

For the Gaussian benchmark the conditional formula is analytical. Averaging that formula over random ballots still involves Monte Carlo. The direct check uses the realized second agenda and hidden payoffs on the same draws. At $g=4$ with five voters, the unrestricted optimal rule differs from Score on 23.33% of first votes. The mean estimated gain from the formula is 0.02885, compared with 0.03231 in direct simulation (SE 0.00176). Requiring Pareto efficiency gives 0.02344 and 0.02569 respectively. At $g=1$ all these gains are zero. These are small relative to the mean Score level of 8.57 at $g=4$. Fixed-rule gains are tiny and some direct estimates are negative within sampling noise. See the CSVs for all settings. Throughout, $J$ in the constructed example, $g$ in the Gaussian prior and $\alpha$ in NK are different parameters.

### Reproduction

Run from the repository root with Python 3, NumPy, SciPy and Matplotlib. See the [reproduction guide](../README.md) for dependencies. The last two scripts use the original UROC folder or its generated CSV. They do not modify the source repository.

~~~sh
python3 -B checks/compare_voting.py
python3 -B checks/electorate.py
python3 -B checks/check_nk.py --uroc "../voting-optimization/src/UROC"
python3 -B checks/plot_diagnostics.py
~~~

Each constructed or Gaussian setting uses 250,000 paired trials. The mixture uses another 250,000. The NK experiment pairs seeds across seven settings, with 1,000 landscapes each and 64 agendas per start. Standard errors there use landscape means as the independent units. The code counts actual votes and fixes the electorate. There were no duplicate populations requiring resampling. The NK experiment tests two votes at $K=1$, not the full sweep in the paper.

The proof relies on elementary Walsh expansion, Gaussian conditioning, the multivariate central limit theorem and backward induction. For context see [Buzas and Dinitz on interaction representations of NK](https://arxiv.org/abs/1302.3541), [Boutilier et al. on welfare optimization given ordinal information](https://www.cs.toronto.edu/~cebly/Papers/Boutilier_etAl_CHLPS.pdf) and [Parkes and Procaccia on dynamic social choice](https://procaccia.info/wp-content/uploads/2020/03/dynamic.pdf). These references provide background. The specific derivations here have not been independently peer reviewed.
