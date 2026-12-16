# When does Borda beat greedy welfare maximization?

A research note for the direct-democracy model in [Democracy on Rugged Landscapes](https://arxiv.org/abs/2606.02813). The results below are derivations for a constructed family. They do not establish the regime boundaries of the random ensemble.

## Main result

Three binary policies are enough for a sharp change in the best fixed voting rule. Each round selects a uniformly random pair of policies, independently of previous rounds. All four assignments go to a vote. Start from a uniform policy vector and maximize **expected mean fitness after $T$ votes**.

In the family constructed below, a common interaction of strength $J$ favors agreement among policy bits. For every $T\ge 2$, let

$$
J_{\rm low}=\frac{T}{2(T-1)},\qquad
J_{\rm high}=\frac{3^T-1}{2}.
$$

| Coupling | An optimal fixed rule |
|---|---|
| $0\le J<J_{\rm low}$ | Raw sum of utilities (Score) |
| $J_{\rm low}<J<J_{\rm high}$ | Borda |
| $J>J_{\rm high}$ | Score |

Here $J$ is the strength of a common pairwise payoff, distinct from $K$ and $\alpha$. Borda attains the optimum at both boundaries. Score also does at the upper boundary. At the lower boundary use the limiting low-coupling Score choices if there are ties. For any bounded coupling interval the construction uses one fixed electorate.

The comparison class includes **every stationary rule that sees the current utility matrix alone**, including randomized ones. In fact the bound allows the rule to know the landscape, the identity of the pair and the value of the untouched bit. It cannot use a marker for the incumbent proposal, a history, or a countdown. Fresh randomness is allowed. Optimality identifies behavior on the six possible faces. Several named rules can induce the same behavior.

Allowing a countdown gives a stronger guarantee. For $J>1/2$, **use Borda until the last vote and Score on the last vote**. This achieves the best possible terminal state for each start and each agenda, even compared with a planner who knows the full agenda in advance.

For $T=2$ the fixed-rule thresholds are $1$ and $4$. At $J=3$ the expected welfare values are $9$ for Score, $29/3$ for Borda and $11$ for the hybrid. The unscaled units used throughout keep the arithmetic simple. The horizon changes the preferred method even when the population and the landscape stay fixed. For instance, at $J=5$, Score is optimal with two votes and Borda is optimal with three.

| Votes $T$ | Lower boundary | Upper boundary |
|---:|---:|---:|
| 2 | 1 | 4 |
| 3 | 3/4 | 13 |
| 4 | 2/3 | 40 |
| 5 | 5/8 | 121 |

## 1. What Borda does to a two-bit utility tensor

Write the two editable bits as $x,y\in\{-1,+1\}$. For each voter, the four entries of the ballot have an exact expansion

$$
u(x,y)=m+a x+b y+c xy.
$$

The four coefficients come from contracting the $2\times 2$ table against the tensor products of the vectors $(1,1)$ and $(-1,1)$ and dividing by four. In particular,

$$
c=(u_{++}+u_{--}-u_{+-}-u_{-+})/4.
$$

This is the two-bit Walsh transform. The three nonconstant modes are two main effects and the interaction. For strict preferences the three coefficient magnitudes are distinct. Write $P,Q,R$ for the modes in decreasing order of magnitude and $\sigma_P,\sigma_Q$ for the signs of the two strongest coefficients.

**Ballot identity.** The Borda scores $3,2,1,0$ on this face are exactly

$$
B(u)=\tfrac{3}{2}+\sigma_P P+\tfrac{1}{2}\sigma_Q Q.
$$

Thus the weakest coefficient vanishes, and the other two get a fixed magnitude ratio of two to one. The interaction can survive if it ranks among the strongest two. This applies voter by voter, before summing.

**Proof.** Set $X=\sigma_P P$ and $Y=\sigma_Q Q$. Any two distinct nonconstant modes multiply to the third. In these coordinates the utility is $m+A X+B Y+C XY$, where $A>B>|C|$. The four proposals in descending order are $(++),(+-),(-+),(--)$ in $(X,Y)$ coordinates. The successive utility gaps are $2(B+C),2(A-B),2(B-C)$, all positive. Reading off the rank scores gives the formula.

For normalized positional weights $(1,a_2,a_3,0)$ the coefficient on $XY$ is $(1-a_2-a_3)/4$. On the original weakest mode this carries the additional sign $\sigma_P\sigma_Q$. In the paper's power family the coefficient in the signed coordinates is

$$
\frac{1-(2/3)^p-(1/3)^p}{4}.
$$

It vanishes exactly at $p=1$ and is negative at $p=0.35$. In particular, even on a perfectly additive ballot, the flatter rule can introduce an interaction. This is a structural difference between two rules that both retain the full ranking. Outside the power family every vector with $a_2+a_3=1$ has the same cancellation.

## 2. A six-bit instance of the split NK model

Take three policy spins $s_1,s_2,s_3$ and three binary traits. Put $h=(-1,2,2)$ and choose $R\ge1$ large enough that $0\le J<8R$. Let

$$
a=R(16,17,18),\qquad b=4h-3a.
$$

The four voters have trait strings $000,100,010,001$. A trait value of zero at position $j$ selects field $a_j$, and one selects $b_j$. Write this field as $f_{ij}$. Utilities and average welfare are

$$
u_i(s)=\sum_j f_{ij}s_j+J(s_1s_2+s_2s_3+s_3s_1),\qquad
W(s)=h\cdot s+J(s_1s_2+s_2s_3+s_3s_1).
$$

This uses exactly six $K=1$ lookup tables. Each policy reads the next policy cyclically and contributes $Js_js_{j+1}$. Each trait reads its matching policy and contributes $f_{ij}s_j$. Divide the tables by $64R$ to put all entries inside the project's $[-1,1]$ range. This common positive rescaling preserves all choices and comparisons. The checker uses $R=1$ for its runs against UROC.

The dependency pattern can occur for $0<\alpha<1$ in the split generator. We fix the tables and population deliberately. A particular real-valued table realization has probability zero under continuous sampling. Strict comparisons persist in a neighborhood, but an average-case statement would require controlling the rest of the distribution.

**Why Borda always writes two plus signs.** Each voter has $|f_{ij}|>2J$, so no other policies can reverse their preferred sign on a bit. Each two-bit face has a strict ranking. For two positive fields their magnitudes after conditioning differ by the original field gap, and a negative field always dominates a positive one in magnitude. By the ballot identity the two main effects get Borda magnitudes $1$ and $1/2$, with no interaction. On each bit three positive voters outweigh one negative voter even in the worst case, since $3/2>1$.

**Why Score can get stuck.** When $J>2$, fixing one bit to either sign makes matching it on both other bits the welfare-maximizing move. Score immediately reaches $+++$ or $---$ with equal probability and stays there. The two values are $3J+3$ and $3J-3$. Borda keeps writing plus signs even when doing so lowers welfare on the current face. It reaches $+++$ as soon as two different pairs have appeared. The risk comes from repeating the same pair throughout, which has probability $3^{1-T}$. A mixed final state then loses an amount that grows with $J$. This is why Score can regain the lead for very strong coupling at fixed $T$.

## 3. The time-dependent optimum

For $J>1/2$ the unique global welfare maximizer is $+++$. If two distinct pairs ever appear, the Borda updates followed by final Score reach it. Indeed, just before the final vote, the bit left untouched by that vote is already positive if it ever appeared earlier. In that case $+++$ is feasible. If the same pair appeared throughout, the third bit could never have changed and Score maximizes the entire reachable face.

The argument works for any three-bit welfare tensor with a global maximizer $s^*$ whenever the early rule always selects the projection of $s^*$ onto the editable pair. It also extends to $d$ bits when each vote edits $d-1$ of them. That coverage argument needs a new ingredient for the project's $d=25,V=2$ case.

For $0\le J<1/2$ the welfare sign on every bit is fixed by $h$. Score sets each visited bit to its optimum whenever it appears. This is again optimal for every agenda. At $J=1/2$ the first bit can tie when the other two are positive, which gives the same terminal welfare.

## 4. Proof of the fixed-rule thresholds

The first reduction uses a contraction of the voting transition tensor. The rest is an inequality for a nonnegative $3\times3$ matrix. This distinction matters when asking how much of the proof is genuinely tensor-based.

Let $q_{j,z}(s)$ be the probability of writing state $s$ when bit $j$ is frozen at sign $z$. Its support lies on $s_j=z$. A full transition kernel on the cube is

$$
P(x,s)=\frac13\sum_{j=1}^3 \sum_{z=\pm1}
\mathbf 1\{x_j=z\}q_{j,z}(s).
$$

Contracting a state distribution against the first factor retains only the three one-bit marginals. That suffices because the next election only sees the frozen bit. The factorization works regardless of correlations among the three bits.

For $J\ge1/2$ the state $+++$ is a global maximizer. Without loss of optimality, every row with a frozen plus returns $+++$. Change all such rows at once. Until the first frozen plus the trajectories coincide, and afterwards the modified rule stays at a global maximizer.

For a frozen negative at $j$, describe the chosen state by its set $S$ of negative coordinates, with $j\in S$. Put

$$
D_{jk}=\Pr(k\in S\mid j\text{ frozen negative}),\qquad
d_j=\mathbb E[\ell(S)\mid j\text{ frozen negative}],
$$

where $\ell(S)=W(+++)-W(s)$. The loss tensor has just seven relevant entries.

| $S$ | $\ell(S)$ |
|---|---|
| $\{1\}$ | $4J-2$ |
| $\{2\}$ or $\{3\}$ | $4J+4$ |
| $\{1,2\}$ or $\{1,3\}$ | $4J+2$ |
| $\{2,3\}$ | $4J+8$ |
| $\{1,2,3\}$ | $6$ |

Let $\mathbf{1}$ denote the column of three ones. The row vector of negative marginal probabilities starts at $\mathbf{1}^\top/2$ and updates by multiplication by $D/3$. The final vote costs $d_j$ conditional on freezing a negative bit $j$, and costs zero on a positive face. Consequently

$$
\boxed{\quad \mathbb E W_T=3+3J-
\frac{\mathbf{1}^\top D^{T-1}d}{2\cdot3^T}.\quad}
$$

We minimize the numerator $L=\mathbf{1}^\top D^{T-1}d$. The diagonal of $D$ equals one, so $D=I+N$ with $N$ entrywise nonnegative. Borda has $D=I$ and $L_B=12J+6$. For $J>2$, Score has $D=\mathbf{1}\mathbf{1}^\top$ and $L_S=6\cdot3^T$.

### The lower boundary

For $1/2\le J\le J_{\rm low}\le1$ the binomial expansion gives $D^{T-1}\ge I+(T-1)N$ entrywise. Thus each row contributes at least its expected value of

$$
\ell(S)+(T-1)\sum_{k\in S\setminus\{j\}}d_k.
$$

Row 1 costs at least $4J-2$. For $j=2,3$, the best lower bound is the smaller of

$$
4J+4 \quad\text{and}\quad 4J+2+(T-1)(4J-2).
$$

These correspond to $S=\{j\}$ and $S=\{1,j\}$. The other pair costs more and the triple has immediate loss $6\ge4J+2$ plus at least the same future penalty. The displayed terms cross at $J_{\rm low}$. Below it, Score takes $\{1\}$ in row 1 and $\{1,j\}$ in rows 2 and 3. Then $N^2=0$ and the bound is tight. At the crossing Borda is also tight. If $T=2,J=1$ a triple can tie for immediate welfare, so a Score tie-break can matter here.

### The upper boundary, including randomized rules

Let $n=3^T$ and set $J=J_{\rm high}=(n-1)/2$. Write $r_s=\mathbf{1}^\top D^s$, $r=r_{T-1}$ and $e=3\mathbf{1}-D\mathbf{1}$. Each $e_j$ is the expected number of plus signs written on a negative face. The vectors $r_s$ are entrywise nondecreasing. Define

$$
\rho=d-6\mathbf{1}-(n-3)e.
$$

Telescoping $3^{T-1}I-D^{T-1}$ and using $6\sum_{s=0}^{T-2}3^{T-2-s}=n-3$ yields the exact identity

$$
L-6n=r\rho+6\sum_{s=0}^{T-2}3^{T-2-s}(r-r_s)e.
$$

Each term in the sum after $r\rho$ is nonnegative. For a single choice $S$, its residual $\ell(S)-6-(n-3)(3-|S|)$ equals $-4$ for $\{1\}$, $2$ for either other singleton, $n-3$ for a pair containing 1, $n+3$ for the other pair and zero for the triple.

Let $p$ be the probability of choosing $\{1\}$ in row 1 and $u=D_{21}+D_{31}\in[0,2]$. The residuals imply

$$
\rho_1\ge-4p,\qquad
\rho_j\ge 2(1-D_{j1})\ \ (j=2,3),\qquad e_1\ge2p.
$$

Write $v$ for the first component of $r$. Since $r\ge\mathbf{1}^\top D$, we have $v\ge1+u$. The remaining two components are at least one. Keeping just the $s=0$ term of the sum and using $3^{T-2}\ge1$ gives

$$
\begin{aligned}
L-6n
&\ge -4p\,v+4-2u+12p(v-1)\\
&\ge 4-2u-4p+8pu\\
&=(1-p)(4-2u)+6pu\ \ge 0 .
\end{aligned}
$$

Both Borda and Score attain $6n$ here. This proof handles arbitrary mixtures within each row even though the same rule is reused over time.

### Interpolation and the exterior regions

For any fixed collection of six action distributions, expected terminal welfare is affine in $J$. The set of allowed distributions is the same at every $J$. Borda uses the same map throughout and beats or ties each competitor at both boundaries, so it does so between them. A competing procedure that adapts its map to $J$ is covered pointwise because every such map was included. Above $J_{\rm high}$ every fixed map's loss numerator is nondecreasing in $J$ by the loss table, and Score keeps the constant numerator $6n$. The case below $1/2$ was settled by the coordinate argument. This completes the proof.

### Values for reproduction

With $n=3^T$, the optimal fixed-rule value below $1/2$ is $5(1-1/n)-J(1-2/n)$, since any given bit is missed with probability $1/n$ and either member of a given pair is missed with probability $2/n$. Above $1/2$ use $3+3J-L/(2n)$ with the following optimal loss numerators.

| Range | $L$ |
|---|---|
| $[1/2,J_{\rm low}]$ | $(2T-1)(4J-2)+2(4J+2)$ |
| $[J_{\rm low},J_{\rm high}]$ | $12J+6$ |
| $[J_{\rm high},\infty)$ | $6n$ |

The formulas agree where they meet. At $T=1$ Score is always optimal on the current face.


## 5. Separating named voting methods

In the four-voter example Plurality also selects the two plus signs. To distinguish the named methods while keeping **the identical welfare tensor**, use seven voters with field rows $f_i=h+16C_i$ and the following integer matrix.

$$
C=\begin{pmatrix}
-2&3&-1\\
-2&-1&3\\
2&3&-1\\
3&2&-1\\
2&1&3\\
1&-14&2\\
-4&6&-5
\end{pmatrix}.
$$

Each column sums to zero. For $0\le J<6$ the individual rankings on a given pair are constant, since the effective fields differ from $16C_i$ by at most $2+J<8$ per coordinate. In proposal order $--,-+,+-,++$, the Borda totals for frozen indices 1, 2 and 3 respectively are

$$
(7,8,13,14),\qquad (9,10,11,12),\qquad (7,12,9,14).
$$

Thus Borda still implements the optimal middle map. Plurality elects $+-$ when bit 1 is frozen, and the $p=0.35$ rule elects $+-$ when bit 2 is frozen. This electorate was selected to distinguish the methods. Its performance gaps are illustrative.

For an exact $K=1$ realization use the same three policy terms and 21 trait terms, one for each voter-policy pair. Give voter $i$ a one on their three trait indicators and zeros elsewhere. Each trait term reads its policy and contributes the matching field times the spin if the indicator is one, zero otherwise. Divide all entries by 256.

Here are the two-vote values at $J=3$ using the original UROC voting functions. The calculation averages over all starts, both orders of each pair, both votes and all dictator draws. The hybrid is included separately because it changes the rule over time.

| Rule | Expected terminal welfare |
|---|---:|
| Borda then Score | $11$ |
| Borda | $29/3$ |
| Score | $9$ |
| STAR | $121/18$ |
| Power $p=0.35$ | $29/9$ |
| Approval | $2/3$ |
| Random Dictator | $-11/147$ |
| Minimax | $-11/9$ |
| Plurality | $-5/3$ |
| IRV | $-29/9$ |

Approval in the project uses the current state as an extra argument, so its value comes from direct enumeration. Tie conventions for named methods follow the local implementation. In particular, the two orders of a pair can break ties differently.

## 6. Two exact checks for the full random NK model

### Separate collective interactions from individual interactions

Use a fixed dependency graph and fixed trait population. Table $l$ reads a set $A_l$ of policy bits and $B_l$ of trait bits, counting its own bit. Let $r_l=|A_l|$. Write $\pi_l(v)$ for the fraction of voters with local trait pattern $v$ on $B_l$, and let $\gamma_l=\sum_v\pi_l(v)^2$. This is the probability that two voters sampled with replacement read the same trait slice of the table.

For the paper's independent uniform $[-1,1]$ entries, write $\widehat W(S)$ for a normalized Walsh coefficient of the population mean over the entire policy cube. Conditional on the graph and traits, the mean square over random lookup tables is

$$
\mathbb E_{\rm tables}\widehat W(S)^2
=\frac13\sum_{l:S\subseteq A_l}2^{-r_l}\gamma_l .
$$

To see this, contract the trait indices against $\pi_l$. At each local policy configuration the resulting entry has variance $\gamma_l/3$, independently across configurations. The normalized Walsh transform on the remaining $r_l$ bits contributes the factor $2^{-r_l}$. Tables add independently and have zero mean. Grouping by interaction order $k$ gives

$$
\mathbb E_{\rm tables}\sum_{|S|=k}\widehat W(S)^2
=\frac13\sum_l \binom{r_l}{k}2^{-r_l}\gamma_l.
$$

The corresponding expected voter-average squared deviation of coefficients from their population mean has the same expression with $1-\gamma_l$ replacing $\gamma_l$. For $M$ independent uniform trait draws before deduplication, $\mathbb E\gamma_l=1/M+(1-1/M)2^{-|B_l|}$. For the exact simulated population use its empirical frequencies, especially if duplicate traits were removed.

This gives two quantities to compute across the $K,\alpha$ grid without enumerating $2^{25}$ policies. Measure the share of collective policy variation at orders $k\ge2$ and the share of individual policy variation that cancels in the mean. The formulas describe the whole cube under random tables. Along selected trajectories the visited faces are biased toward previous winners.

### Find the rounds that pay for giving up immediate welfare

For a fixed landscape and population, let $P_B$ and $P_S$ act on functions of the policy state by averaging over one Borda or Score update. Use $T$ for the number of actual votes and $\mu$ for the starting distribution. A telescoping product gives

$$
\mu(P_B^T-P_S^T)W
=\sum_{t=0}^{T-1}\mu P_B^t(P_B-P_S)P_S^{T-1-t}W.
$$

The summand is the expected gain from switching one additional early vote to Borda, with all remaining votes run by Score. Here superscripts on transition operators denote powers. The last summand is always nonpositive because Score maximizes the current face. Any terminal advantage for Borda has to be earned on earlier votes. The same identity works with any of the paper's rules in place of Borda.

A direct experiment would reuse the exact same landscape, population and ordered agenda for both branches at a disagreement. Force each proposed winner in turn, finish both trajectories with Score, and record the immediate loss and terminal gain. Stratify by remaining votes, the two spectra above and whether Borda removed the interaction or a main effect. This would test whether the mechanism tracks the empirical regimes. A one-shot Gaussian surrogate cannot measure this continuation effect.

## 7. Verification and scope

Run the standalone checks with `python3 checks/check_voting.py`. To include the local project use

~~~sh
python3 -B checks/check_voting.py --uroc "../voting-optimization/src/UROC"
~~~

The script checks all 24 strict ballot orders, the full affine envelope of all $4^6$ deterministic face maps for horizons 2 through 7, and the hybrid against the reachable optimum for every start and agenda through five votes at four coupling values. It also matches the three-marginal recurrence to the full eight-state transition kernel for 1,000 pure or mixed maps through seven votes, using integer counts. With UROC it additionally checks the six-bit construction through the actual voting loop and computes the nine method values for the seven-voter construction at five couplings. The randomized and arbitrary-horizon claims rely on the proof above.

The original simulator records an initial state in its main run history. Use the number of calls to `vote.step()` when comparing a horizon to these formulas. All results here use distinct fixed voters, sincere ballots and terminal population mean. There is no equity or strategic-voting claim.

There is relevant prior work on [NK interaction representations](https://arxiv.org/abs/1302.3541), [one-election welfare-optimal rules from rankings](https://www.cs.toronto.edu/~cebly/Papers/Boutilier_etAl_CHLPS.pdf) and [dynamic social choice as a Markov decision process](https://econcs.seas.harvard.edu/sites/g/files/omnuum6346/files/econcs/files/parkes_aaai13.pdf). The candidate contribution is the exact link between the local two-bit transform, the repeated transition operator and a horizon-dependent optimality boundary. A targeted literature check cannot establish priority. The strongest open question is whether a related bound predicts the observed $p=0.35$, Borda and STAR regimes in the random split NK ensemble.
