# Comparing voting rules across electorates

Suppose a survey gives a mean level of forecast accuracy, but little about its dispersion. How many kinds of electorates must an analyst try before recommending one rule over another? This note gives a finite test for an important set of cases. A single simulation path also supplies an entire curve of conditional expected welfare.

## Model and useful output

Use the persistent proxy model in [Voter alignment](voter-alignment.md). Each citizen has accuracy $r_i$ in $[0,1]$, assigned by a hidden uniform permutation. Each true trait is retained with probability $r_i$, independently across coordinates, and otherwise drawn again from its population distribution. A fixed rule sees only forecasts, allowed history and independent public data. It receives no realized welfare feedback. We compare expected mean gains. Keep the electorate, information constraints and social objective common across rules.

**Proposition 1.** For any product distribution of traits, any finite agenda horizon and any policy interactions, suppose each policy-dependent utility term involves at most $L$ traits. There is a polynomial $p_\pi$ of degree at most $L$ for each rule such that

$$
J_\pi(r)=\frac{1}{M}\sum_{i=1}^{M}p_\pi(r_i).
$$

The polynomial is the rule's value in homogeneous electorates. In the split NK model $L\le K$. The proof also works with a rule that adapts future agendas to the observed history.

**Proof.** A refresh from the prior and a retained draw both give the same marginal distribution. The joint law of the true and proxy value is symmetric in the two values, and the independent product across coordinates preserves this property. Conditional on a proxy and a rate, the true coordinate thus follows the same refresh rule in reverse. Given the landscape, proxies and independent seeds, the entire path is fixed and the assignment remains uniform. For each term expand the reverse expectation by the subset of retained coordinates. A subset of size $b$ among $l$ coordinates has weight $r^b(1-r)^{l-b}$. The resulting polynomial has degree at most $l$. Average over the hidden assignment, then over citizens and draws. Policy-independent terms cancel from the gain. This gives the formula without requiring fair binary traits. See [the spectral proof](general-optimality.md) for binary traits and [O'Donnell](https://arxiv.org/abs/2105.10386) for the underlying noise operator.

**How to apply it.** Evaluate each simulated path at $L+1$ rates using the reverse expectation. Interpolate once per rule. For larger $L$ it can be preferable to work directly with the subset weights. Pad smaller tables with unused coordinates to reach $L$. Conditional on retaining exactly $b$ out of $L$ coordinates, each subset is equally likely. If one rule wins at every one of the $L+1$ retention counts in expectation, it wins for every accuracy distribution by nonnegative binomial mixing. This sufficient certificate extends to exchangeable retention masks independent of the trait values, with common retention-count weights for all padded terms after averaging the assignment.

## A finite test when the mean is known

Write $s=M\mu$ for the known sum. For degrees through three, test just the following lists, ignoring permutations and repetitions.

1. For each feasible number of zeros, make all other entries equal to the value needed to reach $s$.
2. For each feasible number of ones, make all other entries equal in the same way.
3. Put as many ones as possible, then at most one fractional entry, then zeros.

**Theorem 2.** For any rule, its worst regret relative to any common family of competitors is attained on this list for $L\le3$, assuming continuous optimal value. It suffices to test at most $M+1$ lists, and exactly $M$ distinct lists occur for integer $0<s<M$. Every listed moment vector is exposed by some cubic or lower-degree comparison. At $L\le2$ only the homogeneous and maximally dispersed lists are needed.

**Proof.** It suffices to maximize a fixed difference of rule values and then take the supremum over challengers. With a fixed sum the variable terms are a sum of $f(x)=a x^3+b x^2$. Of its maximizers choose one with the largest sum of squares. Holding the sum of two interior entries fixed, their contribution is affine in their squared difference. If unequal, replacing them by equal entries or pushing one to a boundary either improves the value or increases the secondary objective. Thus all interior entries are equal to some $c$.

If both endpoints occur and at least two entries equal $c$, feasible transfers give $f'(0)\le f'(c)\le f'(1)$ and opposite perturbations of two copies of $c$ give $f''(c)\le0$. If $a>0$, the derivative strictly decreases from 0 to $c$, a contradiction. If $a<0$, it strictly decreases from $c$ to 1, also impossible. The quadratic case follows directly from the extrema of the sum of squares, including constant comparisons. Thus the three constructions suffice. Counting the possible endpoint multiplicities and removing the shared homogeneous case gives the stated bound. For exposure use $-x(x-c)^2$ for a list on $\{0,c\}$, $-(1-x)(x-c)^2$ for one on $\{c,1\}$, and $x^2$ for the maximally dispersed list. The fixed mean fixes the multiplicities.

## Application to the original simulation

At $M=100,\ \mu=1/2$ this gives [100 lists](../results/cubic-100.csv). Using [the original code](https://github.com/joshnunley/voting-optimization/tree/7051bac757991c46e6ea64d8293fe24fd3530917), we generated 600 paired landscapes at $K=3,\alpha=0.5$, 25 policy and 25 trait bits, 20 independent pair elections, and raw fitness gains from the initial state. Score sums unscaled reported utilities. Borda sums ranks. The original implementation breaks aggregate ties by the first maximum. Proxies, agendas and starts were paired. For each trajectory the checker evaluates the conditional gain at rates $0,1/3,2/3,1$, then tests interpolation independently at $0.125,0.5,0.8$. The largest absolute discrepancy was below $7\times10^{-15}$.

| Population | Score gain | Borda gain | Difference | Paired SE |
|---|---:|---:|---:|---:|
| 50 zeros and 50 ones | 5.8923 | 5.8282 | 0.0641 | 0.0179 |
| 100 at one half | 5.8850 | 5.8197 | 0.0653 | 0.0180 |

These rows give the smallest and largest sample-average differences over the [entire suite](../results/cubic-nk.csv). Altering the distribution at fixed mean moved the fitted gap by about 0.0013 in this experiment. The reduction is exact for the fitted curves. Sampling uncertainty remains, and the displayed standard errors are pointwise. The result concerns these two procedures, this election length and this calibration. Score receives cardinal data, so the comparison includes the value of additional information.

## Technical appendix on higher moments

**Theorem 3.** Suppose the first $q$ moments are fixed, $1\le q<L$. Put $h=\max(q,\lfloor L/2\rfloor)$. To maximize a rule comparison it suffices to consider at most $h$ distinct interior rates, plus 0 and 1. When $L\le2q+1$ the resulting test is finite. If $q\ge L$ there is no distributional optimization left.

**Proof.** Among maximizing lists maximize also the $(h+1)$st moment. Select $u=h+1$ distinct interior entries if possible. Vary only the constant coefficient of the monic polynomial having these entries as its simple roots. Both small signs of the perturbation keep the roots real, distinct and interior. By Newton's identities their power sums below $u$ stay fixed. The sum of order $u$ varies with nonzero slope. All orders through $2u-1$ are affine in the perturbation, since the varying coefficient can only multiply power sums of order below $u$ in that recursion. Thus the constraints hold and the objective is affine. Either it improves in one direction or the secondary moment can increase. Both are impossible.

For finiteness, fix the endpoint counts and the multiplicities of the $l\le q$ ordered interior values. Two candidate solutions $x_i,y_i$ with these same multiplicities would have equal weighted power sums through $l$. Intervals between corresponding $x_i,y_i$ with opposite orientations are disjoint, since both sequences are strictly increasing. Place a simple root in each gap where the orientation changes, ignoring empty intervals. A polynomial of degree at most $l-1$ can therefore have the correct sign on every nonempty interval. The weighted sum of its integrals from $x_i$ to $y_i$ would be positive, contradicting equality of the power sums applied to an antiderivative. Thus each of finitely many multiplicity patterns gives at most one list.

The argument adapts root perturbations used for [symmetric polynomials](https://arxiv.org/abs/1001.4464) and [slices of real-rooted polynomials](https://arxiv.org/abs/2203.08727). The restriction to equal voter weights matters.

**Scope of a finite list.** Already at degree four and mean $1/2$, four voters at $a,a,1-a,1-a$ uniquely maximize the sum of $-[(x-a)(x-1+a)]^2$ up to permutation for each $0<a<1/2$. This family needs a continuous parameter. At $a=1/4$ the cubic suite misses the maximum by $1/256$ in average polynomial units. Theorem 3 still reduces the search to two interior rates.

**Realizing the polynomial comparison.** Any polynomial $p(r)=\sum_{j=0}^L p_jr^j$ with $L\ge1$ occurs up to positive scale as the difference between two anonymous procedures on a constructed landscape. Use policy signs $x,y$, independent fair traits $t_1,\ldots,t_L,d$, $M\ge2$ and $\beta=(M-2)/M$. Let the two additive policy coefficients be

$$
X=\sum_{j=0}^L p_j\prod_{k=1}^j t_k + C(d-\beta t_1),\qquad
Y=1+\mathbf1\{t_1=\cdots=t_L=+1\}.
$$

Choose $C>M\sum |p_j|$. Both rules take the same Pareto-efficient decision except when every reported $Y$ equals 2 and exactly one reported $X$ is negative. There they choose $y=+$ and opposite signs of $x$. The event identifies the first $L$ proxy traits as positive for everyone and the average proxy $d$ as $\beta$. Its probability is $M/2^{(L+1)M}$. Averaging the hidden permutation cancels the correction term in expectation and leaves $\sum_j p_jm_j$. The two decisions are both reported Pareto efficient. Thus the difference is twice the event probability times this polynomial average. The terms fit split NK tables for $x,y,d$ of arity $L+1$, with dummy inputs, zero rows and a common positive rescaling as needed. This establishes scope over constructed comparisons and makes no frequency claim for random tables.

## Reproduction

From the repository root use Python and the optional sibling repository described in the [guide](../README.md).

~~~sh
python3 -B checks/accuracy.py
python3 -B checks/cubic_nk.py --uroc ../voting-optimization/src/UROC
~~~

The [exact checker](../checks/accuracy.py) verifies 75,581 small populations on the tenths grid, the perturbation recursion and constructed comparisons. The [simulation](../checks/cubic_nk.py) uses the same setup as the other [trait experiments](voter-alignment.md).
