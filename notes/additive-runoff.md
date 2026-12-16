# What does the first round tell us about a runoff?

A research note on additive distortion with persistent preferences

Twelve people vote for a favorite among four candidates. The first-round counts are 6 for A, 3 for B, 2 for C and 1 for D. A and B advance. All three voters whose favorites were eliminated choose B, so the runoff is tied.

Which lottery over the finalists minimizes the largest possible loss in mean utility? Using just the runoff, the two sides are interchangeable. Retaining the first-round counts gives **A probability 4/7 and B probability 3/7**. The three voters who moved to B have already ranked someone else above B. Under a fixed total utility budget, each can value B at most half as much as a voter could value a first choice.

This example separates three questions. What can the earlier ballots tell us? What must be retained to use that information? Does it change the worst guarantee across elections?

## 1. The final decision after any sequence of rankings

There are $n$ voters and a universe of $m$ candidates. Each voter's nonnegative utilities sum to at most one across that universe and stay fixed across rounds. Rankings are sincere with a fixed order for ties. A reported prefix puts every listed candidate ahead of all unlisted candidates on that menu. The history is consistent with at least one ranking per voter.

The final decision can choose any lottery on a known feasible set $F$. Its benchmark is the best member of $F$. Earlier menus and advancement convey only the information in the recorded comparisons and public rules. The procedure controls the final lottery. How to choose an informative earlier agenda is a separate problem.

For voter $i$ take the transitive closure of the recorded comparisons. Let $U_i(a)$ contain $a$ and every candidate known to rank above it, including candidates no longer eligible. Write $W(a)$ for mean utility. For a lottery $p$ on $F$ let

$$
 L_H(p)=\max_{u\text{ consistent with history }H}
 \left[\max_{a\in F}W(a)-\sum_{b\in F}p_b W(b)\right],
 \qquad V_H=\min_p L_H(p).
$$

**Proposition 1.** Form a matrix on the finalists with entries

$$
 M^H_{ab}=\frac1n\sum_i\frac{\mathbf 1\{b\notin U_i(a)\}}{|U_i(a)|}.
$$

Then $L_H(p)=\max_a (M^H p)_a$. One linear program gives the optimal final lottery after any number of such rounds.

**Proof.** Each member of $U_i(a)$ must have utility at least that of $a$. Thus voter $i$ can value $a$ at most $1/|U_i(a)|$. The possible gain of $a$ over the lottery is bounded by this amount times the probability outside the set. Give each member of $U_i(a)$ an equal share of one unit and give everything else zero. The set contains all predecessors of its members, so this allocation respects all comparisons and attains the bound simultaneously against every column of row $a$. Maximize over rivals after averaging. The same supremum holds with strict utility gaps by approximation. $\square$

This extends the profile program of [Kahng and Kehne](https://ansonkahng.com/docs/papers/highstakesvoting.pdf) and the [four-rank calculation](../paper/additive.tex). A single top-four ballot gives a set of size five for every unlisted rival. Repeated comparisons can enlarge that set without revealing a complete ranking.

The calculation assumes that histories are linked by voter. In the next setting even anonymous counts suffice.

## 2. A sufficient record for a two-candidate runoff

Each voter first reports their top $k$ in the full field, with $1\le k\le m$. The same voters then choose between A and B. Let $t$ be A's runoff share, $s=1-t$, and $d=\min(k+1,m-1)$. Define an ordered-pair total

$$
 S_{AB}=\frac1n\sum_{i:\ A\text{ listed ahead of }B}
       \left(\frac1{r_i(A)}-\frac1d\right).
$$

Include a ballot in this sum if it lists A and omits B. Define $S_{BA}$ analogously.

**Proposition 2.** Put $x=t/d+S_{AB}$ and $y=s/d+S_{BA}$. The optimal probability of A and the resulting worst-case loss are

$$
 p_H=\frac{x}{x+y},\qquad V_H=\frac{xy}{x+y}.
$$

**Proof.** If a ballot places A ahead of B it already fixes the runoff vote. Its contribution to A's row against B is $1/r_i(A)$. When neither finalist appears in the prefix, A-favoring voters can put A immediately after the listed candidates, so their contribution is $1/(k+1)$. This case requires $k\le m-2$. B-favoring voters contribute zero to that row. The runoff count fixes the number in each class even without identifiers. The two rows give $L_H(p)=\max\{x(1-p),yp\}$, minimized at the displayed intersection. $\square$

For a favorite-only first round with $m\ge3$, let $f_A,f_B$ be the first-round shares. Then

$$
 \boxed{p_H=\frac{t+f_A}{1+f_A+f_B}} .
$$

The winner probabilities are proportional to the two finalists' combined vote counts across rounds. No record linking voters across ballots is needed. If the first-round counts are public, this requires **zero private memory** in the terminology of the [memory paper](../paper/memory.tex). When the pair is unknown in advance, retaining the first-round histogram suffices for any eventual pair.

In the opening example $x=1/2$ and $y=3/8$. The guaranteed loss falls from $1/4$ for an even lottery to $3/14$. Reversing the earlier counts reverses the optimal lottery while leaving the runoff unchanged.

## 3. Two comparisons of rules with and without the record

Fix a labeled runoff ballot, including all voter identities, and consider every compatible earlier profile. A rule without the earlier record sees the same input throughout. It can choose any probability $p$ of A.

**Absolute guarantee.** Even with full recall, the largest $V_H$ for this runoff is $ts$. Indeed $x\le t,y\le s$, and both inequalities can be tight when every voter puts their preferred finalist first. The rule $p=t$ also guarantees $ts$ without the record. Thus the two information classes have the same worst-case loss over histories. This example uses arbitrary finalists, or a plurality runoff admitting either finalist when tied for advancement.

**Cost of forgetting on the same history.** A different comparison asks how far a rule without the earlier record can fall behind the best guarantee available on the realized history. Define

$$
 E(t)=\min_{0\le p\le1}\ \max_{H\text{ compatible with the runoff}}
                 [L_H(p)-V_H].
$$

This compares two worst-case utility guarantees computed on each history. It is neither an expected welfare gain nor the worst utility difference between the two lotteries under one shared utility profile.

**Theorem 3.** When the finalist pair is fixed independently of the first-round rankings,

$$
 E(t)=\frac{(d^2-1)(ts)^2}{d+(d-1)^2ts}.
$$

Writing $A_0=ts/(dt+s)$ and $B_0=ts/(t+ds)$, a minimizing rule uses $p=t-A_0+B_0$. At fixed electorate size the maximum occurs at the closest feasible split to a tie. For even $n$ it is $(d-1)/(4(d+1))$.

**Proof.** Every compatible history satisfies $t/d\le x\le t$ and $s/d\le y\le s$. The corners $(t,s/d)$ and $(t/d,s)$ are feasible. Give one side its preferred finalist first and the other side its preferred finalist in position $d$, ahead of the competing finalist. For the first row the excess is

$$
 x(1-p)-\frac{xy}{x+y}=x\left(\frac{x}{x+y}-p\right).
$$

Where positive this increases with $x$ and decreases with $y$. The second row obeys the reverse monotonicities. At least one row has nonnegative excess, so the worst excess is exactly $\max\{t(1-p)-A_0,sp-B_0\}$. Equalizing gives the stated probability, in $[0,1]$ since $A_0\le t$ and $B_0\le s$. Substitution gives the formula, increasing in $ts$ for $d>1$. Unanimous runoffs and $d=1$ give zero. $\square$

For six candidates and a tied final vote, the largest unavoidable excess is $1/12$ if the missing record contains only favorites. It is $1/6$ if the missing record contains the first four ranks. The improvement available from remembering more can grow even when the absolute worst-case guarantee stays fixed.

## 4. When the first round selects the finalists

For a plurality runoff the finalist identities themselves reveal information. Assume $m\ge3$, a first round of favorite votes, and that the two highest counts advance. Only finalist identities and the final ballot are available to the rule without the record. Any eligible pair tied at the cutoff may advance, and the selection conveys no additional information. A rule retaining the counts uses Proposition 2.

**Theorem 4.** The supremum over electorate sizes and final ballots of the cost of forgetting the first-round counts is

$$
 \boxed{\frac{m-2}{4(3m-2)}} .
$$

The same supremum holds when the two advancing candidates strictly outpoll every eliminated candidate.

**Proof.** All eliminated shares are at most $f_B$ and $f_A\le t$. Thus $s\le 1-f_A\le (m-1)f_B$, and similarly $t\le(m-1)f_A$. Using the favorite-only formula yields $x\ge t/d'$ and $y\ge s/d'$ with $d'=2(m-1)/m$. The upper bound in Theorem 3 uses only these inequalities and $x\le t,y\le s$. Its value at a tie gives the claimed bound.

For sharpness take $t=s=1/2$. All A voters put A first. The B voters distribute their first choices equally over B and the $m-2$ other candidates, ranking B above A. Advance B at the tie. This gives $(x,y)=(1/2,1/(2d'))$. Swapping the roles gives the opposite corner with the same labeled runoff votes. The two histories force the bound. To avoid ties for advancement, shift an arbitrarily small positive fraction from each eliminated candidate to B in the first history and to A in the second. Rational frequencies suffice. $\square$

For six candidates this gives $1/16$, compared with $1/12$ for an externally fixed pair. Advancing by plurality puts a lower bound on both finalists' previous support. This is information carried by the public outcome even when the counts are discarded.

## 5. Where the comparison stops

The fixed utility budget is essential. If utilities were renormalized on the two finalists, earlier ranks would no longer give the reciprocal-rank bound. Changes of preference, turnout or candidate positions can likewise invalidate the argument. In particular, the formula gives no general welfare interpretation of actual runoff counts without further evidence.

The [repeated-election work](../paper/memory.tex) also lets intermediate actions change what voters can compare next. Proposition 1 evaluates any resulting terminal history under the stated consistency conditions. Optimizing the agenda itself would require choosing earlier actions before learning which history occurs. A natural next question is whether a short public record can still attain full-recall guarantees when the procedure chooses which pair to advance.

[Exact checks of the runoff formulas](../checks/additive_runoff.py)
