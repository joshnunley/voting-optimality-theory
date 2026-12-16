# Voting optimality theory

When does a familiar voting method maximize expected mean utility among all rules with access to the same ballots? How does the answer change when the same electorate votes repeatedly on overlapping sets of issues?

These are research drafts. The [tensor paper](output/pdf/tensor.pdf) develops the general model. The [shared landscape paper](output/pdf/shared.pdf) specializes it to the split NK generator. The [main paper](output/pdf/voting-optimality.pdf) starts with familiar voting methods. Each comparison specifies both the ballots a procedure receives and the information available to its benchmark.

[What can a ballot tell us about a group?](notes/empirical-evidence.md) compares the three empirical studies. It works through one runoff, separates individual accuracy from accuracy of vote shares and winners, and identifies which observations were held out.

## Which comparison fits the question?

The papers differ in what the ballots reveal about other voters and in what a rule must learn. In each experiment a procedure may randomize. Expected welfare means expected utility averaged across voters. Regret is the difference in welfare from a specified informed procedure.

| Question | Information available to the voting rule | Where to start |
|---|---|---|
| How would voters who approved both candidates or neither divide in a runoff? | Approval ballots, with separate hypothetical runoff answers held back for evaluation. | [Equal grades and runoff choices](output/pdf/runoffs.pdf), §§3–6 |
| When can a sample match a count of every observable ballot? | A known fraction of support is unobserved. Voters report one name or divide a unit among candidates. | [Plurality and unobserved support](output/pdf/plurality.pdf), §§2–5 and 8 |
| Can ties reveal how far apart voters rate their choices? | Tied rankings obtained by hiding numerical ratings. | [Rating gaps from tied ranks](output/pdf/ties.pdf), §§2–5 |
| Can changing the count undo a change in grade labels? | Matched grade ballots, evaluated against separately elicited ratings. | [Grade scales and group size](output/pdf/grades.pdf), §§2–4 |
| What can we guarantee without a distribution of rankings? | Only rank orders, group shares and bounds on utility gaps. | [Rank calibration](output/pdf/calibration.pdf), §§2–6 and 10 |
| How many ranks suffice with a fixed utility budget? | Arbitrary rankings and at most one unit of utility per voter. | [Optimal additive distortion](output/pdf/additive.pdf), §§1–2, 6–7 |
| What can similarities tell us about a future representative’s choices? | The voters see which consequences they share with each nominee. | [Representation](output/pdf/representatives.pdf), §§3–7 |
| When is any assignment of points exactly optimal? | Each group's ballot distribution is given up to a common relabeling of the candidates. | [All sizes and all point systems](output/pdf/scoring.pdf), §§3–5 and 8 |
| What if each voter can have a completely different distribution? | Reports are independent. The rule knows an accuracy floor and the utility scale of a report. | [Binary choices](output/pdf/majority.pdf), [finite menus](output/pdf/menus.pdf), [growing menus](output/pdf/slates.pdf) and [sharp finite bounds](output/pdf/unanimity.pdf) |
| When can adding scores handle interactions? | A package is evaluated using products of issue signs. A shared favorite can make one report informative about other interests. | [Perception moments](output/pdf/tensor.pdf) and [a test of all additive rules](output/pdf/feasible.pdf), §§2 and 5–8 |
| How much information do rounded ballots preserve? | A common table maps hidden voter traits to personal forecasts. The accuracy of each reported number is limited. | [Learning from elections](output/pdf/learning.pdf) and [precision and reconstruction](output/pdf/rounded.pdf) |
| What should survive between rounds? | A record carries information to a single final choice, or an intermediate decision changes the next ballot. | [Exact tally memory](output/pdf/scoring.pdf), §9, [compressed records](output/pdf/records.pdf), [public incumbents](output/pdf/memory.pdf) and [overlapping agendas](output/pdf/agendas.pdf) |

For example, with a shared relabeling and an appropriate law, counting approvals can use everything relevant in the ballots. With independent unrestricted laws, even two voters can require looking at which approvals came from the same ballot. The difference is already visible when the totals of all three candidates are tied.

### Open questions

* For independent unrestricted voters, can one describe an exact minimax rule for every finite number of voters and candidates on approval sets, rankings or a score cube? The finite-ballot algorithm gives certified approximations. The large-menu equalities and limits cover particular sizes or growth regimes.
* In the shared-favorite model with a common unknown calibration, does using its lower bound remain minimax at every intermediate signal strength? The two extreme regimes are settled for a fixed family of sign products.
* For a single rounded forecast, can the logarithmic gap between required and sufficient reporting precision be removed? Can a polynomial-time method reach the recovery bounds?
* Which estimates for compressed records extend to rounds with persistent latent preferences, where the current observation also changes the interpretation of earlier ballots?

## [What equal grades conceal about a runoff](output/pdf/runoffs.pdf)

[Paper source](paper/runoffs.tex) · [Grade comparison plan](https://github.com/joshnunley/voting-optimality-theory/blob/ec68165/notes/runoff-validation.md) · [Approval test plan](https://github.com/joshnunley/voting-optimality-theory/blob/12a6d4b/notes/approval-validation.md) · [Pair counts](results/runoffs-pairs.csv) · [Analysis](checks/runoffs.py) · [Exact checks](checks/runoff_counts.py)

Participants in the [2017](https://doi.org/10.5281/zenodo.1199545) and [2022](https://doi.org/10.5281/zenodo.10568799) online *Voter Autrement* experiments gave grades and chose between pairs of candidates in hypothetical second rounds. We used paired grade ballots to develop a forecast and tested it on Approval ballots from 21,316 other participant records.

* **Runoff shares.** Among voters approving both names or neither, predict a split three quarters of the way from even to the division among voters approving just one. Root mean squared error of the overall share fell from 16.0 to 10.2 percentage points in 2017 and from 19.9 to 12.4 in 2022. The forecast beats even the best possible assignment of probabilities to strict reports if every tie must be split equally.
* **Different people.** In an additional check the Approval ballots predicted choices from other participants to within 10.3 and 12.5 points of root mean squared error. Ignoring tied ballots entirely came close and did slightly better in 2022 in this comparison. The fixed adjustment never changes a predicted majority.
* **Different targets.** With paired grade ballots, the scale starting at −1 had lower error on shares, while the zero-based scale made fewer mistakes on winning sides in all four main groups. The winner comparison is sensitive to omitted grades. The archive covers voluntary participants and these two candidate fields.

The [aggregate results](results/runoffs-summary.csv), [additional forecasts](results/runoffs-secondary.csv), [resampling](results/runoffs-bootstrap.csv) and [separate respondent groups](results/runoffs-transfer.csv) can be regenerated with `python -B checks/runoffs.py tmp/fra` using the two online archives linked under [Grade scales and group size](#how-group-size-changes-the-accuracy-of-a-voting-scale). The source databases use [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/) and their contents [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).

## [When does a finite sample of ballots suffice?](output/pdf/plurality.pdf)

[Proofs](paper/plurality.tex) · [Exact finite checks](checks/plurality.py) · [Figure](paper/plurality_figure.py)

Select a candidate from a sample of one part of the population. The rest may favor anyone. The loss is the shortfall in the selected candidate's support across the whole population.

* **A threshold for Plurality.** For every fixed number of names and all sufficiently large samples, Plurality minimizes worst expected loss up to a specific unobserved share. Beyond it, replacing some sampled names by independent uniform draws before counting achieves the same guarantee as knowing the observable shares exactly. The threshold only needs the expected largest count in a perfectly even race.
* **Three candidates.** If a fifth of the population is unobserved, 29 independent draws from the remaining four fifths suffice to reach that bound. No procedure using 28 can do it. Integer checks establish both rules for three candidates through 30 ballots and for shorter ranges up to eight candidates. The proof for up to three ballots allows arbitrarily many candidates.
* **Other ballots.** The optimal guarantee stays the same if each voter can divide one unit of support. For grades with a common convex set of possible links to population means, the largest difference in means compatible with identical grade distributions determines the exact minimax value after finitely many ballots.

## [What ties reveal about the strength of a preference](output/pdf/ties.pdf)

[Paper source](paper/ties.tex) · [Validation plan recorded before Module 5](https://github.com/joshnunley/voting-optimality-theory/blob/c0fb1ba/notes/tie-validation.md) · [Study summaries](results/ties-summary.csv) · [Held-out predictions](results/ties-example.csv) · [Aggregate checks](checks/tie_summary.py)

One half of a survey reveals only which adjacent ranks are tied. Can that predict how far apart **different respondents** rate those ranks when they distinguish them? We explored the earlier survey modules and tested a transformation of tie frequencies on Module 5 of the [CSES Integrated Module Dataset](https://doi.org/10.7804/cses.imd.2024-02-27), February 27, 2024 version.

* **Relative positive gaps.** In 50 held-out party surveys with 65,195 complete records the formula reduces squared error by 74.7% against constant steps and 60.2% against a historical estimate by rank and menu size. Excluding the first gap entirely leaves a 53.9% improvement over constant steps.
* **Mean ratings and winners.** Using the estimated steps only at strict breaks reduces mean normalized error by 52.4% against average-rank Borda. A rule giving equal steps to each distinct tier and a span of one per nonconstant ballot gets close. The new rule identifies the highest-rated party in 45 surveys and Borda in 46. On separately elicited three- or four-grade ballots in the French experiments the same formula predicts relative slider means less accurately than Borda in all eight comparisons.

The [primary analysis](checks/ties.py) uses the original [CSV archive](https://cses.org/wp-content/uploads/2024/02/cses_imd_csv.zip) from the Comparative Study of Electoral Systems. The [additional checks](checks/tie_transfer.py) also use the two online archives described in the French study below.

~~~sh
python -B checks/ties.py tmp/cses/cses_imd_csv.zip
python -B checks/tie_transfer.py tmp/cses/cses_imd_csv.zip tmp/fra
~~~


## [How group size changes the accuracy of a voting scale](output/pdf/grades.pdf)

[Paper source](paper/grades.tex) · [Group-size comparison](results/grades-groups.csv) · [Exact group checks](checks/grade_moments.py) · [Point systems](results/grades-summary.csv) · [Paired grades](results/grades-joint.csv) · [Margin certificates](checks/grade_certificates.py)

The [2017](https://doi.org/10.5281/zenodo.1199545) and [2022](https://doi.org/10.5281/zenodo.10568799) online *Voter Autrement* experiments include 7,781 matched participant records with two grade scales of the same length and a separate 0–100 opinion slider for every candidate. Can a different way of counting recover the same information from either ballot?

* **An individual and a group.** With the best nondecreasing grade points for each scale, the zero-based ballot recovers individual rating differences slightly better. The ballot beginning at −1 does better on group averages from sizes 2, 2, 2 and 4 in the four samples. The calculations use two empirical moments and cover every larger group size. The advantage for the entire sample means ranges from 45% to 61% in root mean squared error.
* **All grade points.** Double the first step on the scale beginning at −1. With the multipliers in the paper this gives smaller maximum errors in pairwise mean differences than any point values on the zero-based scale, even allowing a table for pairs of grades. All four samples have the same leading candidate across the ordinary tallies and the slider averages. These are retrospective comparisons among the included participants.

The exact checks use aggregate results alone. To reproduce from the source, download [2017_online.zip](https://theo.delemazure.fr/datasets/files/2017_online.zip) and [2022_online.zip](https://theo.delemazure.fr/datasets/files/2022_online.zip) from the [Voting Experiments Library](https://theo.delemazure.fr/datasets/) into `tmp/fra/`. The source databases are available under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/) and their contents under [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/). The paper cites the datasets and companion articles by Bouveret and colleagues and by Delemazure and Bouveret.

~~~sh
python -B checks/grades.py tmp/fra
python -B checks/grade_pairs.py tmp/fra
python -B checks/grade_groups.py tmp/fra
~~~


## [How much must voters agree on the meaning of a rank?](output/pdf/calibration.pdf)

[Proofs](paper/calibration.tex) · [Fixed candidate counts](paper/finite_ranks.tex) · [Rational check](checks/finite_ranks.py) · [Numerical bounds](checks/calibration.py) · [Examples](results/calibration.csv) · [PrefLib analysis](checks/rank_data.py) · [Election results](results/rank-data.csv)

The voters may submit any rankings. What matters here is how large the utility differences between successive ranks can be. Each group has an unknown set of nominal gaps with sum at most one. A voter can retain a different fraction of each gap, subject to a known group floor.

* **All randomized methods.** With a common curve and full retention, a random quota in Bucklin voting achieves the sharp loss $1/e$ over all sizes. With five candidates the sharp bound is $8/27$. There are also exact guarantees for fixed voter weights and for limits on the number of possible winners.
* **Differences among voters.** With arbitrary attenuation of a common curve the sharp loss becomes $\sqrt{2}-1$. With several curves, the worst loss over all sizes depends only on the share and floor of a majority group. It reaches $1/2$ when no group holds a majority. A linear program gives an optimal rule on each profile.
* **Partial ballots.** On 203,896 ballots from twelve American Psychological Association elections in [PrefLib](https://preflib.github.io/PrefLib-Jekyll/dataset/00028), the average minimum regret under a common unattenuated curve is 0.00166 with omissions tied last and 0.12104 when all completions are possible. These numbers quantify uncertainty under two interpretations of the same ballots.

## [Four ranks suffice for optimal additive distortion](output/pdf/additive.pdf)

[Standalone source archive](output/arxiv/additive.zip) · [Voting algorithm](examples/four_ranks.py) · [LaTeX](paper/additive.tex) · [Reproduction guide](notes/additive-checks.txt) · [Rational certificates](checks/additive.py) · [Finite enumeration](checks/additive_counts.cpp) · [Worst profiles through 100 voters](results/additive.csv)

Each voter has at most one unit of nonnegative utility to distribute among candidates in the order of the reported ranking. The rule observes only rankings. Its loss is the difference between the highest mean utility and that of its lottery. [Kahng and Kehne](https://ansonkahng.com/docs/papers/highstakesvoting.pdf) gave the optimal lottery program on each profile and asked for the sharp worst-case guarantee between $5/18$ and $11/27$.

* **Computing the lottery.** Algorithm 1 extends AddOpt to ballots reporting just the first four ranks. It minimizes worst-case loss on each such profile. One linear program with $O(n+m)$ nonzero coefficients attains the best universal guarantee available from full rankings. Run `python3 examples/four_ranks.py` with SciPy for two examples.
* **Any number of voters and candidates.** The sharp universal loss is $0.27830159364469009\ldots$, the positive root of $5x^5+42x^4+5348x^3+93960x^2-1728x-6912=0$. Four ranks suffice for this universal guarantee. The ten-voter example in §1 already forces $32/115$, exactly $1/2070$ above the previous lower bound.
* **Shorter ballots.** The sharp bounds are $1/2$ with one rank and $1/3$ with two. The three-rank value lies between $2/7$ and $15/52$, a gap of $1/364$. Its supremum over all sizes reduces to a game on 23 rival weights.
* **At each electorate size.** With full rankings the worst value is the same for every candidate count from three onward. For every electorate of at least 35 voters, four ranks preserve this exact finite-size maximum. With four voters they can cost $11/40$ against $3/11$ with full rankings. The cutoff 35 is sufficient. Its sharpness is open.
* **Which names matter.** Whenever the optimal loss on a full profile reaches $18/65$, exactly three names appear in the first two places on more than one eighth of the ballots each. A three-by-three matrix on those names, using their original ranks, gives the unique optimal lottery. The result allows arbitrary voter weights.
* **Near equality.** With full rankings or four reported places, loss within $\varepsilon$ of the universal bound forces all but $O(\varepsilon)$ of the ballots to begin with one of three ordered pairs. Their frequencies lie within $O(\sqrt{\varepsilon})$ of proportions that round to 43.26%, 37.26% and 19.48%.

The standalone draft describes the role of OpenAI Codex in developing the proofs, code and manuscript. The finite checks are reproducible. A separate Codex session reviewed the manuscript. Independent human verification remains outstanding. Run `make additive-arxiv` to build the paper, check the calculations and package the source with ancillary files.

A [separate research note](notes/additive-runoff.md) studies a runoff with persistent preferences and a fixed utility budget across the original field. When the first round asks for favorites, the two finalists' combined counts across both rounds determine the optimal lottery. The note gives sharp bounds on the cost of forgetting the first-round counts and includes [exact checks](checks/additive_runoff.py).

## [What does voting by similarity select?](output/pdf/representatives.pdf)

[Proofs](paper/representatives.tex) · [Exact checks](checks/identity.py) · [Simulation](checks/representatives.py) · [Estimates](results/representatives.csv)

* **A representative choosing a personal favorite.** Each consequence divides people into groups who experience it alike. Suppose the group names are interchangeable for each consequence, allowing dependence among the consequences. For any electorate and menu the optimal election adds up the sizes of a nominee’s groups with nonnegative weights. Every set of such weights is possible. The result includes one representative making a sequence of decisions over a term.
* **Similarity ballots.** If a shared consequence depends on a uniformly chosen set of $s$ traits, a pair sharing $h$ of $p$ traits receives weight proportional to $\binom{h}{s}/\binom{p}{s}$. With many independent fair traits and low orders of interaction, ordinary similarity Score is asymptotically optimal. When only rankings are available, Borda retains about 89.2% of the selection gain with five nominees in the large-electorate limit. The best ranking rule retains about 89.4%.
* **A representative serving a constituency.** Plurality is optimal when groups assigned by first choice supply exchangeable information and use it optimally for population welfare. The paper gives additional conditions, tests what happens when interests cross group lines, and compares the loss from the formation of platforms to the loss from the election itself on four million fresh split NK elections.

## [How much of an earlier vote should be remembered?](output/pdf/records.pdf)

[Proofs](paper/records.tex) · [Simulations and integration](checks/records.py) · [One bit](results/one-bit.csv) · [Several rounds](results/record-limit.csv)

Independent rounds of voting inform a single final choice. The expected contribution from a group depends on perception moments at each interaction order. A procedure carries forward a record with a prescribed number of possible symbols.

* **One bit.** With ten independently selectable issues and independent standard Gaussian margins today and tomorrow, store the sign of the sum of today's ten margins. Tomorrow add the same signed adjustment to all ten. This maximizes welfare over all ways of encoding one bit. The predicted gain over keeping no record is $0.25264$ in summed utility, compared with $0.24131$ for remembering one issue.
* **Successive updates.** For a finite menu the loss from full recall splits exactly into the losses incurred at each update. With smooth positive densities bounded by Gaussian tails, optimizing each update in turn achieves the sharp leading loss as record sizes increase. The paper gives the constants and also solves the limit for many independent copies sharing a record.

## [How many unanimous rivals can a favorite have?](output/pdf/unanimity.pdf)

[Proofs](paper/unanimity.tex) · [Exact constructions and score lotteries](checks/unanimity.py) · [Bounds for 55 designs](results/unanimity.csv)

In the independent approval and score experiments below, a scalar calculation using two neighboring integers sharpens the large-menu bound. It gives an explicit lottery for scores and a guarantee for ordinary Approval. In the stated size ranges an arithmetic test determines exactly when the bound equals the minimax value. At every fixed voter count the two rules match the optimum through the first term sensitive to rounding, uniformly in the perception floor. For **two voters and 147 alternatives** the Approval minimax loss divided by $1-r$ is between $0.6834186$ and $0.6834673$ for all $r<1$.

## [Which voting problems have an optimal point system?](output/pdf/scoring.pdf)

[Proofs](paper/scoring.tex) · [Integer posterior checks](checks/scoring.py) · [Results](results/scoring.csv) · [Memory checks](checks/tally_records.py) · [Partial tallies](results/tally-records.csv)

Suppose the ballot laws in one or more observable groups are given up to the same permutation of candidate names. A voter’s conditional utility blends their reported evaluation with their group mean at a specified perception rate. We ask whether **any fixed assignment of points to ballots** matches the best unrestricted procedure at every electorate size with those group proportions.

* **One candidate system.** A formula recovers the only possible neutral point system up to common scale whenever the decision problem is nonconstant. An exact test determines whether it works. It covers arbitrary real rank points, approvals and scores, including continuous and mixed reports. With rational points a finite set of elections suffices.
* **Approval and Borda.** In one group with distinct means and imperfect perception, Approval is optimal at every size exactly when a set’s probability is proportional to a factor for its size times the product of candidate-specific factors. For three-candidate Borda the corresponding ranking probability is proportional to the first candidate’s strength divided by the last candidate’s strength. These examples use the indicated points as the welfare scale.
* **Observable differences in perception.** For groups scoring the same way, weighted voting must use weights proportional to the rates whenever any direct contribution is present. With distinct prior contributions the log probabilities must tilt by the same weighted points. A separate test handles ties and permits some asymmetric patterns of co-approval.
* **Exact memory.** With $M\ge3$ candidates, finite ballots and a nonconstant problem passing these tests, let $q$ be the dimension over the rationals of all score differences within ballots. After $k$ group blocks with $u$ left, any optimal procedure needs $q(M-1)\log_2(1+\min(k,u))+O(1)$ bits. A single procedure attains this bound at every date. For three candidates the leading coefficient is two for Borda and four for rank points $(\sqrt{2},1,0)$.

## [What can rounded scores reveal about an electorate?](output/pdf/rounded.pdf)

[Proofs](paper/rounded.tex) · [Reconstruction and linear programs](checks/rounded.py) · [Winners and welfare](results/rounded.csv) · [Precision limits](results/ambiguity.csv)

* **Several contrasts per voter.** With shared hidden traits and bounded interaction degree, a sample linear in the number $q$ of active terms identifies the population function space up to a relabeling. This requires the contrasts to span those terms with a least singular value large compared with the root mean square error per ballot. A second set of expected forecasts at a fixed retention rate identifies every interaction order. The paper gives welfare bounds for arbitrary lists of personal accuracies under hidden assignment.
* **Individual types.** For well-conditioned linear forecasts with a proportional number of voters, the sharp scale of the maximum error per ballot permitting exact type assignments is $1/\sqrt q$. Under a root mean square bound $\varepsilon$, the optimal worst fraction of incorrect assignments is of order $\varepsilon^2$ in the stated range.
* **One contrast.** Under a density bound, finer rounding also permits recovery from one score per voter. For linear forecasts at proportional sample size, sufficient and necessary bit counts for recovering every assignment agree up to a logarithmic factor. The finite searches can be exponential.

## [When should a voting method add the ballots?](output/pdf/feasible.pdf)

[Proofs](paper/feasible.tex) · [Interaction tests](checks/feasible.py) · [Counts](results/feasible.csv) · [Graph simulations](checks/graph_scores.py) · [Welfare gains](results/graph-scores.csv) · [Accuracy floors](checks/accuracy_floor.py) · [Regret estimates](results/accuracy-floor.csv)

* **Testing all point systems.** Suppose the posterior utility vector depends on the average report. Under full support and regularity at a complete tie, one linear tally computed at that tie tests whether any additive scores can approach the unrestricted optimum. The scores may depend on each voter's entire ballot and vary across voters.
* **Approval, ranking and cardinal ballots.** With a common tendency and symmetric baselines tilted by the reported points, adding the points maximizes expected welfare and minimizes worst regret on every orbit. Examples include Approval with voter-specific logistic thresholds and electing the top $k$ members of a committee.
* **Interacting issues.** With a shared favorite, Gaussian individual variation and hidden personal accuracy, an exact geometric test classifies the voting problems where Score is optimal over all methods. On pair interactions with common calibration below one, each edge must belong to at most one cycle. Resolve an inconsistent cycle by reversing its weakest comparison. For arbitrary interaction supports a posterior rule uses the mean reports and a single matrix of accuracy moments, even with uncertainty about the electorate.
* **Unknown calibration.** Suppose every interaction has the same unknown average multiplier in $[c,1]$, for fixed $c<1$. The posterior rule computed at $c$ is exactly minimax for all sufficiently weak and all sufficiently strong signals, including all sufficiently large electorates at fixed strength and noise. For intermediate signals a one-dimensional optimization gives the rule.

## [Voting with many alternatives](output/pdf/slates.pdf)

[Proofs](paper/slates.tex) · [Design checks](checks/slates.py) · [Borda curves](results/slates.csv) · [Continuous scores](checks/slate_scores.py) · [Perturbation tests](results/slate-scores.csv)

Each voter reports an approval set, a vector of scores in $[0,1]$ or a ranking with specified rank utilities. The conditional mean after a ballot weights that ballot by a personal rate and the voter's prior means by the remaining weight. Voters are independent. All ballot laws and all rates above a common floor $r$ are allowed separately for each voter.

* **Exact values.** For any $n$ voters and integer $d\ge 2n+5$, take $M=1+[n(d-1)-1]d^n$ alternatives. Ordinary Approval is minimax on approval sets. A lottery giving positive probabilities linear in total scores above a common cutoff is minimax on the entire score cube. Both have worst regret $(1-r)(1-(n+1)/(nd))$ against the informed rule. The proof also bounds the value between these menu sizes.
* **Growing menus.** A two-variable optimization gives a finite upper bound and the sharp leading answer for Approval, Score, normalized Borda and fixed-fraction approvals under the stated growth conditions. It depends on $(\log M)/n$ and the average number of points per option. The rule uses a lottery between the score leader and uniform choice.
* **Complete rankings.** With normalized Borda utilities and $r=0$, the probability of using the leader falls to zero when $M$ reaches $2^n$ in this construction. The paper compares the limiting regret with always choosing a Borda leader.

## [Optimal voting on finite menus](output/pdf/menus.pdf)

[Proofs](paper/menus.tex) · [Integer verification](checks/two_approvals.py) · [Ordered-profile LPs](checks/menu_games.py) · [Comparisons](results/menu-games.csv)

Voters are independent. The expected utility vector after a ballot is a weighted average of its scores and the person's own prior mean scores. The weight on the ballot can differ arbitrarily across people above a common floor. A rule sees only the ballots. Its regret is measured against a rule that knows the voter laws as well.

* **Two approval ballots.** A voter approves A and another approves B and C. With three alternatives and every approval distribution allowed, the optimal tie changes at a sharp floor of $1/7$. Below it, each member of the pair gets slightly more than a third. At zero each gets about 34.16%, while the singleton gets 31.68%. Every rule using only totals has strictly higher worst regret in this range. At or above the threshold ordinary approval totals with fair ties are minimax.
* **First and last choices.** Plurality is minimax for two voters with any number of alternatives at every floor. For every electorate size $n$, Plurality and Veto are minimax on their respective ballots at floors at least $n/(n+1)$.
* **All finite ballots.** A worst electorate for an anonymous rule needs at most one distribution per affinely independent support of score differences. The number of distinct laws is bounded independently of electorate size. A finite mixture of worst lists certifies optimality. A linear program computes a rule with an explicit error bound. This allows arbitrary feasible packages, rankings with specified rank utilities and separate approval sets.

## [Majority with unequal perception](output/pdf/majority.pdf)

[Proofs](paper/majority.tex) · [Shared approvals](paper/shared_approval.tex) · [Finite optimality checks](results/majority.csv) · [Large-election calculations](results/majority-limits.csv) · [Rational certificates](checks/approval_certificate.py)

Each voter has a true preferred side and reports a perceived one. The probability of favoring a given side is the same for that person's true preference and report. Propensities and nonnegative correlations can vary arbitrarily across people. Conditional on the types, voters are independent and have equal stakes.

* **Every electorate size.** Majority with fair ties minimizes worst expected loss in the fraction of true interests served, compared with a method knowing each voter's law. This holds for every lower bound $r$ on the correlations. It also holds against a benchmark told only the list under uniform hidden assignment. A least favorable list consists of some certain votes and voters with one common propensity. The paper gives the exact value.
* **Interaction terms.** Separate majorities on preferred parity features maximize this guarantee whenever every combination of feature signs is possible. Examples include pairwise interactions on a forest with one main effect per tree. A general reduction for any finite menu shows when the worst loss of each rule is realized at the lowest allowed perception rate.
* **Close elections.** For odd $n$ majority attains the informed optimum on every allowed list exactly when $r\ge n/(n+1)$. For even $n$, ties can still cost welfare below perfect perception. We derive the joint limit as elections grow and perception improves.
* **Continuous scores at finite $n$.** For arbitrary score laws on a polytope and a common lower bound of zero on individual rates, solving the problem on its vertices suffices exactly. This connects scores in a cube to separate approval sets. On a binary comparison, convert each intensity $y$ in $[-1,1]$ to a vote for one with probability $(1+y)/2$, independently, then use majority with fair ties. For positive lower bounds the paper gives an explicit approximation error on a finite grid. For any fixed rule on $M$ alternatives it suffices to test laws with at most $M$ reports per voter.
* **Scores and approvals.** Weighted Score is asymptotically minimax for independent bounded reports under the affine posterior model with no dominant voter. In a separate model allowing a common redraw of an entire correlated profile, a clipped linear lottery halves the best deterministic worst loss. With a single shared approval set, uniform choice among approved options is minimax for every menu size.

## [Optimal voting on overlapping agendas](output/pdf/agendas.pdf)

[Proofs](paper/agendas.tex) · [Three-block classification](paper/three_blocks.tex) · [General solver](checks/agenda_tree.py) · [Grid calculations](results/agenda-tree.csv) · [Row samples](results/agendas.csv) · [Interval bounds](results/branch-bounds.csv)

An election first chooses a row, then a column, then a row again. Each vote shows cardinal utility differences on the currently available packages. A temporary row choice determines what the electorate will learn before the column becomes permanent. The paper minimizes worst expected loss on arbitrary persistent tables of range at most one. The comparison allows all randomized procedures with the specified information, for every electorate size.

* **Three votes.** The overlap pattern of any three blocks gives a formula or a finite real algebraic test. With binary issues, the agenda $XY,YZ,XZ$ has value $1/4$. Changing the last ballot to $XY$ gives $3-2\sqrt{2}$. With a choice of which rows to inspect, the exact value depends on the allowed samples through the highest probability of inspection that can be guaranteed to every row.
* **Private memory.** With $m$ rows and a single probe, two columns require at most two private bits. The incumbent alone does strictly worse. Three columns require $\log_2 m+O(\log\log m)$ bits, while four or more columns again require at most two. The date and incumbent are public and the procedure can use fresh randomness.
* **Arbitrary agendas.** A finite game determines whether full recall always attains the best reachable outcome. On unrestricted tables, a fixed finite record can guarantee that optimum exactly when a single ballot opens all active issues. On a quadratic model, each extra alternating comparison improves the best worst regret by a factor of order $M$ with $M$ private states.
* **Interaction models.** For bounded convex families and linear observations, finite programs approximate the optimal randomized guarantee to arbitrary precision. If $r$ independent scalar measurements can precede a decision, $r\log_2(1/\varepsilon)+O(\log\log(1/\varepsilon))$ private bits suffice for accuracy $\varepsilon$ at fixed horizon. The leading coefficient is sharp over this class.

## [Optimal voting when ballots reveal voter accuracy](output/pdf/perception.pdf)

[Proofs](paper/perception.tex) · [Tensor weights](paper/strata.tex) · [Zero probabilities](paper/singular.tex) · [Higher moments](paper/flag_expansion.tex) · [Changes of winner](paper/boundary.tex) · [Confidence calculations](results/flags.csv) · [Moment tests](results/flag-moments.csv)

A finite ballot can indicate how well a voter understands their own utility. Each voter has an arbitrary joint law of utility and report from a specified family. Voters are independent given the types, with a uniformly hidden assignment of an arbitrary list. The paper gives an exact count calculation at every electorate size. In large elections with equally good alternatives in prior expectation within each type, it gives the sharp minimax loss against a rule told the list or the identity of each type. The formula remains valid when some types never cast some ballots.

* **Different prior favorites.** Even when each type favors different options in expectation, vanishing worst regret is possible precisely when a fixed subset always contains a prior winner and its prior comparisons are affine in expected ballot frequencies. A single point system then gives $O(n^{-1/2})$ regret. The sharp limiting constant comes from Gaussian comparisons at ties, with arbitrary ballot supports. The comparison can require optimizing a decision function.
* **An optimal construction for equal prior means.** Use a small random sample to estimate expected ballot frequencies. On the rest, apply a lottery over additive point systems to combinations of counts whose means do not change with the type. The lower bound covers all randomized rules.
* **Confidence flags.** A preferred sign and a binary confidence report give an explicit rule. At channel strength 0.8 the best limiting worst fraction of the gain with a known list is 94.36%, compared with 78.09% for ordinary majority. With equal abilities majority is optimal.
* **How many moments matter?** Exact gains for every method can determine the entire ability list. In the confidence model, if the first differing moment is $k\ge3$, the largest possible gap in the value of the same rule on two lists has leading term proportional to $|m_k-m'_k|n^{-(k-1)/2}$. The paper computes its coefficient.
* **A finite bound.** With a common distribution of residual reports within each of a fixed number of categories, a tally using category-specific mean interaction weights is within $O(1/n)$ of the known-list optimum under the stated centering and second-moment conditions. The proof allows continuous reports and correlated errors on issues.

## [Optimal voting on a shared utility landscape](output/pdf/shared.pdf)

[Proofs](paper/shared.tex) · [Exact checks](checks/shared.py) · [Close elections](results/near-ties.csv) · [Unknown accuracy](results/near-endpoints.csv) · [Repeated votes](results/observed-types.csv)

A voter forecasts utility using imperfect information about their own traits. Each trait is retained with probability $r_i$ and otherwise redrawn. The assignment of rates is hidden. The moments $m_b=n^{-1}\sum_i r_i^b$ determine how much weight to give products of $b$ traits.

* **Every electorate size.** With a known landscape and a measurement of voters independent of the utility draws, a shorter report preserves all attainable expected welfare exactly when it preserves the posterior means of all active trait products averaged over voters. On a fixed menu, regret from using the wrong moments is bounded above and below by positive constants times the sum of squared errors on active orders divided by $n$. With $k$ active orders, a mixture of at most $k+1$ possible moment vectors determines a single exact minimax tally for the rule seeing the landscape and proxies.
* **Close elections.** The leading regret of ordinary Score is $\sum_b L_b^*(1-m_b)^2/(2n)$. The weights measure how strongly each trait order changes comparisons tied for first place. The paper estimates them directly on the original generator. It also solves the choice of one binary question per voter to leading order. A binary model with uniform common margin gives exact formulas for every $n$.
* **Score ballots alone.** If all accuracies are possible, average ordinary Score with the mean counting each distinct centered report once. This attains the leading minimax regret among all randomized rules using these ballots, one quarter of Score's worst leading regret when the latter is positive. This uses exact reports and fixed dimensions. At $K=4$ with 100 voters, all 2,500 simulated ballots lacked some types. Reporting separate local contributions greatly reduced the coverage requirement.
* **Memory and imperfect perception.** A correction to the 91-vote procedure below reached the optimum in conditional expected welfare in 4,998 of 5,000 trials with 100 voters, $K=1$ and mean retention 0.5. The comparator knows the landscape, proxies and accuracy list. It averages over the unobserved true traits and assignment.

## [Voting with unobserved types](output/pdf/completion.pdf)

[Proofs](paper/completion.tex) · [Exact checks](checks/hidden_types.py) · [Reconstruction experiment](checks/completion.py) · [Estimates and standard errors](results/completion.csv)

When several voters consult the same utility table, a repeated ranking gives evidence about how common that ranking is in the electorate and about how many distinct rows produced it. Under independent, identically distributed rows and uniform proxy labels, the optimal tally gives explicit weights to repeated scores, rankings and approvals. Plurality and Veto are optimal for first and last choices under candidate symmetry and a common nonnegative normalized accuracy. The paper gives an exact posterior calculation for arbitrary samples with specified linear observation models, including the original split NK tables.

For scalar reports on a shared sparse interaction table with a coefficient density, the rule can reconstruct unseen forecast values. With interactions through fixed degree $k$, $O_k(q+\log(1/\delta))$ voters suffice with probability $1-\delta$ for $q$ active coefficients including the constant. This uses exact arithmetic and may require exponential search. For all products through degree $k\le p-2$ on $p$ traits, completion identifies the different accuracy weights for odd $k$. Even $k$ can pool adjacent orders. A single additional mean of exact hypothetical forecasts removes the ambiguity.

In a test using short equalities alone, 96 voters revealed on average 9% of 1,024 possible forecasts on ten additive traits. All were recovered in each of 400 runs. With four interacting pairs, full recovery at 96 voters fell to 82%. At 48 voters on the same design, using the partial completion increased average loss.

## [Optimal voting with interacting issues and unequal perception](output/pdf/tensor.pdf)

[Theory](paper/tensor.tex) · [Tests across procedures](paper/classes.tex) · [Package tallies](paper/packages.tex) · [Many-issue limit](paper/package_limit.tex) · [Shared landscapes](paper/trait_order.tex) · [Exact examples](results/package-exact.csv) · [Simulation](results/package-limits.csv)

The paper connects the interaction tensor to the choice of a voting method. If a voter reads each binary issue correctly with probability $(1+r_i)/2$, independent errors multiply an effect of order $s$ by $r_i^s$. With a hidden assignment of abilities and an invariant law of reports, the optimal rule weights that effect by $m_s=n^{-1}\sum_i r_i^s$. A more general formula handles simultaneous errors about issues and personal circumstances. It gives the value of every fixed procedure, including procedures with memory.

| Question | Result |
|---|---|
| Which electorates determine a guarantee? | If every list is allowed, the worst regret against a benchmark told the list with hidden assignments occurs on a homogeneous electorate. For a fraction of the gain with identified voters, testing one informed voter at a time suffices when an entirely uninformative type is possible. Both reductions allow procedures with memory. |
| Which continuous point systems attain the unrestricted optimum? | With full support on the stated coefficients and at least three voters, all optimal additive tallies give a common positive scale to each connected component of interacting effects, up to irrelevant offsets. With two voters the only extra freedom is on isolated issues. |
| What is the value of knowing individual abilities? | For independent Gaussian coefficients the optimal gains use the moment vectors $(m_s)$ when identities are hidden and $(\sqrt{m_{2s}})$ when known. At a single order $k$ their ratio is exactly $m_k/\sqrt{m_{2k}}$ for every electorate size. |
| What if the distribution of accuracy is unknown? | The optimum against all randomized procedures reduces to a convex optimization in the active orders. For two standard Gaussian main effects and an interaction the best guaranteed fraction of informed gain is about $0.95411/\sqrt n$ when any voter might be the only informed person. |
| How should rankings and approvals be counted on packages? | Under exchangeable perceived package values, spread expected rank points or approval counts according to issue error probabilities. If all package names must be interchangeable, every such rule retains the same fraction of its own perfect-perception gain. |
| How many alternatives should voters approve? | For independent uniform package values and issue correlations bounded away from zero and one, a top half is asymptotically best as issues grow. The optimal top-half ballot retains $\sqrt{3}/2$ of the ranking gain in the limit, uniformly over electorate sizes, including one voter. |
| Which electorate can achieve higher welfare on every menu? | In the shared-trait model with observed proxies and a known landscape, a convex hull of signed moment vectors gives an exact test at every electorate size. Two alternatives suffice to test the comparison. |

The models differ in the information available to the rule. A shared landscape with errors in personal traits fits the first and last results. Independent mistakes about issue orientation require the additional invariance in Section 2.

## [Learning a welfare landscape from repeated votes](output/pdf/learning.pdf)

[Theory](paper/learning.tex) · [Imprecise comparisons](paper/stable.tex) · [Experiments](paper/experiments.tex) · [Exact decoder](checks/learning.py) · [Designed agenda](results/learning-nk.csv) · [Random pairs](results/prefix-nk.csv) · [Certification times](results/random-memory-nk.csv)

A rule can use changes in reported utility differences to learn which issues interact. For the continuous split NK model with 25 shared issues and $K=1$, a fixed sequence of 91 votes on pairs suffices to attain the **global maximum** almost surely. The procedure needs only the mean score differences on each offered ballot. It succeeded in all 5,000 tests with the original generator. If shared issues can interact, every fixed finite number of private states incurs strictly positive expected loss on this agenda, even with the incumbent available for signaling.

For fixed $K$ on typical split dependency graphs, order $d\log d$ independent random pair votes suffice with high probability for $d$ issues. This is also the order needed to offer every issue. The paper gives sharp worst-case orders for designed agendas across all allowed dependency graphs and all table values.

With bounded errors of size $\varepsilon$ on the mean half-differences, a separate designed agenda uses order $d\log(2d)$ votes and achieves terminal loss of order $d\varepsilon$ on the sparse interaction supports described in the paper. An explicit linear program fits the coefficients. A [numerical check](checks/stable.py) tests the bounds on 216 weighted optimization problems. The proof gives a finite record bound with unrestricted computation.

With **99 random votes** a rule that waits for evidence of interactions and then learns a partial graph reduced the mean shortfall at $\alpha=.5$ from 0.437 for Score to 0.341 in 1,000 paired runs. It did worse on 206 of those runs. This exploratory comparison uses a fixed horizon and accurate local reports. The proof of exact recovery at vote 91 uses the designed agenda. None of the 5,000 random agendas completed the more conservative certification and implementation procedure by vote 99.

## [How much of an election should be remembered?](output/pdf/links.pdf)

[Proofs](paper/links.tex) · [Exact checks](checks/links.py) · [Optimal group sizes](results/link-groups.csv)

Early ballots reveal the matching between $m$ pairs of linked decisions. Later ballots reveal what voters want. With equally valuable links and enough accurate comparisons, a rule storing a fraction of $m\log_2 m$ bits captures the same fraction of the gain from full recall to leading order. The upper bound covers every randomized procedure using the public incumbent. For unequal links, record the ones with the largest expected welfare benefit from adapting to the later reports.

For binary signals with sufficiently strong independent later directions, the paper solves the joint limit for rounds of accurate comparisons and record size. With fresh noisy early reports the number of rounds needed for a positive fraction of the full gain has a threshold governed by the information in the voter profile. This model has a specific sequence of revisits. The finite-record paper below allows arbitrary agendas.

## [What should a voting rule remember?](output/pdf/memory.pdf)

[LaTeX source](paper/memory.tex) · [Repeated revision theorem](paper/reopening.tex) · [Exact record comparisons](results/memory.csv) · [Backward induction](checks/reopening.py)

When one central issue returns between decisions on new issues, the current Score winner and a single stored cutoff attain the full-recall optimum under exchangeable, independent columns and the stated monotonicity conditions. This is an interacting model with a known law. A rule can act on a negative current score because the central issue will reopen. For binary reports, sometimes a single bit suffices and every rule without a private record does strictly worse.

For general finite elections the paper constructs an optimal procedure for each record size, allowing the public incumbent to transmit information. It bounds the loss of storing $M$ private states by order $M^{-2/d}$ for fixed horizon under a bounded $d$-dimensional representation of continuation values. A family of elections on interacting pairs attains that exponent. In one model the exact loss relative to full recall is $1/[24(2M+1)^2]$. The strongest procedure with no private record corresponds to $M=1$.

## [Optimal voting with unknown preference intensity](output/pdf/robust-rankings.pdf)

[LaTeX source](paper/rankings.tex) · [Exact solver](checks/robust_rankings.py) · [Finite certificates and tie lotteries](results/robust-rankings.csv)

Suppose voters submit independent uniform rankings and higher ranks have weakly higher expected utility. How much of the expected gain over random choice can a rule guarantee relative to a rule told the utility gaps? With $m$ alternatives just $m-1$ threshold tests suffice for the finite optimization. If any one voter could be the sole informative voter, Plurality with uniform ties is optimal. With common unknown calibration, the optimal large-electorate scores from best to worst are

$$
v_j=h_j-h_{j-1},\qquad h_k=\sqrt{k(m-k)/m}.
$$

The best guarantee over all randomized rules tends to $1/\lVert v\rVert_2$. With ten candidates it is 69.17%, compared with 52.22% for Borda. A bound on the concentration of voter reliability gives a family of intermediate problems. The benchmark, voter model and placement of the expectation in this ratio matter.

## [Voting with hidden interactions](output/pdf/hidden-interactions.pdf)

[LaTeX source](paper/hidden.tex) · [Exact game solver](checks/hidden_interactions.py) · [Examples](results/hidden-interactions.csv)

An early election reveals current cardinal utilities, and a later election can change their differences. Given bounds on those changes, a finite matrix gives the exact minimax lottery on every first ballot, including when some issues reopen. Regret compares the expected terminal welfare of a rule to the best reachable package on each fixed landscape. The comparison ranges over every randomized procedure using the same ballots.

For two disjoint ballots with binary pair interactions bounded in magnitude by $b_{ij}$, let $B$ sum the bounds across the two blocks. In the worst case over admissible landscapes the optimal randomized regret is $2B$. Deterministic Score attains $4B$, the optimum for deterministic rules and for rules respecting unanimous strict favorites. With several disjoint blocks and general bounds on changes in comparisons, the sharp guarantees add. For arbitrary repeated blocks the paper gives a bound.

## [When are Score and Borda optimal?](output/pdf/voting-optimality.pdf)

[LaTeX source](paper/main.tex) · [Ballot information](paper/information.tex) · [Exact checks](checks/foundations.py)

Score is first compared with the best outcome reachable on each agenda. For partial information, the benchmark is the highest expected welfare attainable using the same observations.

| Question | Result |
|---|---|
| When does Score attain the best reachable outcome on every agenda? | For accurate utilities, distinct welfare values and complete edits of each block, exactly when the block updates commute. An interaction with Walsh coefficient $c$ split across $h$ final voting dates contributes at most $4\lvert c\rvert\lfloor h/2\rfloor$ to the loss bound. |
| When does Borda maximize expected welfare from rankings? | For independent candidate signals with increasing nonconstant calibration, Borda is optimal across all electorate and candidate counts exactly when expected utility is affine in signal percentile. For combinations of two additive issues a separate formula depends on the dispersion of stakes. |
| When does unweighted Approval remain optimal with different voter cutoffs? | For independent signals, the same affine calibration characterizes optimality over all exogenous cutoff lists. If voters instead report only their top $k$ as a set, the highest count is optimal for any fixed common $k$ and any increasing calibration. |
| What fraction of the full-ranking gain survives a coarser ballot? | Under neutrality, independence across voters and finite second moments, the large-electorate ratio is the ratio of the root mean squared lengths of the two centered posterior utility vectors. |
| Which features of voter accuracy determine the ranking of procedures? | Under the hidden-assignment product model with independent initial conditions, interaction order bounds the number of accuracy moments that enter every procedure’s value, including procedures with memory. |
| What is the value of knowing the environment? | For affine rule values and a compact convex set of attainable coefficients, minimax regret equals the largest gap between the average optimal value and the optimal value at the average parameter. |

The tensor expansion separates interactions among issues from interactions between issues and voter traits. The former govern the loss from revising issues at different dates. The latter determine how forecast errors enter expected welfare.

### A common characterization

Let $q$ be the percentile of a voter’s signal for a candidate and $h(q)$ the expected utility given that percentile. With signal–utility pairs drawn independently from a common law across voters and candidates, continuous signal distributions and nondecreasing, nonconstant $h$, the following are equivalent.

1. Borda is welfare-optimal from full rankings for every number of voters and candidates.
2. Approval is welfare-optimal from threshold reports for every electorate and every fixed list of cutoffs, even when competing rules observe those cutoffs.
3. $h(q)=a+bq$ almost everywhere, with $b>0$.

At a fixed candidate count Borda optimality is equivalent to approval counts being optimal for every list of prescribed set sizes. Under neutrality and independent voters with finite second moments and strictly increasing mean utility by rank, the complete curve of top-set efficiencies recovers the optimal rank scores up to a positive affine transformation.

For independent uniform utilities, [Weber’s formulas](https://pdf.stafforini.com/weber-1978-comparison-public-choice.pdf#page=71) imply that a top-$k$ ballot retains a limiting fraction $\sqrt{3k(m-k)/(m^2-1)}$ of the full-ranking gain over random choice for $m$ alternatives. [Exact finite-electorate comparisons](results/ordinal-information.csv) give the corresponding ratios for three and four alternatives.

## [Welfare-optimal aggregation of issue priorities](output/pdf/priority-ballots.pdf)

[LaTeX source](paper/priority.tex) · [Example profile](examples/README.md) · [Exact calculation](results/priority-ballots.csv) · [NK simulations](results/priority-nk.csv)

For additive stakes, independent voters, exchangeable magnitudes and independent fair preference directions, the companion paper optimizes both the reporting rule and the tally. Under a bound on the number of symmetric priority messages of a single format, an optimum groups consecutive ranks and assigns each issue the expected stake of its group. The paper also gives an equilibrium result, a bound on estimation error and an extension to repeated decisions.

For six issues, 100 voters and independent uniform stakes, the set of the three strongest issues retains 78.7% of the full ranking’s additional expected welfare over separate majorities. Three ordered pairs retain 92.1%. The simulation section compares the same fixed tallies in 6,000 elections on interacting landscapes using the [split NK model](https://arxiv.org/abs/2606.02813) and [original generator](https://github.com/joshnunley/voting-optimization).

These manuscripts are research drafts. AI tools assisted with derivations, writing, review and code. The results have not undergone journal peer review.

## Further research notes

| Question | Note | Scope |
|---|---|---|
| Which accuracy distributions determine rule comparisons? | [Accuracy tests](notes/accuracy-tests.md) | Product traits, finite population tests and a 100-voter simulation |
| Which features distinguish models of repeated elections? | [Model criteria](notes/voting-model.md) | Interests, feedback, conflict and welfare |
| When is greedy Score globally optimal? | [General results](notes/general-optimality.md) | Complete edits on arbitrary blocks, distinct welfare levels |
| What does the first round tell us about a runoff? | [Additive distortion in a runoff](notes/additive-runoff.md) | Persistent rankings, fixed finalists or plurality advancement |
| What can a ranking of four packages reveal? | [Ordinal rules](notes/ordinal-optimality.md) | Four packages on two additive issues, current ballots or linked history |
| How does forecast accuracy matter? | [Voter alignment](notes/voter-alignment.md) | Persistent mistaken forecasts and issue expertise |
| Can individual ballots improve on policy means? | [Two elections](notes/voting-axioms.md) | Gaussian fields and a test in the split NK model |
| Can the best stationary rule change with interaction strength? | [Constructed example](notes/tensor-voting.md) | A particular three-policy family |

The notes use different information sets. In particular, the 100-voter scores (15, 11, 4, 0) require the specified randomized tie rule and minimize worst expected regret in the **current-ranking additive benchmark**. General interacting landscapes remain an open problem.

## Reproduction

Run commands from the repository root with Python 3.10 or later. The thirty-two core checks need only the standard library. Run all thirty-two with `make check`, or run these commands individually.

~~~sh
python3 -B checks/foundations.py
python3 -B checks/additive.py
python3 -B checks/additive_runoff.py
python3 -B checks/finite_ranks.py
python3 -B checks/grade_moments.py
python3 -B checks/grade_certificates.py
python3 -B checks/tie_summary.py
python3 -B checks/plurality.py
python3 -B checks/runoff_counts.py
python3 -B checks/identity.py
python3 -B checks/hidden_interactions.py
python3 -B checks/ordinal_information.py
python3 -B checks/memory.py
python3 -B checks/learning.py
python3 -B checks/tensor.py
python3 -B checks/links.py
python3 -B checks/shared.py
python3 -B checks/hidden_types.py
python3 -B checks/approval_certificate.py
python3 -B checks/two_approvals.py
python3 -B checks/slates.py
python3 -B checks/feasible.py
python3 -B checks/scoring.py
python3 -B checks/tally_records.py
python3 -B checks/unanimity.py
python3 -B checks/flags.py
python3 -B checks/flag_moments.py
python3 -B checks/reopening.py
python3 -B checks/robust_rankings.py
python3 -B checks/priorities.py
python3 -B checks/accuracy.py
python3 -B checks/verify_structure.py
python3 -B checks/verify_optimality.py
~~~

These check the analytic formulas and rebuild the companion’s ballot calculations, the [100 accuracy lists](results/cubic-100.csv) and the [ordinal coefficient table](results/optimality-coefficients.csv). The [checks](checks/) directory includes exact enumeration, numerical tests and separate Monte Carlo experiments. The [results](results/) directory contains generated outputs. Keep assertions enabled.

The optional enumeration of worst ranked profiles under a utility budget uses C++17 and integer arithmetic.

~~~sh
mkdir -p tmp
c++ -std=c++17 -O3 checks/additive_counts.cpp -o tmp/additive_counts
tmp/additive_counts > results/additive.csv
~~~

### Building the papers

All twenty-seven PDFs are included. Build any one with its make target, or use the commands below for the complete set. The build requires latexmk and pdfLaTeX. The Python dependencies include ReportLab for figures.

| Paper | Build command |
|---|---|
| [What equal grades conceal about a runoff](output/pdf/runoffs.pdf) | `make runoffs` |
| [When does a finite sample of ballots suffice?](output/pdf/plurality.pdf) | `make plurality` |
| [What ties reveal about the strength of a preference](output/pdf/ties.pdf) | `make ties` |
| [How group size changes the accuracy of a voting scale](output/pdf/grades.pdf) | `make grades` |
| [How much must voters agree on the meaning of a rank?](output/pdf/calibration.pdf) | `make calibration` |
| [Four ranks suffice for optimal additive distortion](output/pdf/additive.pdf) | `make additive` |
| [What does voting by similarity select?](output/pdf/representatives.pdf) | `make representatives` |
| [How much of an earlier vote should be remembered?](output/pdf/records.pdf) | `make records` |
| [How many unanimous rivals can a favorite have?](output/pdf/unanimity.pdf) | `make unanimity` |
| [Which voting problems have an optimal point system?](output/pdf/scoring.pdf) | `make scoring` |
| [What can rounded scores reveal about an electorate?](output/pdf/rounded.pdf) | `make rounded` |
| [When should a voting method add the ballots?](output/pdf/feasible.pdf) | `make feasible` |
| [Voting with many alternatives](output/pdf/slates.pdf) | `make slates` |
| [Optimal voting on finite menus](output/pdf/menus.pdf) | `make menus` |
| [Majority with unequal perception](output/pdf/majority.pdf) | `make majority` |
| [Overlapping agendas](output/pdf/agendas.pdf) | `make agendas` |
| [Informative reports](output/pdf/perception.pdf) | `make perception` |
| [Unobserved types](output/pdf/completion.pdf) | `make completion` |
| [Shared utility landscape](output/pdf/shared.pdf) | `make shared` |
| [Interacting issues and unequal perception](output/pdf/tensor.pdf) | `make tensor` |
| [Learning a landscape](output/pdf/learning.pdf) | `make learning` |
| [Linked decisions](output/pdf/links.pdf) | `make links` |
| [Finite records](output/pdf/memory.pdf) | `make memory` |
| [Unknown preference intensity](output/pdf/robust-rankings.pdf) | `make rankings` |
| [Hidden interactions](output/pdf/hidden-interactions.pdf) | `make hidden` |
| [Score and Borda](output/pdf/voting-optimality.pdf) | `make main` |
| [Priority ballots](output/pdf/priority-ballots.pdf) | `make companion` |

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
python -B checks/package_limits.py
python -B checks/stable.py
python -B checks/completion.py
python -B checks/majority.py
python -B checks/menu_games.py
python -B checks/slate_scores.py
python -B checks/graph_scores.py
python -B checks/accuracy_floor.py
python -B checks/rounded.py
python -B checks/records.py
python -B checks/calibration.py
python -B checks/rank_data.py  # Fetch PrefLib data or supply --directory with the .soi files
python -B checks/representatives.py  # requires GCC or Clang with C++17
python -B checks/agendas.py
python -B checks/agenda_tree.py
python -B checks/branch_bounds.py
python -B checks/compare_voting.py
python -B checks/electorate.py
~~~

For the original landscape generator, use a separate checkout of [voting-optimization at 7051bac](https://github.com/joshnunley/voting-optimization/tree/7051bac757991c46e6ea64d8293fe24fd3530917) as a sibling of this project. The scripts import the code in that checkout. They write results only here. The first command reproduces Table 2 of the companion. The remaining commands reproduce companion checks, simulations and the diagnostics plot.

~~~sh
UROC=../voting-optimization/src/UROC
python -B checks/priority_nk.py --uroc "$UROC"
python -B checks/learning_nk.py --uroc "$UROC"
python -B checks/near_ties.py --uroc "$UROC"
python -B checks/observed_types.py --uroc "$UROC"
python -B checks/random_memory_nk.py --uroc "$UROC"
python -B checks/prefix_nk.py --uroc "$UROC"
python -B checks/cubic_nk.py --uroc "$UROC"
python -B checks/verify_optimality.py --uroc "$UROC"
python -B checks/check_voting.py --uroc "$UROC"
python -B checks/check_nk.py --uroc "$UROC"
python -B checks/check_trait_alignment.py --uroc "$UROC"
python -B checks/plot_diagnostics.py
~~~
