# What can a ballot tell us about a group?

In the 2017 French experiment, two candidates received the same approval mark from 1,531 of the 2,655 participants who answered a hypothetical runoff question about them. Among the 1,124 participants who distinguished the candidates, 89.5% approved Jean-Luc Mélenchon over Philippe Poutou. **Among the people who gave the two candidates the same mark, 79.6% chose Mélenchon in the runoff question.**

The ballot of any one tied voter gives no direction to a prediction that treats candidate names symmetrically. The other ballots give a direction. Whether it carries over to the tied group is a question the experiment can answer.

## How the example works

| Calculation | Predicted share for Mélenchon |
|---|---:|
| Count each strict report and divide the rest equally | 66.7% |
| Use the split among the 1,124 who distinguished the candidates | 89.5% |
| Move three quarters of the way from the first prediction to the second | 83.8% |
| Observed in the separate runoff question | 84.5% |

The three forecasts agree about the winner. Even a forecaster allowed to assign **every** strict report to Mélenchon could reach only 71.2% if constrained to divide the ties equally. The [pair counts](../results/runoffs-pairs.csv) give the calculation under 2017, Approval, main sample, names 10 and 11.

The direction can be wrong. In the 2022 comparison between Éric Zemmour and Marine Le Pen only five of 101 participants approved exactly one. Three of the five favored Zemmour. Just eight of the other 96 chose him. The weighted forecast was 57.6% against 10.9% observed. This is the largest absolute error for that forecast in the 2022 Approval test.

## Three comparisons

The studies vary both what a rule observes and what is hidden from it.

| Observed | Hidden target | Finding | Limit |
|---|---|---|---|
| [Approval marks](../output/pdf/runoffs.pdf) | Share choosing each candidate in a separate hypothetical runoff | In the two test samples the weighted forecast reduced root mean squared error from 16.0 to 10.2 and from 19.9 to 12.4 percentage points. | The split among strict reports alone came close. Neither adjustment changes the predicted winner. |
| [Three or four grades](../output/pdf/grades.pdf) | Differences in separate 0–100 ratings | Fitting nondecreasing points to each scale gives a small individual advantage to the ballot starting at zero. For group averages the one starting at −1 leads from sizes 2, 2, 2 and 4 onward. | The thresholds describe draws from the four empirical samples. All full-sample leaders agreed. |
| [Ranks and ties from 0–10 ratings](../output/pdf/ties.pdf) | Relative size of positive gaps between adjacent ranks in other respondents | Across 50 held-out party surveys, tie frequencies reduced squared error by 74.7% against constant gaps and 60.2% against historical estimates by rank and field size. | The rule selected the highest-rated party in 45 surveys, average-rank Borda in 46. Applied to separately elicited French grade ballots, it missed the relative mean ratings by more than Borda in all eight comparisons. |

The French tests use the [2017](https://doi.org/10.5281/zenodo.1199545) and [2022](https://doi.org/10.5281/zenodo.10568799) online *Voter Autrement* experiments. Their participants volunteered, could skip questions and could revise answers. The surveys use the [CSES Integrated Module Dataset](https://doi.org/10.7804/cses.imd.2024-02-27). The measurements describe expressed opinions in these exercises. No comparison observes the utility of living with the chosen outcome.

## Why changing the target changes the answer

For a fixed scoring rule let $e$ be its signed error for one person on a given comparison. For independent draws, the error of the mean over $n$ participants has expected square

$$
(\mathbb E e)^2+\frac{\operatorname{Var}(e)}{n}.
$$

On a pair where many people gave the same grade but most of them preferred the same side, dividing ties equally creates a systematic error. A different scoring convention may generate more individual mistakes that cancel. The first term survives aggregation. The second shrinks with group size. The [grade paper](../output/pdf/grades.pdf) optimizes the points again at each size and shows how to verify the comparisons at every size from two matrices.

Winner selection discards yet another piece of information. It depends on whether a predicted margin crosses zero. In the [paired runoff comparison](../output/pdf/runoffs.pdf), the scales starting at −1 had smaller share errors in all four main samples, yet the zero-based scales called more winning sides correctly in each. Omitting incomplete grade forms weakened the latter comparison. A method that more faithfully measures large leads can still miss a few very close contests.

## Which observations were held out?

* The grade-scale exploration used both years and 7,781 matched records with complete sliders. Its repeated splits use other participants from the same candidate fields. The simple point multipliers were chosen after seeing both years.
* The [runoff comparison](https://github.com/joshnunley/voting-optimality-theory/blob/ec68165/notes/runoff-validation.md) used 14,042 records with both grade scales of a given length and at least one runoff answer. These partly overlap the slider study. The weight of three quarters was selected here.
* The [Approval test](https://github.com/joshnunley/voting-optimality-theory/blob/12a6d4b/notes/approval-validation.md) excluded those with paired grade scales and used 21,316 other records. Forecasting the runoff answers of the paired groups from all the other Approval forms was an additional check. The people differed while the years and candidates remained the same.
* The [survey test](https://github.com/joshnunley/voting-optimality-theory/blob/c0fb1ba/notes/tie-validation.md) held out Module 5 after exploring earlier modules. The reported results use 65,195 complete party-rating records from 41 polities. A polity can recur between development and evaluation.

The analysis plans are dated project records. The surveys and experimental archives were publicly available when the plans were written.
