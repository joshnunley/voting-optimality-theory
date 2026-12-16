# A disjoint test of what tied ballots conceal

The [runoff analysis plan](runoff-validation.md) covered participants completing two grade ballots with the same number of grades. In all eight of those ballot comparisons, dividing ties equally gave worse aggregate estimates of the share choosing a candidate in a hypothetical runoff than a simple contextual forecast. That forecast was developed after seeing both years of the paired results. It gives a tied report a fraction 1/4 of an even split and 3/4 of the division among strict reports on that pair. The coefficient is a round value near the fits in the paired groups. The rule never changes the predicted side with larger support.

## Test group and main outcome

Keep only participants who did **not** submit two grade scales of the same length in the same year. Test the rule on their Approval ballots in the same 2017 and 2022 experiments. The published archives and the aggregate frequencies of participation and responses were available during exploration. This document records the comparison before computing the runoff forecasts for these other participants. Candidate fields and the experiment are shared. Participant keys are disjoint within year. The scope of the test is transfer to new records including a different ballot, with no claim of a new election.

For each pair use respondents with that ballot and an explicit choice on that pair, as in the earlier plan. A voter marks a strict preference if they approved just one of the two. Include all pairs. Use the first record in any duplicate. The target is the share of those respondents who chose the first candidate. Primary metric is the square root of the mean squared error across unordered candidate pairs in a year.

Compare the forecast with the smallest possible error of **any table of individual probabilities** using just those two grades, treating candidates neutrally. Allow an entirely different best table for each pair, fitted knowing the runoff answers. With two grades the interval of attainable shares is centered on half and extends to the two values attained by assigning all strict reports to the higher or to the lower grade and dividing ties equally. The prediction is that the contextual forecast will have lower error than this bound in each year. Report both years regardless. Also compare equal division and allocating in proportion to all strict responses. Forecast half if all reports are tied.

## Secondary checks

* Repeat for each three- or four-grade form outside the paired samples with at least 250 distinct respondents and at least two responses per pair. These groups may overlap the Approval samples. Each unordered grade combination may have its own predicted probability. Also give the weaker bound from allowing any predictions between zero and one on strict comparisons while keeping tied predictions at half.
* Resample participants as units, preserving the collection of answered pairs. Check the main Approval comparison on records with eight distinct pairs, each name appearing at least once and no more than twice.
* Report the effect on the probability forecast of the individual choice, using the strict division among other participants on that pair for each person with a tied ballot. Report the error in the estimated division among people who gave equal grades.

The formulas and tests concern aggregate prediction from the reported ballots. They do not assume that the respondents who answered a particular pair represent the population.
