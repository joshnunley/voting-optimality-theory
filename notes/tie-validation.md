# Validation plan for recovering rating differences from ties

This document records the analysis chosen after exploration of Modules 1–4 and before evaluating Module 5 of the [CSES Integrated Module Dataset, 27 February 2024](https://doi.org/10.7804/cses.imd.2024-02-27). It is a dated project record. All modules are in the same public archive. The split is by study, so a polity can recur.

## Samples

Use IMD1004 to identify studies. Hold out all studies marked IMD1008_MOD_5. For parties (IMD3008_A through I), include each column with at least 65% of respondents reporting an integer 0 through 10. Require at least three such columns and at least 500 respondents observed on all of them. Use complete rows and equal respondent weights. Repeat separately on leader ratings (IMD3009_A through I). Treat leaders as a secondary check because the respondents can overlap. Sensitivity analyses will use the first four columns with 500 complete responses, and IMD1010_1 sample weights on the main menus. This is a description of the selected survey respondents.

## Main prediction

Within each study sort each respondent's selected ratings in descending order. At adjacent positions k and k+1 define the gap G to be their difference. A weak order reveals whether G is zero. From one random half of respondents estimate the proportion q of ties at each k. Use

    f(q) = q^(-1/3) - 1
    u(q) = f(q) / (1-q).

The exponent was chosen after comparing transforms on the earlier modules. For numerical endpoints use half an observation of each outcome in estimating q. The primary target is **mean G among respondents with G strictly positive** at each k in the other half. Divide that vector and the prediction u by their own means over k. Compare the resulting shapes, which do not use an estimate of the overall rating scale. Use both directions of 20 random half splits per study. Omit a direction if any target is undefined. Average sums of squared errors across splits, sum over studies and report one minus their ratio to the squared error of predicting a constant one. Report a paired bootstrap over polities (IMD1006) as a sensitivity to study mix.

Report also the corresponding fit of f to all gaps including zeros, of minus log q and its positive-gap version, and of normalized mean shapes learned in the earlier modules by menu size and position. The between-respondent split avoids sharing a count of ties between predictor and target. Comparing positive gaps removes the arithmetic contribution of zeros to the target.

## Voting comparisons

Use all complete weak orders in a study. Give each respondent a step of u at each strict break and zero at a tie. Sum the steps above the bottom tier to score each party. Normalize the aggregate scores to unit mean individual range and subtract their mean across parties. Compare with the corresponding centered mean rating vector divided by the mean individual rating range. Report within-study root mean squared error, winner losses on the original 0–10 scale, and agreement. Compare fractional first-place votes, average-rank Borda, equal steps per strict break, equal steps normalized to span one per nonconstant ballot, and a common rank curve based on the actual average sorted ratings with average points for tied ranks. Explore failures explicitly.

These comparisons use orders derived from the ratings themselves. They measure the information surviving coarsening on this scale. A separately elicited ballot could differ. The study does not identify latent utilities or effects of changing an electoral institution.
