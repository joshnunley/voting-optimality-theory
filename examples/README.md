# A six-question pilot

Suppose a town can fund all six projects and wants advice on each one. The sample contains five fictional residents. It demonstrates the counting rule in [the paper](../output/pdf/priority-ballots.pdf), with no real voter data.

> Vote yes or no on each project. Add a star to the three projects whose outcomes matter most to you. You can star a yes or a no. A starred vote counts five on that question. Every other vote counts two. The higher total wins. A tie requires a fair draw.

Run the example from the repository root.

~~~sh
python3 examples/tally.py
~~~

The [sample file](ballots.csv) has one resident per row. In the first column three residents vote yes on the shelter, and two vote no. Only the two opponents give that issue priority. Separate majority votes favor the shelter 3 to 2. With three marks, support totals 6 and opposition totals 10. Each resident has exactly 21 weight units across all six questions.

This example explains how a result can change. Determining whether it improves welfare requires a separate measure of consequences. The 5 and 2 weights come from the uniform-stakes example. A local pilot could collect confidential estimates of impacts and compare the implied weights against the proposed ones.

## A practical comparison

1. Choose independently feasible decisions. Record any budget or policy links that require evaluating packages together.
2. Decide what a gain means before tallying. Record expected impacts for different groups, forecast accuracy, and the length of time each choice will apply.
3. Randomize pilot participants across direction-only, three-mark and full priority questions. Compare completion, time spent and consistency alongside outcomes. Account for sample sizes when comparing different groups.
4. Estimate the average stakes in each group on separate training data. Evaluate on held-out decisions using an independent measure of consequences and uncertainty. Comparing winners alone cannot identify the better policy.
5. If using historical ballots, measure whether they improve decisions enough to justify retention. Collect only information needed for the pilot.

The script is an educational calculator. It displays ties, leaves any random draw to the pilot protocol, and rejects incomplete example rows. It supplies no election infrastructure. Use synthetic data in this public repository.
