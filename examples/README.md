# A profile on six binary issues

The [profile](ballots.csv) consists of five ballots. Each row specifies a direction on each of six issues. A star denotes membership in the upper group of three. Under the independent uniform model in the [companion paper](../output/pdf/priority-ballots.pdf), mean strengths in the two groups are 5/7 and 2/7. Multiplying both by seven gives integer weights 5 and 2.

| Issue | Yes | No | Weighted yes | Weighted no |
|---|---:|---:|---:|---:|
| A | 3 | 2 | 6 | 10 |
| B | 3 | 2 | 9 | 7 |
| C | 4 | 1 | 17 | 2 |
| D | 3 | 2 | 12 | 7 |
| E | 1 | 4 | 5 | 11 |
| F | 3 | 2 | 15 | 4 |

Only issue A changes sign. All three positive votes have weight 2, while both negative votes have weight 5. The total weight of each ballot is 21. Under the model the posterior expected utility difference between the two resulting packages is twice the weighted margin on A divided by seven and by the number of voters, or 8/35, in favor of the weighted tally.

The calculation is reproduced by `python3 examples/tally.py` from the repository root.
