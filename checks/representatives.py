"""Run the fresh-election experiment and check its independent predictions.

The only build dependency is a C++17 compiler. The executable stays in a
temporary directory. Each point uses its own fitting and evaluation samples.
"""

import argparse
import csv
import io
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = [(k, a) for k in (1, 5, 10, 20) for a in range(5)]
HEADER = ["K", "alpha", "quantity", "trials", "estimate", "se"]


def check(rows):
    stats = {row[2]: tuple(map(float, row[4:])) for row in rows}
    residual, se = stats["self_match_minus_formula"]
    assert abs(residual) <= 6 * se + 1e-10
    k, a = map(float, rows[0][:2])
    if a == 0:
        direct = stats["direct"][0]
        for metric in ["delegate_random", "self_match", "self_random", "self_policy"]:
            assert abs(stats[metric][0] - direct) < 1e-9
        assert not any(s.startswith("weight_") and s != "weight_0" for s in stats)
    if k == 1:
        assert abs(stats["formula_match_minus_score"][0]) < 1e-10
    weights = [int(s[7:]) for s in stats if s.startswith("weight_")]
    assert all(0 <= order <= k for order in weights)
    assert stats["self_policy"][0] <= stats["direct"][0] + 1e-10
    assert stats["delegate_policy"][0] <= stats["direct"][0] + 1e-10
    print(
        int(k),
        a,
        *(
            round(stats[s][0], 6)
            for s in [
                "direct",
                "formula_match_gain",
                "formula_match_minus_score",
                "delegate_plurality_minus_score",
                "random_ties_delegate_plurality_minus_score",
            ]
        ),
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fit", type=int, default=150000)
    parser.add_argument("--trials", type=int, default=200000)
    parser.add_argument(
        "--output", type=Path, default=ROOT / "results" / "representatives.csv"
    )
    args = parser.parse_args()
    data = []
    with tempfile.TemporaryDirectory() as directory:
        executable = Path(directory) / "rep"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-pedantic",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(executable),
            ],
            check=True,
        )
        print(
            "K alpha direct match_gain match-Score delegate_Plurality-Score random_ties"
        )
        for k, a in SETTINGS:
            output = subprocess.check_output(
                [str(executable), str(k), str(a), str(args.fit), str(args.trials)],
                text=True,
            )
            rows = list(csv.reader(io.StringIO(output)))
            check(rows)
            data.extend(rows)
    with args.output.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(data)


if __name__ == "__main__":
    main()
