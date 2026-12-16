"""Compare the paper's six-question example with separate majority votes."""
import argparse
import csv
from pathlib import Path


def tally(records):
    issue_names = next(records, [])
    if len(set(issue_names)) != 6 or len(issue_names) != 6 or not all(issue_names):
        raise ValueError("Provide six distinct issue names")
    counts = [[0,0,0,0] for _ in issue_names]  # yes, no, weighted yes, weighted no
    voters = 0
    for line, row in enumerate(records, 2):
        if len(row) != 6 or not all(v in ('yes','no','yes*','no*') for v in row):
            raise ValueError(f"Line {line} needs six yes/no entries, with * for priority")
        if sum(v.endswith('*') for v in row) != 3:
            raise ValueError(f"Line {line} must give priority to exactly three issues")
        for col,v in enumerate(row):
            side = int(v.startswith('no'))
            counts[col][side] += 1
            counts[col][side+2] += 5 if v.endswith('*') else 2
        voters += 1
    if not voters:
        raise ValueError("Include at least one ballot")
    assert sum(y+n for _,_,y,n in counts) == 21*voters
    return dict(zip(issue_names, counts))


def result(yes, no):
    winner = 'tie' if yes == no else 'yes' if yes > no else 'no'
    return f"{yes} to {no} ({winner})"


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', nargs='?', type=Path, default=Path(__file__).with_name('ballots.csv'))
    args = parser.parse_args()
    with args.file.open(newline='',encoding='utf-8-sig') as f:
        votes = tally(csv.reader(f))
    print(f"{'Issue':24}{'Majority':21}Three priorities")
    for name,(y,n,yp,np) in votes.items():
        print(f"{name:24}{result(y,n):21}{result(yp,np)}")
