"""Compare the reflection, component and graph tests for interaction supports."""

import csv
from collections import Counter
from itertools import combinations
from pathlib import Path


def bits(q):
    while q:
        z = q & -q
        yield z
        q -= z


def rank(rows):
    pivots = {}
    for u in rows:
        while u:
            bit = u & -u
            if bit not in pivots:
                pivots[bit] = u
                break
            u ^= pivots[bit]
    return len(pivots)


def all_flips(dim, features):
    return [
        sum(1 << i for i, x in enumerate(features) if (x & mask).bit_count() % 2)
        for mask in range(1 << dim)
    ]


def minimal(words):
    result = []
    for mask in sorted(set(words) - {0}, key=int.bit_count):
        if not any(row & mask == row for row in result):
            result.append(mask)
    return result


def components(supports):
    groups = []
    for mask in supports:
        outside = []
        for part in groups:
            if mask & part:
                mask |= part
            else:
                outside.append(part)
        groups = outside + [mask]
    return groups


def reflected(supports, words):
    for mask in supports:
        size = mask.bit_count()
        for w in words:
            inner = (mask & w).bit_count()
            if inner and inner != size and 2 * inner != size:
                return False
    return True


def classified(supports, columns):
    # A component of corank one is a circuit. The last test detects
    # all vectors of an affine hyperplane missing the origin.
    for part in components(supports):
        rows = [columns[b.bit_length() - 1] for b in bits(part)]
        d = rank(rows)
        count = len(rows)
        if count in (1, d + 1, (1 << d) - 1):
            continue
        if count == 1 << (d - 1) and rank([r ^ rows[0] for r in rows]) == d - 1:
            continue
        return False
    return True


def is_cactus(edges, vertices):
    """For each edge, count simple paths between its ends avoiding that edge."""
    adj = [set() for _ in range(vertices)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    for a, b in edges:
        paths = 0
        stack = [(a, {a})]
        while stack:
            v, used = stack.pop()
            if v == b:
                paths += 1
                if paths > 1:
                    return False
                continue
            for z in adj[v] - used:
                if v != a or z != b:
                    stack.append((z, used | {z}))
    return True


def examine(dim, graph):
    pairs = list(combinations(range(dim), 2))
    universe = (
        [(1 << a) | (1 << b) for a, b in pairs] if graph else list(range(1, 1 << dim))
    )
    tests = Counter()
    ambient = all_flips(dim, universe)
    for part in range(1, 1 << len(universe)):
        words = [w & part for w in ambient]
        support = minimal(words)
        direct = reflected(support, words)
        same_size = all(
            (not a & b) or (a.bit_count() == b.bit_count())
            for a, b in combinations(support, 2)
        )
        assert direct == same_size == classified(support, universe)
        if graph:
            active = [edge for i, edge in enumerate(pairs) if part >> i & 1]
            assert is_cactus(active, dim) == direct
        tests[direct] += 1
    return tests


def main():
    out = Path(__file__).resolve().parents[1] / "results" / "feasible.csv"
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["model", "issues", "nonempty_supports", "pass", "fail"])
        for graph in (False, True):
            for dim in range(2, 7) if graph else range(1, 5):
                counts = examine(dim, graph)
                row = [
                    "graph" if graph else "Walsh",
                    dim,
                    sum(counts.values()),
                    counts[True],
                    counts[False],
                ]
                print(*row)
                writer.writerow(row)


if __name__ == "__main__":
    main()
