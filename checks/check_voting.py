"""Checks for the three-policy example in tensor-voting.md.

Run with Python 3 and NumPy. Optionally pass --uroc /path/to/src/UROC
to check the same example with the original NKLandscape and VoteModel.
"""

import argparse
import itertools as it
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np


X = np.array(list(it.product((-1, 1), repeat=3)), dtype=np.int64)
H = np.array([-1, 2, 2])
# W = LINEAR + J * PAIRS. Index a row by the fixed bit j and its sign z.
LINEAR = X @ H
PAIRS = (X * np.roll(X, 1, axis=1)).sum(axis=1)
ROWS = 2 * np.arange(3) + (X + 1) // 2
FACES = np.array([np.where(X[:, j] == z)[0] for j in range(3) for z in (-1, 1)])
BORDA = FACES[:, -1]
TRAITS = np.vstack([np.zeros(3, dtype=int), np.eye(3, dtype=int)])
OFFSETS = np.array([
    [-2, 3, -1], [-2, -1, 3], [2, 3, -1], [3, 2, -1],
    [2, 1, 3], [1, -14, 2], [-4, 6, -5],
])


def check_walsh():
    # Unnormalized contrasts of four values indexed by (--,-+,+-,++).
    basis = np.array([[x, y, x*y] for x, y in it.product((-1, 1), repeat=2)])
    for row in it.permutations([-9, -4, 1, 11]):
        raw = np.array(row) @ basis
        ranks = np.argsort(np.argsort(row))
        strong, middle, weak = np.argsort(-np.abs(raw))
        expected = np.zeros(3, dtype=int)
        expected[strong] = 4 * np.sign(raw[strong])
        expected[middle] = 2 * np.sign(raw[middle])
        assert np.array_equal(ranks @ basis, expected)
        for p in (0.35, 1, 2):
            a, b = (2/3)**p, (1/3)**p
            signs = np.sign(raw[strong]) * np.sign(raw[middle])
            assert np.isclose(((ranks / 3)**p @ basis)[weak], signs * (1 - a - b))
    print("Verified the two-bit ballot formulas for all 24 strict rankings.")


def optimum(t, j):
    """Exact expected terminal welfare in unscaled units."""
    n = 3**t
    if j <= F(1, 2):
        return 5 * (1 - F(1, n)) - j * (1 - F(2, n))
    if j <= F(t, 2 * (t - 1)):
        loss = (2*t - 1) * (4*j - 2) + 2 * (4*j + 2)
    elif j <= F(n - 1, 2):
        loss = 12*j + 6
    else:
        return 3*j
    return 3 + 3*j - loss / (2*n)


def check_envelopes():
    # Simultaneously propagate all 4^6 deterministic policies. Keep the
    # intercept and slope separate, with no rounding or sampling.
    maps = np.array(list(it.product(*FACES)))
    targets = maps[:, ROWS]  # policy x initial state x first frozen index
    batch = np.arange(len(maps))[:, None, None]
    values = np.broadcast_to(np.stack([LINEAR, PAIRS], axis=1), (len(maps), 8, 2))
    for t in range(1, 8):
        values = values[batch, targets].sum(axis=2)
        if t == 1:
            continue
        a, b = values.sum(axis=1).T
        n = 3**t
        lower, upper = F(t, 2 * (t-1)), F(n-1, 2)
        # Every policy's value is affine. Endpoints plus the limiting slope
        # bound every line on the whole half-line, including between knots.
        assert b.max() == 3 * 8 * n
        for j in (F(0), F(1, 2), lower, upper):
            best = int((a * j.denominator + b * j.numerator).max())
            assert F(best, 8*n*j.denominator) == optimum(t, j)
        for j in (F(1, 4), (F(1, 2)+lower)/2, (lower+upper)/2, upper+1):
            w = j.denominator * LINEAR + j.numerator * PAIRS
            score = FACES[np.arange(6), np.argmax(w[FACES], axis=1)]
            wanted = BORDA if lower < j < upper else score
            vals = a * j.denominator + b * j.numerator
            assert np.array_equal(maps[vals == vals.max()], wanted[None, :])
        print(f"T={t}   all 4096 maps verified   lower={lower}   upper={upper}")


def check_hybrid():
    # Compare to a clairvoyant optimum over the bits ever touched.
    for j in (F(3, 4), F(3, 2), F(3), F(5)):
        w = j.denominator * LINEAR + j.numerator * PAIRS
        score = FACES[np.arange(6), np.argmax(w[FACES], axis=1)]
        for t in range(1, 6):
            total = 0
            for agenda in it.product(range(3), repeat=t):
                s = np.arange(8)
                for k in agenda[:-1]:
                    s = BORDA[ROWS[s, k]]
                s = score[ROWS[s, agenda[-1]]]
                if len(set(agenda)) > 1:
                    bound = np.full(8, w.max())
                else:
                    bound = w[FACES[ROWS[:, agenda[0]]]].max(axis=1)
                assert np.array_equal(w[s], bound)
                total += int(w[s].sum())
            if t == 2 and j == 3:
                assert F(total, 8*3**t*j.denominator) == 11
    print("Verified the hybrid against the reachable maximum for every start and")
    print("agenda through T=5 at J=3/4, 3/2, 3 and 5.")


def check_contraction():
    """Compare the full eight-state kernel with the marginal recurrence."""
    # Each negative row randomly chooses one of two actions (possibly equal).
    # There are 10 unordered pairs with replacement per row. Positive rows
    # always write +++. Work in integer counts with denominator 6 per step.
    options = [list(it.combinations_with_replacement(face, 2)) for face in FACES[::2]]
    choices = np.array(list(it.product(*options)))
    q = np.zeros((len(choices), 6, 8), dtype=np.int64)
    q[:, 1::2, -1] = 2
    q[:, ::2, :] = np.eye(8, dtype=np.int64)[choices].sum(axis=2)
    full = q[:, ROWS, :].sum(axis=2)
    small = q[:, ::2, :] @ ((1 - X) // 2)
    # Track the intercept and slope of the loss separately, for every J.
    loss = 3 - np.stack([LINEAR, PAIRS], axis=1)
    final = q[:, ::2, :] @ loss
    values = np.broadcast_to(loss, (len(q), 8, 2))
    marginal = np.ones((len(q), 1, 3), dtype=np.int64)
    for t in range(1, 8):
        values = full @ values
        total = values.sum(axis=1)
        assert np.array_equal(total, 4 * (marginal @ final)[:, 0, :])
        marginal = marginal @ small
        if t >= 2:
            for j in (F(1, 2), F(t, 2*(t-1)), F(3**t-1, 2)):
                gap = total @ np.array([j.denominator, j.numerator])
                actual = 3 + 3*j - F(int(gap.min()), 8 * 6**t * j.denominator)
                assert actual == optimum(t, j)
    print("Verified the contraction on 1000 mixed or pure maps through T=7.")


def check_uroc(directory):
    sys.path.insert(0, str(directory.resolve()))
    from NKLandscape import NKLandscape
    from VoteModel import VoteModel

    # K=1. The first three rows form a policy triangle. Each trait row
    # reads its own trait first and its matching policy second.
    dep = np.eye(6, dtype=int)
    for k in range(3):
        dep[k, (k+1) % 3] = 1
        dep[k+3, k] = 1
    positive = np.array([16, 17, 18])
    negative = 4 * H - 3 * positive
    for j in (F(1, 4), F(3, 4), F(3, 2), F(3), F(5)):
        tables = np.zeros((6, 4))
        tables[:3] = float(j) * np.array([1, -1, -1, 1])
        tables[3:] = np.stack([-positive, positive, -negative, negative], axis=1)
        nk = NKLandscape(N=6, K=1, dependency_matrix=dep, fitness_mapping=tables / 64)
        welfare = LINEAR + float(j) * PAIRS
        totals = [0, 0, 0]
        methods = [('total_score',)*2, ('borda',)*2, ('borda', 'total_score')]
        for start, first, second in it.product(range(8), range(3), range(3)):
            initial = np.column_stack([np.tile((X[start]+1)//2, (4, 1)), TRAITS])
            for m, sequence in enumerate(methods):
                model = VoteModel(nk, initial, possible_vote_indices=np.arange(3))
                state = start
                for frozen, rule in zip((first, second), sequence):
                    pair = np.delete(np.arange(3), frozen)
                    # Supply the agenda explicitly. All other logic is from UROC.
                    model._generate_vote_indices = lambda pair=pair: pair.copy()
                    model.vote_type = rule
                    face = FACES[ROWS[state, frozen]]
                    state = face[-1] if rule == 'borda' else face[welfare[face].argmax()]
                    model.step()
                    assert np.all(model.solutions[:, :3] == (X[state]+1)//2)
                    assert model.get_mean() * 64 == welfare[state]
                totals[m] += int(model.get_mean() * 64 * j.denominator)
        v = [F(v, 72*j.denominator) for v in totals]
        assert max(v[:2]) == optimum(2, j)
        print(f"UROC T=2 J={j}   Score={v[0]}   Borda={v[1]}   hybrid={v[2]}")
    check_seven(NKLandscape, VoteModel)


def check_seven(landscape_type, model_type):
    """Use 21 trait rows to encode the second electorate, with K=1."""
    assert np.all(OFFSETS.sum(axis=0) == 0)
    fields = H + 16 * OFFSETS
    traits = np.repeat(np.eye(7, dtype=int), 3, axis=1)
    dep = np.eye(24, dtype=int)
    tables = np.zeros((24, 4))
    for k in range(3):
        dep[k, (k+1) % 3] = 1
    for i, k in it.product(range(7), range(3)):
        row = 3 + 3*i + k
        dep[row, k] = 1
        tables[row] = [0, 0, -fields[i, k], fields[i, k]]

    for j in (F(1, 4), F(3, 4), F(3, 2), F(3), F(5)):
        tables[:3] = float(j) * np.array([1, -1, -1, 1])
        nk = landscape_type(N=24, K=1, dependency_matrix=dep, fitness_mapping=tables / 256)
        methods = model_type.VOTE_TYPES
        counts = {m: np.zeros((8, 8), dtype=np.int64) for m in methods}
        for i in range(8):
            initial = np.column_stack([np.tile((X[i]+1)//2, (7, 1)), traits])
            model = model_type(nk, initial, possible_vote_indices=np.arange(3))
            current = model.get_fitnesses()
            for pair in it.permutations(range(3), 2):
                pair = np.array(pair)
                outcomes = np.tile(X[i], (4, 1))
                outcomes[:, pair] = X[:4, 1:]
                ids = ((outcomes+1)//2) @ np.array([4, 2, 1])
                u = model._calculate_proposal_fitnesses(pair)
                assert np.array_equal(256*u, fields @ X[ids].T + float(j) * PAIRS[ids])
                for m in methods:
                    model.vote_type = m
                    # Average over all seven dictator draws with integer counts.
                    if m == 'random_dictator':
                        for winner in u.argmax(axis=1):
                            counts[m][i, ids[winner]] += 1
                    else:
                        winner = model._vote(u, current)
                        counts[m][i, ids[winner]] += 7
        result = {}
        w = j.denominator * LINEAR + j.numerator * PAIRS
        for m, c in counts.items():
            assert np.all(c.sum(axis=1) == 42)
            result[m] = F(int((c @ c @ w).sum()), 8 * 42**2 * j.denominator)
        best = 'borda' if 1 < j < 4 else 'total_score'
        assert result[best] == optimum(2, j)
        assert all(result[m] < result[best] for m in methods if m != best)
        print(f"Seven voters, T=2 J={j}, unique best of nine: {best}")
        if j == 3:
            for m in sorted(methods, key=result.get, reverse=True):
                print(f"    {m:18s} {result[m]}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uroc', type=Path)
    args = parser.parse_args()
    check_walsh()
    check_envelopes()
    check_contraction()
    check_hybrid()
    if args.uroc:
        check_uroc(args.uroc)
