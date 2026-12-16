"""A numerical implementation of Algorithm 1 in Four ranks suffice for
optimal additive distortion. Run this file for two examples. Only the
numerical solver needs SciPy. The coefficient builder uses exact integers.
"""


def coefficients(names, ballots):
    """Return n, objective, row constants and sparse rows in units of 1/(60n).

    For lottery p the worst loss times 60n is
        12n + objective.p + max_a (constant[a] + rows[a].p).
    Candidate labels and ballot entries must be hashable.
    """
    index = {name: i for i, name in enumerate(names)}
    m = len(names)
    if m < 2 or len(index) != m:
        raise ValueError("Supply at least two distinct candidate names.")
    objective = [0] * m
    constant = [0] * m
    rows = [{} for _ in names]
    n = 0
    for n, ballot in enumerate(ballots, 1):
        ballot = tuple(ballot)
        if (
            len(ballot) != min(m, 4)
            or len(set(ballot)) != len(ballot)
            or any(name not in index for name in ballot)
        ):
            raise ValueError(
                f"Ballot {n} needs {min(m, 4)} distinct candidates from the list."
            )
        ids = [index[name] for name in ballot]
        for r, a in enumerate(ids, 1):
            # Subtract the common unlisted term, then restore this row.
            objective[a] -= 12
            unit = 60 // r
            constant[a] += unit - 12
            row = rows[a]
            for j, b in enumerate(ids, 1):
                delta = 12 - (unit if j <= r else 0) + (12 if b == a else 0)
                row[b] = row.get(b, 0) + delta
    if not n:
        raise ValueError("Supply at least one ballot.")
    for a, row in enumerate(rows):
        row[a] = row.get(a, 0) - 12 * n
    return n, objective, constant, rows


def four_ranks(candidates, ballots):
    """Return a probability dictionary and worst compatible loss, numerically.

    Give all candidate names and one ordered top four per voter (all names
    when fewer than four run). A tied optimum may have several solutions.
    """
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    names = tuple(candidates)
    m = len(names)
    n, objective, constant, rows = coefficients(names, ballots)
    # The last variable is the unrestricted epigraph variable 60n*z.
    entries = [(i, j, v) for i, row in enumerate(rows) for j, v in row.items() if v]
    entries.extend((i, m, -1) for i in range(m))
    ii, jj, data = zip(*entries)
    matrix = coo_matrix((data, (ii, jj)), shape=(m, m + 1)).tocsr()
    solution = linprog(
        objective + [1],
        A_ub=matrix,
        b_ub=[-x for x in constant],
        A_eq=[[1] * m + [0]],
        b_eq=[1],
        bounds=[(0, 1)] * m + [(None, None)],
        method="highs",
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    p = solution.x[:-1].clip(0, 1)
    p /= p.sum()
    # Reevaluate loss for the returned lottery after numerical cleanup.
    gap = max(constant + matrix @ [*p, 0])
    loss = (12 * n + objective @ p + gap) / (60 * n)
    return dict(zip(names, map(float, p))), float(loss)


if __name__ == "__main__":
    for candidates, ballots in [
        ("ABC", ["ACB"] * 4 + ["BCA"] * 4 + ["CAB", "CBA"]),
        ("ABCDEF", ["ABEF", "BCEF", "CDEF", "DAEF"]),
    ]:
        probabilities, loss = four_ranks(candidates, ballots)
        print(" ".join(f"{key}={p:.6f}" for key, p in probabilities.items()))
        print(f"Worst compatible loss = {loss:.9f}")
