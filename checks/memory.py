"""Memory in a reversible three-ballot election. Exact arithmetic, no dependencies.

The direct solver enumerates every encoder using the public incumbent and
M private states. It optimizes each second decision from its observed row and
the message by summing actual final payoffs, never using a threshold assumption.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
import csv


def grid(count):
    return tuple(Q(2*j+1, 2*count) for j in range(count))


def with_memory(m):
    """Expected welfare in the continuous uniform model, M private states."""
    return Q(1,3)-Q(1, 24*(2*m+1)**2)


def exact_moments(m):
    # Integrate the squared error of each cell. The public incumbent 1
    # gives a separate fixed center zero.
    den = 2*m+1
    loss = Q(0)
    for j in range(m+1):
        a,b = Q(max(0,2*j-1),den), Q(2*j+1,den)
        center = Q(2*j,den)
        loss += ((b-center)**3 - (a-center)**3) / 24
    assert loss == Q(1,3)-with_memory(m)
    return loss


def direct(a_levels,t_levels,m):
    """Enumerate all maps a -> (incumbent, private state), exact best continuation."""
    n = len(a_levels)
    profiles = list(product(a_levels,t_levels,(-1,1)))
    # Accumulate by public choice, public score difference, hidden early type.
    # y=0 returns zero. y=1 reopens x and returns the best value in its column.
    worlds = {a:i for i,a in enumerate(a_levels)}
    histogram = {}
    for a,t,b in profiles:
        w = ((0,t),(-a,b-a))
        for x in (0,1):
            signal = w[x][1]-w[x][0]
            vals = histogram.setdefault((x, signal),[Q(0)]*n)
            vals[worlds[a]] += max(w[0][1],w[1][1])-max(w[0][0],w[1][0])
    # This table is also a check on aggregating all revealed reports per cell.
    @lru_cache(None)
    def payoff(x,subset):
        return sum(max(0,sum(vals[i] for i in range(n) if subset & (1<<i)))
                   for (arm, _),vals in histogram.items() if x==arm)

    full = sum(max(payoff(x,1<<i) for x in (0,1)) for i in range(n))
    best = 0
    for encoder in product(range(2*m), repeat=n):
        cells=[0]*(2*m)
        for i, label in enumerate(encoder):
            cells[label] |= 1<<i
        best = max(best, sum(payoff(j//m,subset) for j,subset in enumerate(cells)))
    return Q(best,len(profiles)),Q(full,len(profiles))


def cell_payoff(a_levels,t_levels,m):
    """Only interval cells, including codeword zero. Uses the actual discrete t."""
    n=len(a_levels)
    def continuation(a,t):
        return sum(max(t, b-a) for b in (-1,1))/2
    def value(start,stop,fixed=False):
        gain=Q(0)
        if start==stop:
            return gain
        c=0 if fixed else sum(a_levels[start:stop])/(stop-start)
        for t in t_levels:
            if t>=c-1:
                gain += sum(continuation(a,t) for a in a_levels[start:stop])
        return gain/(n*len(t_levels))
    base = [value(0,j,True) for j in range(n+1)]
    free = [[value(i,j) for j in range(n+1)] for i in range(n+1)]
    for _ in range(m):
        base = [max(base[i]+free[i][j] for i in range(j+1)) for j in range(n+1)]
    return base[-1], sum(free[i][i+1] for i in range(n))


def verify():
    cases = 0
    encoders = 0
    for n in range(2,7):
        for t_count in (4,7):
            for m in (1,2,3):
                if n==6 and m==3:
                    continue
                a,t = grid(n),tuple(2*x-1 for x in grid(t_count))
                first = direct(a,t,m)
                second = cell_payoff(a,t,m)
                assert first == second, (first,second,n,t_count,m)
                cases+=1
                encoders += (2*m)**n
    assert with_memory(1)==Q(71,216)
    # Unevenly spaced first gaps and mean-zero asymmetric
    # second signals obtained by repeating levels of the t grid.
    for a in [(Q(0),Q(1,5),Q(1,2),Q(1)), (Q(1,9),Q(1,7),Q(4,5),Q(5,6))]:
        for m in (1,2,3):
            t = (Q(-1),Q(-1,2),Q(1,2),Q(1,2),Q(1,2))
            assert direct(a,t,m) == cell_payoff(a,t,m)
            cases+=1
            encoders += (2*m)**len(a)
    print(f"Reversible votes: {encoders:,} deterministic encoders on {cases} models.")
    for m in (1,2,3,4,7,8,16,32,64,128):
        exact_moments(m)
    print("Uniform memory law: exact cell integrals for 10 memory budgets.")


def write_results():
    path = Path(__file__).resolve().parents[1]/'results'/'memory.csv'
    with path.open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['private_bits','memory_states','exact_welfare','exact_loss',
                         'fraction_of_memory_gain','welfare'])
        for bits in range(9):
            m = 2**bits
            loss = exact_moments(m)
            writer.writerow([bits,m,with_memory(m),loss,1-loss/exact_moments(1),
                             float(with_memory(m))])


if __name__ == '__main__':
    verify()
    write_results()
