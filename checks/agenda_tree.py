"""General block agendas. Exact zero test and finite sequence-form optimization.

Blocks are sets of binary coordinates written as strings. Examples
    python checks/agenda_tree.py X Y X --mesh 4
    python checks/agenda_tree.py AB BC AC --mesh 1
The number of possible tables and paths grows exponentially.
"""
import argparse
import csv
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import sqrt

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


class Agenda:
    def __init__(self, blocks):
        self.blocks = blocks
        letters = sorted(set("".join(blocks)))
        self.universe = frozenset(range(1 << len(letters)))
        self.masks = [sum(1 << letters.index(x) for x in set(b)) for b in blocks]
        self.menus = [{i:tuple(sorted(j for j in self.universe if (j^i)&~mask == 0))
                       for i in self.universe} for mask in self.masks]

    def exact(self):
        """Backwards induction on freely insertable new champions."""
        @lru_cache(None)
        def win(t, incumbent, seen, best):
            if t == len(self.blocks):
                return incumbent == best and seen == self.universe
            menu = self.menus[t][incumbent]
            new = frozenset(menu)-seen
            return all(any(win(t+1, action, seen|new, champion) for action in menu)
                       for champion in new | {best})
        return win(0, 0, frozenset({0}), 0)

    def solve(self, mesh):
        # Only tables with min=0 are needed because reports are differences.
        # The first variable is the root weight, equal to 1, the second regret.
        n = len(self.universe)
        variables = 2
        histories = {}
        equations = [[(0, 1.)]]
        inequalities = []
        for values in product(range(mesh+1), repeat=n):
            if min(values) != 0:
                continue
            row = [(1, -1.)]
            best = max(values)

            def descend(t, incumbent, incoming):
                nonlocal variables
                menu = self.menus[t][incumbent]
                if t == len(self.blocks)-1:
                    gap = best - max(values[i] for i in menu)
                    if gap:
                        row.append((incoming, gap/mesh))
                    return
                report = tuple(values[i]-values[incumbent] for i in menu)
                # Incoming uniquely identifies the preceding history and action.
                key = (incoming,report)
                if key not in histories:
                    outgoing = list(range(variables,variables+len(menu)))
                    histories[key] = outgoing
                    variables += len(menu)
                    equations.append([(incoming,-1.)]+[(v,1.) for v in outgoing])
                for j, action in enumerate(menu):
                    descend(t+1,action,histories[key][j])

            descend(0,0,0)
            inequalities.append(row)

        def matrix(rows):
            triplets = [(i,j,v) for i,row in enumerate(rows) for j,v in row]
            i,j,v = zip(*triplets)
            return coo_matrix((v,(i,j)),shape=(len(rows),variables)).tocsr()
        loss = matrix(inequalities)
        flows = matrix(equations)
        b = np.r_[1., np.zeros(len(equations)-1)]
        obj = np.zeros(variables)
        obj[1] = 1.
        result = linprog(obj, loss, np.zeros(len(inequalities)), flows, b, method="highs")
        assert result.success, result.message
        assert (loss @ result.x).max() < 1e-8
        assert np.max(np.abs(flows @ result.x - b)) < 1e-8
        assert abs(result.eqlin.marginals[0]-result.fun)<1e-8
        return len(inequalities), variables, result.fun


def run():
    examples = [
        ("X Y", 4, False, .5), ("X Y X", 1, False, 3-2*sqrt(2)),
        ("X Y X", 4, False, 3-2*sqrt(2)), ("X Y X", 8, False, 3-2*sqrt(2)),
        ("X Y X Y", 2, True, 0),
        ("X Y Z", 2, False, .75), ("XY YZ", 2, False, .5),
        ("XY YZ XY", 1, False, 3-2*sqrt(2)), ("XY YZ XY", 2, False, 3-2*sqrt(2)),
        ("XY YZ XZ", 1, False, .25), ("XY Z XY", 1, False, 1/(1+sqrt(4/3))**2),
        ("X Y Z XYZ", 1, True, 0), ("X Y X Z Y X", 1, False, None),
        ("X Y X Z X Y X", 1, False, None),
    ]
    rows = []
    for b,h,zero,reference in examples:
        ag = Agenda(b.split())
        exact = ag.exact()
        assert zero is None or exact == zero, b
        worlds, size, v = ag.solve(h)
        upper = 0 if exact else min(1,v+1/h)
        if reference is not None:
            assert v-1e-8 <= reference <= upper+1e-8, (b,v,reference)
        if exact:
            assert v < 1e-8
        rows.append([b, h, int(exact), worlds, size, v, upper, reference])
        print(*rows[-1])
    with (Path(__file__).resolve().parents[1]/'results/agenda-tree.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['blocks','mesh','zero','worlds','variables','grid_lp',
                    'upper_from_grid_or_zero','known_continuum'])
        w.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('blocks',nargs='*')
    parser.add_argument('--mesh',type=int,default=1)
    args = parser.parse_args()
    if not args.blocks:
        run()
    else:
        if args.mesh < 1:
            parser.error('mesh must be positive')
        instance = Agenda(args.blocks)
        print('Exact full-recall guarantee possible:',instance.exact())
        worlds, size, v = instance.solve(args.mesh)
        print('Worlds, variables, grid value:',worlds,size,v)
        print('Grid-based bracket, before numerical tolerances:',v,min(1,v+1/args.mesh))
