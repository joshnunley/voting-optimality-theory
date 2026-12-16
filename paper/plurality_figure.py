"""Three candidates and one unobserved fifth of the population."""

import sys
from math import comb
from pathlib import Path

from calibration_figure import BLUE, CLAY, GREEN, INK, figure, label, line

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "checks"))
from plurality import cutoff


def win(n, lead):
    # A has a specified lead over two equally popular rivals.
    prob = (1 + 2 * lead) / 3
    return sum(
        comb(n, i)
        * prob**i
        * ((1 - prob) / 2) ** (n - i)
        * sum(
            comb(n - i, j) / (1 + (i == j) + (i == n - i - j))
            for j in range(max(0, n - 2 * i), min(n - i, i) + 1)
        )
        for i in range(n + 1)
    )


def draw():
    p = figure("plurality-size", 197)
    label(p, 0, 184, "When is the bound attainable?", INK, 10.6, True)
    label(p, 246, 184, "If one fifth is unobserved", INK, 10.6, True)
    label(p, 0, 167, "Smallest unobserved share", BLUE, 8.7)
    label(p, 246, 167, "Lower bound on worst loss", BLUE, 8.7)
    sizes = list(range(1, 31))
    for index in range(2):
        base = 30 + 237 * index
        x = lambda n, base=base: base + 6.4 * (n - 1)
        if index == 0:
            y = lambda share: 35 + 120 * (share - 0.175) / 0.325
            ticks = [0.2, 0.3, 0.4, 0.5]
        else:
            y = lambda share: 35 + 120 * (share - 0.115) / 0.105
            ticks = [0.14, 0.16, 0.18, 0.20, 0.22]
        for a in ticks:
            line(p, x(1), y(a), x(30), y(a))
            label(p, x(1) - 5, y(a) - 3, f"{a:.0%}", BLUE, 8, anchor="right")
        for k in [1, 5, 10, 15, 20, 25, 30]:
            label(p, x(k), 23, str(k), BLUE, 8, anchor="center")
        label(p, x(15.5), 5, "Ballots sampled", INK, 9, True, "center")
        floor = 0.2 if index == 0 else 2 / 15
        line(p, x(1), y(floor), x(30), y(floor), CLAY, 1.1)
        before = None
        if index == 1:
            label(p, x(2), y(floor) - 11, "Known shares", CLAY, 8.1)
        for n in sizes:
            d = float(cutoff(3, n))
            if index == 1:
                # Orbit lower bound. The small n curves are lower bounds only.
                value = max(
                    (0.2 + 0.8 * h / 600) * (1 - win(n, h / 600)) for h in range(601)
                )
            else:
                value = d / (1 + d)
            cur = (x(n), y(value))
            if before:
                line(p, *before, *cur, GREEN, 1.2)
            p.setFillColor(GREEN)
            p.circle(*cur, 1.65, fill=1, stroke=0)
            before = cur
        if index == 0:
            label(p, x(29), y(0.2) + 39, "29", GREEN, 9.5, True, "center")
            line(p, x(29), y(0.2) + 33, x(29), y(0.2) + 5, GREEN, 1)
    p.showPage()
    p.save()


if __name__ == "__main__":
    draw()
