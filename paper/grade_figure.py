"""Charts from public aggregate group errors and fitted grade totals."""

import csv
import itertools
from math import log2

from calibration_figure import (
    BLUE,
    CLAY,
    GREEN,
    GRID,
    INK,
    LIGHT,
    ROOT,
    figure,
    label,
    line,
)
from reportlab.lib.colors import HexColor


def rows(name):
    with (ROOT / "results" / f"grades-{name}.csv").open(encoding="utf8") as f:
        yield from (r for r in csv.DictReader(f) if r["mode"] == "main")


def change():
    table = {
        (r["year"], r["levels"], r["size"], r["label"]): float(r["rms"])
        for r in rows("groups")
    }
    p = figure("grade-size", 218)
    colors = [GREEN, HexColor("#4A88A4"), CLAY, HexColor("#745796")]
    keys = sorted({k[:2] for k in table})
    for i, ((year, k), col) in enumerate(zip(keys, colors)):
        left = 7 + 114 * i
        line(p, left, 209, left + 14, 209, col, 2.3)
        label(p, left + 18, 206, f"{year}   {k} grades", col, 8.8, True)
    for j, (left, width, sizes, ticks, title) in enumerate(
        [
            (29, 143, [1, 2, 3, 4, 5, 6], [-2, 0, 2, 4, 6, 8], "Small groups"),
            (
                226,
                226,
                [1, 2, 3, 4, 5, 6, 8, 10, 16, 32, 64, 128, 256, 512],
                [-10, 0, 10, 20, 30, 40, 50],
                "Larger groups   /   logarithmic scale",
            ),
        ]
    ):
        label(p, left, 184, title, INK, 9.5, True)

        def x(n, j=j, left=left, width=width):
            return left + width * ((n - 1) / 5 if j == 0 else log2(n) / 9)

        def y(v, ticks=ticks):
            return 38 + (v - ticks[0]) / (ticks[-1] - ticks[0]) * 128

        p.setFillColor(LIGHT)
        p.rect(left, y(0), width, y(ticks[-1]) - y(0), fill=1, stroke=0)
        for t in ticks:
            line(
                p,
                left,
                y(t),
                left + width,
                y(t),
                BLUE if not t else GRID,
                0.8 if not t else 0.5,
            )
            label(p, left - 5, y(t) - 3, f"{t}%", BLUE, 8, False, "right")
        for n in (
            [1, 2, 3, 4, 5, 6] if j == 0 else [1, 2, 4, 8, 16, 32, 64, 128, 256, 512]
        ):
            label(p, x(n), 23, str(n), BLUE, 8.1, False, "center")
        for (year, k), col in zip(keys, colors):
            pts = []
            for n in sizes:
                ratio = (
                    table[year, k, str(n), "negative"] / table[year, k, str(n), "zero"]
                )
                pts.append((x(n), y(100 * (1 - ratio))))
            for a, b in itertools.pairwise(pts):
                line(p, *a, *b, col, 1.45)
            p.setFillColor(col)
            for a, b in pts:
                p.circle(a, b, 1.95 if j == 0 else 1.45, fill=1, stroke=0)
        label(p, left + width / 2, 5, "Group size", INK, 8.5, True, "center")
    p.showPage()
    p.save()


def limits():
    p = figure("grade-errors", 178)
    label(p, 5, 163, "Largest error in a pairwise mean difference", INK, 10, True)
    label(p, 455, 163, "Slider points", BLUE, 8.6, False, "right")
    joint = {
        (r["year"], r["levels"], r["label"]): float(r["value"]) for r in rows("joint")
    }

    def x(v):
        return 111 + 35.4 * v

    for v in range(10):
        line(p, x(v), 31, x(v), 137)
        label(p, x(v), 142, str(v), BLUE, 8.3, False, "center")
    for i, r in enumerate(z for z in rows("summary") if z["label"] == "negative"):
        y = 119 - i * 25
        label(
            p, 5, y - 3, r["year"] + "   /   " + r["levels"] + " grades", INK, 9, True
        )
        a = float(r["fixed"])
        b = joint[r["year"], r["levels"], "zero"]
        line(p, x(a), y, x(b), y, GRID, 3.6)
        for v, col, sign in [(a, GREEN, -1), (b, CLAY, 1)]:
            p.setFillColor(col)
            p.circle(x(v), y, 3.7, stroke=0, fill=1)
            label(
                p,
                x(v) + sign * 7,
                y - 3,
                f"{v:.2f}",
                col,
                9,
                True,
                "right" if sign < 0 else "left",
            )
    for left, col, txt in [
        (5, GREEN, "Scale from –1, double first step"),
        (209, CLAY, "Scale from 0, best joint comparison"),
    ]:
        p.setFillColor(col)
        p.circle(left + 4, 10, 3.1, stroke=0, fill=1)
        label(p, left + 13, 7, txt, col, 8.8, True)
    p.showPage()
    p.save()


if __name__ == "__main__":
    change()
    limits()
