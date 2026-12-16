"""Visualize disjoint-sample predictions and two full-survey examples."""

import csv
from itertools import pairwise

from calibration_figure import BLUE, CLAY, GREEN, GRID, INK, ROOT, figure, label, line


def read(name):
    with (ROOT / "results" / f"ties-{name}.csv").open() as f:
        return [
            r
            for r in csv.DictReader(f)
            if r["item"] == "party"
            and r["mode"] == "main"
            and r["block"] == "validation"
        ]


def split():
    p = figure("ties-positive", 232)
    data = read("example")

    def x(a):
        return 35 + (a - 0.5) * 132

    def y(a):
        return 36 + (a - 0.5) * 132

    label(p, 3, 222, "Observed relative size of a positive gap", INK, 9.3, True)
    for tick in (0.5, 0.75, 1, 1.25, 1.5, 1.75):
        for horizontal in (True, False):
            if horizontal:
                line(p, x(0.5), y(tick), x(1.85), y(tick))
                label(
                    p, x(0.5) - 5, y(tick) - 2.7, f"{tick:g}", BLUE, 8, anchor="right"
                )
            else:
                line(p, x(tick), y(0.5), x(tick), y(1.85))
                label(p, x(tick), 23, f"{tick:g}", BLUE, 8, anchor="center")
    line(p, x(0.5), y(0.5), x(1.85), y(1.85), BLUE, 0.9)
    for j in (False, True):
        p.setFillColor(CLAY if j else GREEN)
        p.saveState()
        p.setFillAlpha(0.68)
        for r in data:
            if (r["k"] == "1") == j:
                p.circle(
                    x(float(r["forecast"])),
                    y(float(r["observed"])),
                    2.3 if j else 1.85,
                    stroke=0,
                    fill=1,
                )
        p.restoreState()
    label(
        p, 125, 5, "Predicted from ties in other respondents", INK, 8.8, True, "center"
    )
    label(p, 248, 199, "50 held-out party surveys", INK, 11.1, True)
    for i, (col, txt) in enumerate(
        ((CLAY, "First to second"), (GREEN, "All later steps"))
    ):
        p.setFillColor(col)
        p.circle(252, 177 - i * 16, 2.7, fill=1, stroke=0)
        label(p, 262, 174 - i * 16, txt, col, 9.3, True)
    line(p, 248, 145, 450, 145)
    label(p, 248, 127, "Reduction in squared error", INK, 9.6, True)
    subset = read("summary")
    for i, (method, txt) in enumerate(
        [
            ("template", "Earlier surveys"),
            ("log", "Log of tie frequency, negated"),
            ("cube", "Inverse cube root rule"),
        ]
    ):
        r = next(
            r for r in subset if r["metric"] == "positive" and r["method"] == method
        )
        pct = float(r["estimate"])
        yy = 109 - i * 34
        label(p, 248, yy, txt, INK, 8.8)
        label(p, 448, yy, f"{100 * pct:.1f}%", INK, 9, True, "right")
        line(p, 248, yy - 9, 448, yy - 9, GRID, 4)
        line(p, 248, yy - 9, 248 + 200 * pct, yy - 9, GREEN if i == 2 else BLUE, 4)
    p.showPage()
    p.save()


def profiles():
    p = figure("ties-profiles", 173)
    data = read("gaps")
    for i, (name, title) in enumerate(
        [("PER_2021", "Peru 2021"), ("DEU_2021", "Germany 2021")]
    ):
        values = [r for r in data if r["study"] == name]
        start = 26 + 230 * i
        label(p, start, 162, title, INK, 10.2, True)

        count = len(values)

        def x(j, start=start, n=count):
            return start + j * 179 / (n - 1)

        def y(t):
            return 36 + (t - 0.5) * 94

        for t in (0.5, 1, 1.5):
            line(p, start, y(t), start + 179, y(t), GRID if t != 1 else BLUE)
            label(p, start - 5, y(t) - 3, f"{t:g}", BLUE, 8, anchor="right")
        for j in range(len(values)):
            label(p, x(j), 24, str(j + 1), BLUE, 8.5, anchor="center")
        for key, col in (("pred_positive", CLAY), ("positive_shape", GREEN)):
            pts = [(x(j), y(float(r[key]))) for j, r in enumerate(values)]
            for a, b in pairwise(pts):
                line(p, *a, *b, col, 1.5)
            p.setFillColor(col)
            for a, b in pts:
                p.circle(a, b, 2.4, stroke=0, fill=1)
    label(p, 25, 5, "Rank before the break", INK, 8.7, True)
    for left, txt, col in [(237, "Prediction", CLAY), (345, "Observed", GREEN)]:
        line(p, left, 8, left + 13, 8, col, 2)
        label(p, left + 18, 5, txt, col, 8.8, True)
    p.showPage()
    p.save()


if __name__ == "__main__":
    split()
    profiles()
