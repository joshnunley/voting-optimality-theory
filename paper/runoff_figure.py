"""Observed hypothetical choices among participants with tied approvals."""

import csv

from calibration_figure import BLUE, CLAY, GREEN, INK, ROOT, figure, label, line


def main():
    p = figure("runoff-approval", 252)
    with (ROOT / "results" / "runoffs-pairs.csv").open() as file:
        rows = [r for r in csv.DictReader(file) if r["sample"] == "new_approval_main"]
    for idx, year in enumerate(["2017", "2022"]):
        box = 29 + 230 * idx
        data = [r for r in rows if r["year"] == year]
        label(
            p, box, 239, year + "    /    " + str(len(data)) + " pairs", INK, 11, True
        )
        label(p, box, 224, "Runoff share among tied ballots", BLUE, 9.2, True)
        for tick in range(0, 101, 25):
            x = box + 1.79 * tick
            y = 36 + 1.79 * tick
            line(p, x, 36, x, 215)
            label(p, x, 24, str(tick) + "%", BLUE, 8, anchor="center")
            line(p, box, y, box + 179, y)
            label(p, box - 4, y - 2.5, str(tick) + "%", BLUE, 8, anchor="right")
        line(p, box, 36 + 89.5, box + 179, 36 + 89.5, CLAY, 1.0)
        line(p, box, 36 + 179 / 8, box + 179, 36 + 179 * 7 / 8, GREEN, 1.1)
        p.saveState()
        p.setFillAlpha(0.69)
        for r in data:
            n, a, t, y = (int(r[k]) for k in ("n", "higher", "equal", "wins_equal"))
            x = box + 179 * a / (n - t)
            y = 36 + 179 * y / t
            p.setFillColor(INK)
            p.circle(x, y, 2.45, fill=1, stroke=0)
        p.restoreState()
        label(
            p,
            box + 89.5,
            5,
            "Share among voters approving just one",
            INK,
            8.9,
            True,
            "center",
        )
    p.showPage()
    p.save()


if __name__ == "__main__":
    main()
