"""Figures for the rank calibration paper, built from the checked aggregates."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
INK, GREEN, CLAY, BLUE, GRID, LIGHT = map(
    HexColor, ("#152F41", "#006757", "#AF4C23", "#435E78", "#CDDBE1", "#E3F2EE")
)


def figure(name, height):
    pdf = Canvas(
        str(ROOT / "tmp" / "pdfs" / (name + ".pdf")),
        pagesize=(460, height),
        invariant=1,
    )
    pdf.setTitle(name.replace("-", " ").capitalize())
    return pdf


def label(pdf, x, y, text, ink=INK, size=8.6, bold=False, anchor="left"):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(ink)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[anchor](x, y, text)


def line(pdf, x0, y0, x1, y1, ink=GRID, width=0.5):
    pdf.setLineWidth(width)
    pdf.setStrokeColor(ink)
    pdf.line(x0, y0, x1, y1)


def calibration():
    p = figure("calibration-curve", 203)
    with (ROOT / "results" / "calibration.csv").open() as f:
        data = list(csv.DictReader(f))

    def x(w):
        return 33 + 645 * (w - 0.5)

    def y(v):
        return 34 + 960 * (v - 0.36)

    def curve(c):
        return [(x(0.5), y(0.5))] + [
            (x(float(r["share"])), y(float(r["bound"])))
            for r in data
            if float(r["floor"]) == c
        ]

    label(p, 0, 190, "Sharp worst loss in mean utility", size=10.8, bold=True)
    path = p.beginPath()
    path.moveTo(x(0.5), y(0.5))
    for u, v in curve(0) + curve(1)[::-1]:
        path.lineTo(u, v)
    path.close()
    p.setFillColor(LIGHT)
    p.drawPath(path, stroke=0, fill=1)
    for i in range(6):
        w = 0.5 + 0.1 * i
        label(p, x(w), 20, f"{50 + 10 * i}%", anchor="center")
        line(p, x(w), 34, x(w), y(0.5))
    for i in range(36, 51, 2):
        label(p, 25, y(i / 100) - 3, f".{i}", anchor="right")
        line(p, x(0.5), y(i / 100), x(1), y(i / 100))
    label(
        p,
        x(0.75),
        2,
        "Share of voters in the largest group",
        bold=True,
        anchor="center",
    )
    for floor, color in [(0, CLAY), (0.5, BLUE), (1, GREEN)]:
        path = p.beginPath()
        pts = curve(floor)
        path.moveTo(*pts[0])
        for u, v in pts[1:]:
            path.lineTo(u, v)
        p.setLineWidth(1.8)
        p.setStrokeColor(color)
        p.drawPath(path)
        u, v = pts[-1]
        p.setFillColor(color)
        p.circle(u, v, 2.2, stroke=0, fill=1)
        label(p, u + 7, v - 3, f"Floor {floor:g}", ink=color, bold=True)
        label(p, 456, v - 3, f"{0.36 + (v - 34) / 960:.4f}", ink=color, anchor="right")
    p.showPage()
    p.save()


def apa():
    p = figure("rank-profiles", 218)
    with (ROOT / "results" / "rank-data.csv").open() as f:
        data = {
            (int(r["year"]), r["mode"]): float(r["optimal"])
            for r in csv.DictReader(f)
            if r["model"] == "1"
        }

    def x(v):
        return 37 + 2600 * v

    for i in range(9):
        label(
            p, x(0.02 * i), 2, f"{0.02 * i:.2f}".lstrip("0"), anchor="center", ink=BLUE
        )
        line(p, x(0.02 * i), 15, x(0.02 * i), 185)
    for x0, color, text in [
        (0, GREEN, "Omitted names tied at the bottom"),
        (211, CLAY, "All completions of the reported order"),
    ]:
        p.setFillColor(color)
        p.circle(x0 + 4, 205, 3.1, stroke=0, fill=1)
        label(p, x0 + 12, 202, text, color, bold=True)
    for year in range(1998, 2010):
        y = 178 - (year - 1998) * 14
        label(p, 1, y - 3, str(year))
        a, b = data[year, "tied"], data[year, "unknown"]
        line(p, x(a), y, x(b), y, GRID, 2)
        for j, color in [(a, GREEN), (b, CLAY)]:
            p.setFillColor(color)
            p.circle(x(j), y, 2.75, stroke=0, fill=1)
    p.showPage()
    p.save()


if __name__ == "__main__":
    calibration()
    apa()
