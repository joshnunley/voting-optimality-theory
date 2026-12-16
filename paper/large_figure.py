"""Draw the limiting Borda comparison from results/slates.csv."""

import csv
from itertools import pairwise
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root / "results" / "slates.csv").open() as f:
    data = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
pdf = Canvas(
    str(root / "tmp" / "pdfs" / "large-curves.pdf"), pagesize=(460, 187), invariant=1
)
pdf.setTitle("Borda with a zero perception floor")
ink, teal, rust, light, muted = map(
    HexColor, ("#162F42", "#006757", "#AE4D1C", "#D3DEE2", "#536A79")
)


def label(x, y, s, color=ink, bold=False, size=8.2, align="left"):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(color)
    {
        "left": pdf.drawString,
        "center": pdf.drawCentredString,
        "right": pdf.drawRightString,
    }[align](x, y, s)


for x, w, top, heading, curves in [
    (24, 224, 3.0, "Worst expected loss", [("leader_only", rust), ("best", teal)]),
    (296, 154, 1.1, "Probability of using Borda", [("leader_weight", teal)]),
]:
    label(x, 173, heading, bold=True, size=10.5)
    for j in range(5):
        y = 39 + 119 * j / 4
        pdf.setStrokeColor(light)
        pdf.setLineWidth(0.55)
        pdf.line(x, y, x + w, y)
        label(x - 5, y - 2.5, f"{j / 4:g}", muted, align="right", size=7.7)
    for j in range(0, int(top * 10) + 1, 5 if top > 2 else 2):
        label(x + w * j / (10 * top), 27, f"{j / 10:g}", muted, align="center")
    pdf.setDash(2, 2)
    pdf.setStrokeColor(muted)
    pdf.line(x + w / top, 38, x + w / top, 159)
    pdf.setDash()
    for key, color in curves:
        pdf.setStrokeColor(color)
        pdf.setLineWidth(1.75)
        points = [
            (x + w * r["log2_M_over_n"] / top, 39 + 119 * r[key])
            for r in data
            if r["log2_M_over_n"] <= top
        ]
        for a, b in pairwise(points):
            pdf.line(*a, *b)
label(171, 143, "Borda alone", rust, True)
label(159, 85, "Optimal mixture", teal, True)
label(236, 5, "Base-two logarithm of menu size per voter", muted, True, 8.6, "center")
pdf.save()
