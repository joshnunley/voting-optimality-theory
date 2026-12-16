"""Break down attainable gain on matched sets of sixteen proposals."""

import csv
from collections import defaultdict
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
data = defaultdict(dict)
with (root / "results" / "representatives.csv").open() as f:
    for row in csv.DictReader(f):
        if float(row["alpha"]) == 0.5:
            data[int(row["K"])][row["quantity"]] = float(row["estimate"])

pdf = Canvas(
    str(root / "tmp/pdfs/representation.pdf"), pagesize=(460, 237), invariant=1
)
pdf.setTitle("The outcome and the two sources of lost welfare")
ink, green, orange, gray, blue = map(
    HexColor, ("#162F42", "#006757", "#D8884F", "#D7E0E4", "#405966")
)


def text(x, y, msg, color=ink, size=8.5, bold=False, align="left"):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(color)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "middle": pdf.drawCentredString,
    }[align](x, y, msg)


text(
    0,
    222,
    "Share of the gain from choosing the best of sixteen proposals",
    bold=True,
    size=11,
)
for left, color, name in [
    (0, green, "Achieved using similarity"),
    (148, orange, "Lost in the candidate vote"),
    (299, gray, "Lost when forming platforms"),
]:
    pdf.setFillColor(color)
    pdf.rect(left, 202, 8, 8, stroke=0, fill=1)
    text(left + 12, 203, name, size=8.4)

start, width = 111, 301
for i in range(5):
    x = start + width * i / 4
    text(x, 183, str(i * 25) + "%", color=blue, size=8, align="middle")
    pdf.setStrokeColor(gray)
    pdf.setLineWidth(0.5)
    pdf.line(x, 6, x, 179)
text(0, 183, "K", color=blue, bold=True)
text(27, 183, "Platform", color=blue, bold=True)
for j, k in enumerate((1, 5, 10, 20)):
    d = data[k]
    y = 160 - 45 * j
    text(0, y - 5, str(k), bold=True, size=10)
    for i, (name, value, policy) in enumerate(
        [
            ("Personal", "self_match", "self_policy"),
            ("Constituency", "delegate_plurality", "delegate_policy"),
        ]
    ):
        achieved = d[value] / d["direct"]
        bound = d[policy] / d["direct"]
        assert 0 <= achieved <= bound <= 1
        y0 = y - i * 17
        text(27, y0 + 1, name)
        for left, right, color in [
            (0, achieved, green),
            (achieved, bound, orange),
            (bound, 1, gray),
        ]:
            pdf.setFillColor(color)
            pdf.rect(
                start + left * width,
                y0 - 2,
                (right - left) * width,
                13,
                stroke=0,
                fill=1,
            )
        text(
            460, y0 + 1, f"{100 * achieved:.1f}%", color=green, bold=True, align="right"
        )
pdf.showPage()
pdf.save()
