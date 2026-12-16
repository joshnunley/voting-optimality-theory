"""Fractions of the optimal structured ranking gain for package elections."""
import csv
from math import sqrt
from pathlib import Path
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root/'results'/'package-limits.csv').open() as f:
    rows = [r for r in csv.DictReader(f) if r['rates']=='0.5']
pdf = Canvas(str(root/'tmp'/'pdfs'/'package-curves.pdf'), pagesize=(460,201), invariant=1)
pdf.setTitle('Welfare gains under issue perception errors')
ink, teal, ochre, grid, muted = [HexColor(c) for c in
    ('#162F42', '#006757', '#AE4D1C', '#D0DBDF', '#536A79')]


def label(x,y,s,color=ink,bold=False,center=False,size=8.5):
    pdf.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    pdf.setFillColor(color)
    (pdf.drawCentredString if center else pdf.drawString)(x,y,s)


for j,(n,top) in enumerate([(1,16),(7,14),(100,10)]):
    left=25+150*j
    def point(d,v):
        return left+120*(d-2)/(top-2), 41+130*v
    label(left+60,185,str(n)+(' voter' if n==1 else ' voters'),ink,True,True,10)
    for level in (0,.25,.5,.75,1):
        y=point(2,level)[1]
        pdf.setLineWidth(.5)
        pdf.setStrokeColor(grid)
        pdf.line(left,y,left+120,y)
        if j==0:
            label(0,y-2.6,f'{int(100*level)}%',muted,size=7.5)
    for d in range(2,top+1,2):
        label(point(d,0)[0],29,str(d),muted,center=True,size=7.6)
    pdf.setStrokeColor(muted)
    pdf.setDash(2.3,2.3)
    pdf.setLineWidth(.9)
    y=point(2,sqrt(.75))[1]
    pdf.line(left,y,left+120,y)
    pdf.setDash()
    for key,color in [('top_fraction',teal),('borda_fraction',ochre)]:
        coords=[point(int(r['issues']),float(r[key])) for r in rows if int(r['voters'])==n]
        pdf.setStrokeColor(color)
        pdf.setFillColor(color)
        pdf.setLineWidth(1.35)
        for a,b in zip(coords,coords[1:]):
            pdf.line(*a,*b)
        for x,y in coords:
            if color==teal:
                pdf.circle(x,y,2.45,fill=1,stroke=0)
            else:
                pdf.rect(x-2,y-2,4,4,fill=1,stroke=0)
label(27,6,'Number of issues',ink,True)
label(131,6,'Optimal top half',teal,True)
label(229,6,'Ordinary Borda',ochre,True)
label(321,6,'Dashed line at 86.6%',muted,True)
pdf.save()
