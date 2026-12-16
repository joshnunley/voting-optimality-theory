"""Draw vector figure from exact enumeration."""
from pathlib import Path
import csv
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

root = Path(__file__).resolve().parents[1]
with (root/'results/priority-ballots.csv').open() as f:
    rows = {r['tiers']:r for r in csv.DictReader(f) if r['voters']=='100' and r['issues']=='6'}
out = root/'tmp/pdfs'
out.mkdir(exist_ok=True, parents=True)
pdf = canvas.Canvas(str(out/'priority.pdf'), pagesize=(450,164), invariant=1)
pdf.setTitle("How much do simpler ballots retain?")
ink,muted,teal,light = map(HexColor,('#182F42','#476178','#007565','#E7F0F3'))

def label(x,y,words,size=9,bold=False,color=ink,right=False):
    pdf.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    pdf.setFillColor(color)
    (pdf.drawRightString if right else pdf.drawString)(x,y,words)

label(0,149,'PRIORITY REQUEST',8,True,muted)
label(185,149,'POSSIBLE REPLIES',8,True,muted,True)
label(210,149,'SHARE OF THE FULL RANKING GAIN',8,True,muted)
pdf.setStrokeColor(HexColor('#A8BACA'))
pdf.setLineWidth(.5)
pdf.line(0,141,450,141)
for i,(key,name) in enumerate([('1-5','Mark one issue'),('2-4','Mark two issues'),('3-3','Mark three issues'),
                              ('2-2-2','Sort into three pairs'),('1-1-1-1-1-1','Rank all six issues')]):
    y=120-i*27
    ratio=float(rows[key]['gain_percent'])/float(rows['1-1-1-1-1-1']['gain_percent'])
    label(0,y,name,10,i==2)
    label(185,y,rows[key]['messages'],10,i==2,ink,True)
    pdf.setFillColor(light)
    pdf.rect(210,y-1,195,10,fill=1,stroke=0)
    pdf.setFillColor(teal if i in (2,3) else muted)
    pdf.rect(210,y-1,195*ratio,10,fill=1,stroke=0)
    label(449,y,f'{ratio:.1%}',10,True,teal if i in (2,3) else ink,True)
pdf.showPage()
pdf.save()
