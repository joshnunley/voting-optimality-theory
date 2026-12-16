"""Large-electorate threshold efficiencies for the common calibration model."""
from math import sqrt
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


def draw():
    m = 10
    h = [sqrt(k*(m-k)/m) for k in range(m+1)]
    ratio = 1 / sqrt(sum((a-b)**2 for a, b in zip(h,h[1:])))
    path = Path(__file__).resolve().parents[1] / 'tmp' / 'pdfs' / 'rank-curves.pdf'
    path.parent.mkdir(exist_ok=True, parents=True)
    pdf = Canvas(str(path), pagesize=(450, 168), invariant=1)
    pdf.setTitle('Gain over random choice for ten candidates')
    ink, teal, ochre, grid, muted = [HexColor(c) for c in
        ('#162F42', '#006757', '#AE4D1C', '#CBD6DA', '#536A79')]

    def label(x,y,s,color=ink,bold=False,align='left',size=8.5):
        pdf.setFont('Helvetica-Bold' if bold else 'Helvetica', size)
        pdf.setFillColor(color)
        fn = {'center':pdf.drawCentredString,'left':pdf.drawString,
              'right':pdf.drawRightString}[align]
        fn(x,y,s)

    def point(k,v):
        return 34+(k-1)*39.5, 32+126*v

    for i in range(6):
        x,y = point(1,i/5)
        pdf.setStrokeColor(grid)
        pdf.setLineWidth(.55)
        pdf.line(x,y,350,y)
        label(x-6,y-3,f'{20*i}%',muted,False,'right')
    for k in range(1,m):
        label(point(k,0)[0],19,str(k),align='center')
    label(192,3,'Number of valued positions',muted,True,'center')
    for name, color, fn, marker in [
            ('Plurality',ochre,lambda k:sqrt((m-k)/(k*(m-1))),'square'),
            ('Borda',ink,lambda k:sqrt(3*k*(m-k)/(m*m-1)),'circle'),
            ('Optimal guarantee',teal,lambda k:ratio,'bar')]:
        pdf.setLineWidth(1.5 if marker!='bar' else 2)
        pdf.setStrokeColor(color)
        pdf.setFillColor(color)
        coords = [point(k,fn(k)) for k in range(1,m)]
        for (x0,y0),(x1,y1) in zip(coords,coords[1:]):
            pdf.line(x0,y0,x1,y1)
        for x,y in coords:
            if marker=='circle':
                pdf.circle(x,y,2.5,fill=1,stroke=0)
            if marker=='square':
                pdf.rect(x-2,y-2,4,4,fill=1,stroke=0)
        label(358,coords[-1][1]-3,name,color,True)
    pdf.save()


if __name__ == '__main__':
    draw()
