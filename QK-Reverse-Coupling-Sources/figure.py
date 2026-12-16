"""Draw two panels of the alpha-aligned comparison from trajectories.csv."""
from math import log2, log
from csv import DictReader
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
import os
root=Path(os.environ.get("DEJAVU_DIR","/usr/share/fonts/truetype/dejavu"))
pdfmetrics.registerFont(TTFont('Deja',(root/'DejaVuSans.ttf').as_posix()))
pdfmetrics.registerFont(TTFont('Heavy',(root/'DejaVuSans-Bold.ttf').as_posix()))
data={'factor':[],'direct':[]}
with open('checks/trajectories.csv') as f:
    for r in DictReader(f):
        if r['gamma']=='0.2' and r['direction']=='15' and r['design']=='original':
            data[r['mode']].append((float(r['alpha']),float(r['reverse'])))
ink='#173749'; muted='#485E6B'; cool='#006F6A'; warm='#B7552D'; grid='#CDDDDF'
c=Canvas('comparison.pdf',pagesize=(620,224),invariant=1)
c.setLineCap(1);c.setLineJoin(1)
def txt(x,y,text,col=ink,sz=11,orient='left',bold=False):
    c.setFont('Heavy' if bold else 'Deja',sz);c.setFillColor(HexColor(col))
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[orient](x,y,text)
def line(x,y,xx,yy,col=grid,lw=.8,ds=()):
    c.setDash(ds);c.setStrokeColor(HexColor(col));c.setLineWidth(lw);c.line(x,y,xx,yy);c.setDash([])
for panel,(x0,x1,lo,hi,yl,yh,yt,xt) in enumerate([(43,281,0,4.5,-4,12,[-4,0,4,8,12],[0,1,2,3,4]),(346,600,4,1280,-.015,.55,[0,.1,.2,.3,.4,.5],[4,16,64,256,1280])]):
    def x(v):return x0+(x1-x0)*(log2(v/lo)/log2(hi/lo) if panel else (v-lo)/(hi-lo))
    def y(v):return 33+137*(v-yl)/(yh-yl)
    txt(x0,187,'B    α G₅₁' if panel else 'A    G₅₁  (×10⁻³)',ink,13,bold=True)
    for v in yt:
        line(x0,y(v),x1,y(v),grid if v else '#78929D',.75 if v else 1)
        txt(x0-7,y(v)-3.5,str(v).replace('-','−'),muted,10,'right')
    for v in xt:
        txt(x(v),16,str(v),muted,10,'center')
    txt((x0+x1)/2,1,'α',ink,11,'center')
    if panel:
        z=.8*log(1.5)
        line(x0,y(z),x1,y(z),ink,1.2,(4,4))
        txt(x1-2,y(z)-15,'4λ/5 ≈ 0.3244',ink,10,'right')
    for name,color in [('factor',cool),('direct',warm)]:
        vals=[(x(a),y(a*v if panel else v*1000)) for a,v in data[name] if lo<=a<=hi]
        p=c.beginPath();p.moveTo(*vals[0])
        for point in vals[1:]: p.lineTo(*point)
        c.setLineWidth(2.55);c.setStrokeColor(HexColor(color));c.setDash([] if name=='factor' else [6,3]);c.drawPath(p)
        c.setDash([])
line(363,211,383,211,cool,2.6);txt(391,207,'U, V',ink,11)
line(469,211,489,211,warm,2.6,(6,3));txt(497,207,'G',ink,11)
c.showPage();c.save()
