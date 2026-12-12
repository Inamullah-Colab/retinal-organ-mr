# The figure reads the independent GCL and dry-AMD estimates from the companion study tables.
import csv,math
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
for f,n in [('AR','arial'),('ARB','arialbd')]:pdfmetrics.registerFont(TTFont(f,'C:/Windows/Fonts/'+n+'.ttf'))
base=Path('outputs/Journal_paper')
with (base/'Supplementary_material/S5/independent_gcl_dry_amd.tsv').open(encoding='utf8') as f:r=list(csv.DictReader(f,delimiter='\t'))
pdf=Canvas(str(base/'Figures/Figure_2_GCL_dry_AMD.pdf'),pagesize=(760,290))
def t(x,y,s,size=11,bold=False,ink='#163b45',align='left'):
    pdf.setFont('ARB' if bold else 'AR',size);pdf.setFillColor(HexColor(ink));getattr(pdf,{'left':'drawString','right':'drawRightString','mid':'drawCentredString'}[align])(x,y,s)
def l(x1,y1,x2,y2,color,width=1):
    pdf.setStrokeColor(HexColor(color));pdf.setLineWidth(width);pdf.line(x1,y1,x2,y2)
pos=lambda v:235+200*math.log(v/.9)/math.log(1.54/.9)
t(19,260,'Ganglion cell layer thickness and FinnGen dry AMD',18,True)
for x,s in [(19,'Imaging exposure and SNP set'),(460,'OR (95% CI)'),(593,'MR p'),(651,'Median F'),(710,'F < 10')]:t(x,226,s,9,True)
l(pos(1),76,pos(1),210,'#aab6b8')
labels=['UK Biobank, discovery','UK Biobank, LIFE-matched','LIFE-Adult, matched','LIFE-Adult, expanded']
for j,(a,label) in enumerate(zip(r,labels)):
    y=196-j*36;or_,lo,hi=map(float,[a['OR'],a['lower_OR'],a['upper_OR']]);color='#076966' if j<2 else '#9a4a34'
    t(19,y,label+' ('+a['k']+' SNPs)',11)
    l(pos(lo),y+4,pos(hi),y+4,color,2)
    for x in [pos(lo),pos(hi)]:l(x,y,x,y+8,color,1.5)
    pdf.setFillColor(HexColor(color));pdf.circle(pos(or_),y+4,4.7,fill=1,stroke=0)
    t(460,y,f'{or_:.2f} ({lo:.2f}–{hi:.2f})',10)
    t(593,y,f"{float(a['p']):.3g}",10);t(654,y,f"{float(a['median_F']):.1f}",10)
    t(713,y,a['n_F_below_10']+'/'+a['k'],10)
l(235,69,435,69,'#9aaab0')
for v in [.9,1.,1.2,1.5]:
    x=pos(v);l(x,66,x,70,'#687984');t(x,53,str(v),9,align='mid')
t(335,36,'Odds ratio (log axis)',9,align='mid')
t(19,13,'Confidence intervals are nominal. “F < 10” counts weak exposure instruments. The same dry-AMD outcome contributes to every estimate.',9)
pdf.save()

