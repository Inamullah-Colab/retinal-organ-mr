# The input contains exact cohort pairs that passed the nominal same-direction criterion.
from pathlib import Path
import csv
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
w=Path('work/paper')
with (w/'nominal_concordance.tsv').open(encoding='utf8') as f:rows=list(csv.DictReader(f,delimiter='\t'))
rows.sort(key=lambda a:(0 if a['direction']=='Lipid to eye' else 1 if a['direction']=='Eye to AMD' else 2,a['feature'],a['partner_A'],a['lipid_or_endpoint']))
def shorten(s):
    return s.replace(' (% of subclass lipids)',' (% lipids)').replace('1-stearoyl-2-arachidonoyl-GPC (18:0/20:4)','1-stearoyl-2-arachidonoyl-GPC').replace('Outer plexiform plus outer nuclear layers','Outer plexiform + outer nuclear').replace('Retinal pigment epithelium measure','Retinal pigment epithelium')
c=Canvas('outputs/named_cohort_agreement.pdf',pagesize=(950,610))
def txt(x,y,s,size=10,bold=False,col='#193540'):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.setFillColor(HexColor(col));c.drawString(x,y,s)
def bg(x,y,width,height,col):
    c.setFillColor(HexColor(col));c.rect(x,y,width,height,stroke=0,fill=1)
for page,part in enumerate([rows[:21],rows[21:]],1):
    txt(25,576,'Exact associations with the same direction in two cohorts',20,True)
    txt(25,555,'Both nominal p-values < 0.05. The two estimates in each row share either their eye GWAS or their partner GWAS.',11)
    for x,s in [(25,'Retinal feature'),(203,'Direction'),(275,'Lipid measure or AMD endpoint'),(552,'Eye / partner A'),(656,'Sign and p'),(744,'Eye / partner B'),(850,'Sign and p')]:txt(x,522,s,10,True)
    for i,r in enumerate(part):
        y=503-20*i
        if i%2==0:bg(20,y-5,908,19,'#f0f5f5')
        txt(25,y,shorten(r['feature']),9);txt(203,y,r['direction'].replace(' to ',' > '),9)
        txt(275,y,shorten(r['lipid_or_endpoint']),9)
        for suf,x,xx in [('A',552,656),('B',744,850)]:
            val=float(r['beta_'+suf]);p=float(r['p_'+suf])
            txt(x,y,r['eye_'+suf]+' / '+r['partner_'+suf].replace('Qiang UKB','Qiang'),9)
            bg(xx-2,y-4,70,16,'#126963' if val>0 else '#904126')
            txt(xx+3,y,('+' if val>0 else '-')+'   '+format(p,'.3g'),9,True,'#ffffff')
    txt(25,55,'Green = positive coefficient. Rust = negative coefficient. The number next to each sign is the nominal MR p-value.',10)
    txt(25,36,'None passed Holm correction on both sides. The 19 diameter-ratio associations have no exact external comparator and are shown separately.',10)
    txt(900,36,str(page)+'/2',9);c.showPage()
c.save()

