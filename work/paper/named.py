from pathlib import Path
import csv, json, re, math, sys
from collections import defaultdict
from html import escape
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

out=Path("outputs")
w=Path("work/paper")
def lines(path):
    with path.open(encoding="utf-8-sig",newline="") as h:return list(csv.DictReader(h,delimiter="\t"))
def save(path,rows):
    with path.open("w",encoding="utf-8",newline="") as h:
        wr=csv.DictWriter(h,fieldnames=rows[0],delimiter="\t");wr.writeheader();wr.writerows(rows)
tests=lines(out/"retinal_cohort_heatmap_tests.tsv")
pairs=lines(out/"retinal_cohort_replication.tsv")
ratio="ratio_AV_medianDiameter"
simple=dict(ApoA1="Apolipoprotein A-I",ApoB="Apolipoprotein B",LA="Linoleic acid",DHA="Docosahexaenoic acid",MUFA="Monounsaturated fatty acids",SFA="Saturated fatty acids",PUFA="Polyunsaturated fatty acids",Omega_3="Omega-3 fatty acids",Omega_6="Omega-6 fatty acids",Phosphatidylc="Phosphatidylcholines",Phosphoglyc="Phosphoglycerides",PG="Phosphoglycerides",TG="Triglycerides",Total_TG="Total triglycerides",Total_FA="Total fatty acids",Total_C="Total cholesterol",Total_FC="Total free cholesterol",Total_CE="Total cholesteryl esters",Total_PL="Total phospholipids in lipoproteins",Total_P="Total lipoprotein particle concentration",Total_L="Total lipids in lipoproteins",Clinical_LDL_C="Clinical LDL cholesterol",non_HDL_C="Non-HDL cholesterol",Remnant_C="Remnant cholesterol",Unsaturation="Degree of fatty-acid unsaturation",Sphingomyelins="Sphingomyelins",H7_AMD="Overall AMD",DRY_AMD="Dry AMD",WET_AMD="Wet AMD",cadby_PC_P_18_0_22_5="PC(P-18:0/22:5), Cadby",cadby_TG_48_3_NL_18_2="TG(48:3) with 18:2 neutral loss, Cadby")
sizes={"XS":"very small","S":"small","M":"medium","L":"large","XL":"very large","XXL":"extremely large"}
components=dict(FC="Free cholesterol",CE="Cholesteryl esters",C="Total cholesterol",TG="Triglycerides",PL="Phospholipids",P="Particle concentration",L="Total lipids",size="Mean particle diameter")
def name(t):
    if t=="PC(18:0_20:4)":return "Phosphatidylcholine (18:0_20:4), GeneRISK"
    if t in simple:return simple[t]
    if "_by_" in t:
        a,b=t.split("_by_");return f"{name(a)} / {name(b).lower()}"
    if t.endswith("_pct"):
        root=t[:-4]
        if root in simple:return name(root)+" (% of total fatty acids)"
        return name(root)+" (% of subclass lipids)"
    m=re.fullmatch(r"(?:(XS|S|M|L|XL|XXL)_)?(HDL|LDL|VLDL|IDL)_(FC|CE|C|TG|PL|P|L|size)",t)
    if m:
        size,group,analyte=m.groups();cl=(sizes[size]+" " if size else "")+group
        if analyte=="P":return cl[0].upper()+cl[1:]+" particle concentration"
        if analyte=="size":return "Mean "+cl+" particle diameter"
        return components[analyte]+" in "+cl
    if "_" in t:raise ValueError(t)
    return t
measures={r['measure'] for r in tests}
names={m:name(m) for m in sorted(measures)}
features={r['feature_id']:r['feature'] for r in tests}
order=['medianDiameter_artery','medianDiameter_vein',ratio,'D_A_std','D_V_std','eq_CRAE','eq_CRVE','ratio_CRAE_CRVE','tau1_artery','tau1_vein','ratio_AV_DF','VD_orig_artery','VD_orig_vein','ratio_VD','mean_angle_taa','mean_angle_tva','bifurcations','RNFL','GCL','IPL','GCC','INL','OPL','PS','RPE','CSI']
assert set(order)==features.keys()
focus=sorted((r for r in tests if r["feature_id"]==ratio and r["direction"]=="Eye to lipid" and float(r["holm_p"])<.05),key=lambda r:float(r["holm_p"]))
assert len(focus)==19 and all(r['partner_cohort']=='Qiang UKB' and r['k']=='2' for r in focus)
def key(r):return tuple(r[s] for s in ['feature_id','direction','measure','eye_cohort','partner_cohort'])
compar=defaultdict(list)
for p in pairs:
    for i,j in [('A','B'),('B','A')]:
        k=p['feature_id'],p['direction'],p['measure'],p['eye_'+i],p['partner_'+i]
        status=2 if p['nominal_both_same_sign']=='True' else 1 if p['same_sign']=='True' else -1
        compar[k].append([p['eye_'+j],p['partner_'+j],status,float(p['p_'+j]),float(p['beta_'+j])])
assert all(not compar[key(r)] for r in focus)
snap=w/'snapshot'
if len(sys.argv)>1:
    rr=Path(sys.argv[1])/'research/qiang_313_retina_cvd_2026_11_22/outputs'
    src=lines(rr/'two_retinal_ratio_SNPs_across_313.tsv')
    panel=[r for r in lines(Path("work/eye_screen/eyes.tsv")) if r["trait"]==ratio]
    selected={r['snp'] for r in panel}
    targets=[a for r in focus for a in lines(rr/'targets'/(r['measure']+'.tsv')) if a['snp'] in selected]
    snap.mkdir(exist_ok=True)
    save(snap/'eye.tsv',panel);save(snap/'targets.tsv',targets)
    save(snap/'lipid.tsv',[a for a in src if a['trait'] in {r['measure'] for r in focus}])
else:
    panel=lines(snap/'eye.tsv');targets=lines(snap/'targets.tsv');src=lines(snap/'lipid.tsv')
exp={r['snp']:r for r in panel}
snps=['rs495828','rs1231281']
fstats={s:(float(exp[s]['bx'])/float(exp[s]['sx']))**2 for s in snps}
hits=[]; audit=[]
# Rebuild each two-SNP estimate from aligned effects. The assertions below compare
# both its coefficient and its nominal p-value with the archived screen.
for r in focus:
    m=r['measure']; effects=[];weights=[]
    target={a['snp']:a for a in targets if a['trait']==m}
    for s in snps:
        a=next(a for a in src if a['snp']==s and a['trait']==m)
        x=float(exp[s]['bx']); t=target[s]; assert {t['ea'],t['oa']}=={exp[s]['ea'],exp[s]['oa']} and t['status']=='aligned' and float(t['beta_aligned'])==float(a['beta_aligned'])
        y=float(a['beta_aligned'])*(1 if t['ea']==exp[s]['ea'] else -1); se=float(a['se']);v=y/x;effects.append(v);weights.append((x/se)**2)
        audit.append(dict(measure=m,lipid=name(m),snp=s,effect_allele=exp[s]['ea'],other_allele=exp[s]['oa'],exposure_beta=x,exposure_se=exp[s]['sx'],F=fstats[s],outcome_beta=y,outcome_se=se,Wald_beta=v,Wald_p=math.erfc(abs(y/se)/math.sqrt(2))))
    b=sum(y*q for y,q in zip(effects,weights))/sum(weights); assert abs(b-float(r['beta']))<1e-7,(m,b,r['beta'])
    Q=sum(q*(v-b)**2 for q,v in zip(weights,effects));se=(max(1,Q)/sum(weights))**.5
    p=math.erfc(abs(b/se)/math.sqrt(2));assert abs(math.log(p/float(r['p'])))<1e-7
    h=dict(lipid=name(m),source_code=m,beta=b,se=se,lower95=b-1.959963985*se,upper95=b+1.959963985*se,p=float(r["p"]),holm_p=float(r["holm_p"]),Q_p=math.erfc(math.sqrt(Q/2)),k=2,external_exact_comparison="unavailable")
    hits.append(h)
save(out/'named_ratio_lipids.tsv',hits)
save(w/'ratio_snp_audit.tsv',audit)
concord=[dict(lipid_or_endpoint=name(p['measure']),**p) for p in pairs if p['nominal_both_same_sign']=='True']
save(w/'nominal_concordance.tsv',concord)
print("Ratio:",len(hits),sum(h['beta']>0 for h in hits),"positive; F",fstats,"concordant",len(concord))
# Publication figure uses fixed columns and prints the actual coefficient and adjusted p-value.
paper=out/'named_ratio_lipids.pdf'
C=Canvas(str(paper),pagesize=(750,650))
def label(x,y,s,size=10,bold=False,color="#20394a",align="left"):
    C.setFont("Helvetica-Bold" if bold else "Helvetica",size);C.setFillColor(HexColor(color))
    getattr(C,{"left":"drawString","right":"drawRightString","center":"drawCentredString"}[align])(x,y,str(s))
def tile(x,y,width,height,fill):
    C.setFillColor(HexColor(fill));C.rect(x,y,width,height,stroke=0,fill=1)
label(28,613,"Retinal artery-to-vein median diameter ratio and circulating lipids",19,True)
label(28,592,"Two UK Biobank fundus instruments. Rows retain the original correction across 8,451 reverse-direction tests.",10)
label(28,563,"Qiang NMR measure",11,True)
for x,title in [(428,"UKB estimate"),(519,"Holm p"),(647,"Other cohorts")]:label(x,563,title,10,True,align="center")
for i,h in enumerate(hits):
    y=538-i*23
    if i%2==0:tile(22,y-6,704,22,"#f2f6f7")
    label(28,y,h['lipid'],10)
    tile(389,y-4,77,19,"#126963" if h['beta']>0 else "#904126")
    label(428,y,f"{h['beta']:+.3f}",11,True,"#ffffff","center")
    label(519,y,format(h['holm_p'],'.3g'),10,align="center")
    tile(582,y-4,130,19,"#e9e3db");label(647,y,"Unavailable",9,False,"#695640","center")
label(28,93,"Positive and negative estimates refer to the lipid GWAS scale per unit of genetically predicted diameter ratio.",10)
label(28,74,"A concentration and its percentage of subclass lipids are different measurements. HDL, LDL and VLDL denote lipoprotein classes.",9)
label(28,55,"Exact lipid–fundus comparisons were unavailable in CLSA, METSIM, GeneRISK, Cadby and LIFE-Adult imaging.",9)
label(28,36,"The 19 correlated measures share rs495828 and rs1231281. Imaging and lipid GWAS participants may overlap.",9)
C.save()
payload=dict(names=names,features={i:features[i] for i in order},focus=[r['measure'] for r in focus],tests=[[*key(r),float(r['beta']),float(r['p']),float(r['holm_p']),int(r['k']),compar[key(r)]] for r in tests])
template=(w/'atlas_template.html').read_text(encoding='utf8')
(out/'named_lipid_heatmap.html').write_text(template.replace('PAYLOAD',json.dumps(payload,separators=(',',':')).replace('<','\\u003c')),encoding='utf8')

