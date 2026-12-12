import csv, re, math
from collections import defaultdict, Counter
from pathlib import Path

out=Path("outputs")
w=Path("work/cohort_heatmap")
def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def save(path, records):
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=records[0],delimiter="\t"); writer.writeheader();writer.writerows(records)
def table(n):return read(out/(n+".tsv"))
features=dict(re.findall(r'(\w+)="([^"]+)"',Path("work/retina_panel/trait_labels.R").read_text()))
endpoints=["H7_AMD","DRY_AMD","WET_AMD"]
for end in endpoints: del features[end]
oct_ids=list(features)[-9:]; partners=["CLSA","METSIM","GeneRISK","Cadby","Qiang UKB"]
assert len(features)==26
allowed=set("ApoA1 ApoB DHA DHA_pct LA LA_pct MUFA MUFA_pct Omega_3 Omega_3_pct Omega_6 Omega_6_pct PG PUFA PUFA_pct Phosphatidylc Phosphoglyc Remnant_C SFA SFA_pct Sphingomyelins TG Total_C Total_CE Total_FA Total_FC Total_L Total_P Total_PL Total_TG Unsaturation".split())
def lipid(cohort,name):
    return cohort!="Qiang UKB" or all(t in allowed or any(z in t for z in ["LDL","HDL","IDL"]) for t in name.split("_by_"))
forward,reverse,amd="Lipid to eye","Eye to lipid","Eye to AMD"
recs=[]
def add(eye,study,dr,feature,measure,k,b,p,holm,ff="",q="",med="",weak=""):
    if feature not in features or not lipid(study,measure): return
    recs.append(dict(eye_cohort=eye,partner_cohort=study,direction=dr,feature_id=feature,feature=features[feature],measure=measure,k=int(k),beta=float(b),p=float(p),holm_p=float(holm),mean_F=ff,Q_p=q,median_F=med,n_F_below_10=weak))
for a in table("multi_cohort_eye_screen"):
    add("UKB",a["cohort"],forward,a["outcome"],a["trait"],a["k"],a["beta"],a["p"],a["holm_all"],a["mean_F"],a["Q_p"])
for a in table("eye_to_molecular_lipid_mr"):
    add("UKB",a["cohort"],reverse,a["eye_exposure"],a["metabolite_outcome"],a["k"],a["beta"],a["p"],a["holm_243"],a["mean_F"],a["Q_p"])
for a in table("bidirectional_eye_screen"):
    if a["outcome"] in features:
        add("UKB","Qiang UKB",reverse,a["outcome"],a["trait"],a["k_reverse"],a["beta_reverse"],a["p_reverse"],a["holm_reverse"])
for a in table("retinal_features_to_amd"):
    add("UKB","FinnGen",amd,a["trait"],a["outcome"],a["k"],a["beta"],a["p"],a["holm_78"],a["mean_F"],a["Q_p"])
for a in read(w/"life_checks.tsv"):
    add("LIFE",a["partner"],amd if a["partner"]=="FinnGen" else reverse,a["trait"],a["measure"],a["k"],a["beta"],a["p"],a["holm"],a["mean_F"],a["Q_p"],a["median_F"],a["weak"])
def key(a):return (a["eye_cohort"],a["partner_cohort"],a["direction"],a["feature_id"],a["measure"])
index={key(a):a for a in recs}
assert len(index)==len(recs)
save(out/"retinal_cohort_heatmap_tests.tsv",recs)
qt={a["measure"] for a in recs if a["partner_cohort"]=="Qiang UKB"}
cols=[("UKB",forward,c,"") for c in partners]+[("UKB",reverse,c,"") for c in partners]+[("UKB",amd,"FinnGen",e) for e in endpoints]+[("LIFE",reverse,c,"") for c in partners]+[("LIFE",amd,"FinnGen",e) for e in endpoints]
ids=[f"c{n:02}" for n in range(len(cols))]
groups=defaultdict(list)
for a in recs:
    g=(a["eye_cohort"],a["direction"],a["partner_cohort"],a["measure"] if a["direction"]==amd else "")
    groups[(cols.index(g),a["feature_id"])].append(a)
cells=[]
for f in features:
    for i,(eye,dr,c,end) in enumerate(cols):
        ls=groups[(i,f)];nom=sum(a["p"]<.05 for a in ls);corr=sum(a["holm_p"]<.05 for a in ls)
        reason="" if ls else ("LIFE replication table omitted CSI" if f=="CSI" else "LIFE replication table covers OCT only")
        assert ls or (eye=="LIFE" and (f=="CSI" or f not in oct_ids))
        cells.append(dict(column=ids[i],eye_cohort=eye,direction=dr,partner=c,endpoint=end,feature_id=f,feature=features[f],tested=len(ls),nominal=nom,holm=corr,missing_reason=reason))
save(w/"cells.tsv",cells)
# Pair the same phenotype, assay and MR direction across a change of cohort.
# Sign agreement and significance in both cohorts are recorded in separate fields.
def paired(a,b,axis):
    sig=a["beta"]*b["beta"]>0
    return dict(comparison=axis,direction=a["direction"],feature_id=a["feature_id"],feature=a["feature"],measure=a["measure"],partner_A=a["partner_cohort"],eye_A=a["eye_cohort"],k_A=a["k"],beta_A=a["beta"],p_A=a["p"],holm_A=a["holm_p"],partner_B=b["partner_cohort"],eye_B=b["eye_cohort"],k_B=b["k"],beta_B=b["beta"],p_B=b["p"],holm_B=b["holm_p"],same_sign=sig,nominal_both_same_sign=sig and max(a["p"],b["p"])<.05,holm_both_same_sign=sig and max(a["holm_p"],b["holm_p"])<.05,conjunction_p=max(a["p"],b["p"]) if sig else 1.0)
comparisons=[]
for a in recs:
    eye,s,dr,f,m=key(a)
    if s=="CLSA":
        b=index.get((eye,"METSIM",dr,f,m))
        if b:comparisons.append(paired(a,b,"Lipid cohorts; shared eye data"))
    if eye=="UKB":
        b=index.get(("LIFE",s,dr,f,m))
        if b:comparisons.append(paired(a,b,"Eye cohorts; shared partner data"))
save(out/"retinal_cohort_replication.tsv",comparisons)
print("Qiang lipid measures",len(qt),"displayed models",len(recs))
for key_,ls in sorted(groups.items()):
    if any(a["holm_p"]<.05 for a in ls):print("Holm cell",cols[key_[0]],key_[1],sum(a["holm_p"]<.05 for a in ls))
print("Replication calls",Counter((x["comparison"],x["direction"],x["eye_A"]) for x in comparisons if x["nominal_both_same_sign"]))
print("Both pass Holm",sum(x["holm_both_same_sign"] for x in comparisons))
