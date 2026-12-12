# Construct the interactive display from saved study outputs so each figure can be traced to its input table.
import base64
import csv
import html
import json
from pathlib import Path

out = Path("outputs")
def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))

def number(x):
    return float(f"{float(x):.7g}")

tests = sorted(rows(out / "multi_cohort_eye_screen.tsv"), key=lambda x: float(x["p"]))
mr = [[r["cohort"],r["trait"],r["outcome_label"],int(r["k"]),number(r["beta"]),number(r["mean_F"]),number(r["p"]),number(r["holm_all"])] for r in tests]
markers = rows(Path("work/eye_screen/coloc_harmonized.tsv"))
region = sorted([[r["id"],int(r["pos38"]),r["ea"],r["oa"],number(r["px"]),number(r["py"])] for r in markers if abs(int(r["pos38"])-61790331)<=500000], key=lambda r:r[4])
gcl = sorted([[r["snp"],int(r["chr"]),int(r["pos38"]),r["ea"],number(r["F_LIFE"]),number(r["p_LIFE"]),r["original_matched"]=="TRUE"] for r in rows(out/"independent_gcl_snps.tsv") if r["published_panel"]=="TRUE" and r["use"]=="TRUE"],key=lambda r:(not r[-1],-r[4]))
assert len(region)==1903 and len(mr)==9338 and sum(r[7]<.05 for r in mr)==46 and len(gcl)==23
figs=sorted((out/"retinal_figures").glob("*.png"))
names=["Forest plots","SNP strength","FADS region","Cohort network","AMD associations","Gene and protein"]
assert len(figs)==len(names)
images="".join(f'<img class="figure" id="f{i}" alt="{html.escape(names[i])}" {"hidden" if i else ""} src="data:image/png;base64,{base64.b64encode(f.read_bytes()).decode()}">' for i,f in enumerate(figs))
buttons="".join(f'<button type="button" data-fig="{i}" aria-pressed="{str(i==0).lower()}">{x}</button>' for i,x in enumerate(names))
template='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Retinal genetics | Cross-cohort evidence</title>
<style>
:root{--navy:#17324a;--teal:#00736e;--faint:#d9e4e8;--grey:#496371}*{box-sizing:border-box}body{margin:0;color:var(--navy);background:#f0f4f5;font:16px/1.45 "Segoe UI",Arial,sans-serif}header{background:var(--navy);color:white;padding:26px max(4vw,calc((100vw - 1240px)/2)) 23px}main{max-width:1290px;margin:auto;padding:20px 24px}h1{font-weight:650;font-size:clamp(27px,3.6vw,42px);letter-spacing:-.035em;margin:0}header p{margin:7px 0 0;color:#dce9ed}section{background:white;border:1px solid var(--faint);padding:18px 22px;margin:0 0 20px;border-radius:8px}h2{font-size:22px;margin:0 0 14px}p{margin:.45rem 0 .9rem}.bar{display:flex;flex-wrap:wrap;align-items:center;gap:8px}button,select,input{font:inherit;border:1px solid #9db2ba;border-radius:4px;padding:7px 10px;background:white;color:var(--navy)}button{cursor:pointer;font-weight:600;font-size:14px}button[aria-pressed=true]{background:var(--teal);color:white;border-color:var(--teal)}button:disabled{opacity:.45;cursor:default}.figure{width:100%;height:auto;display:block;margin:12px 0 0}[hidden]{display:none!important}.filter{margin:15px 0}.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:14px;font-variant-numeric:tabular-nums}th,td{text-align:left;border-bottom:1px solid #e4ecee;padding:6px 8px}th{color:var(--grey);background:#f5f8f9}td.num{text-align:right}tbody tr:hover{background:#eff7f6}a{color:#006b68;text-decoration:underline;text-underline-offset:2px}.pager{display:flex;gap:12px;align-items:center;margin-top:10px}#count{margin-left:auto;color:var(--grey)}label{font-size:14px;color:var(--grey)}.source{display:inline-block;padding:5px 12px 5px 0}input[type=search]{min-width:210px}button:focus-visible,a:focus-visible,input:focus-visible,select:focus-visible{outline:3px solid #bd701e}footer{color:var(--grey);font-size:13px;margin:10px 0 24px}@media(max-width:700px){main{padding:10px}section{padding:12px}header{padding:20px}.figure{min-width:620px}.graphic{overflow:auto}}
</style><header><h1>Retinal genetics across cohorts</h1><p>Fundus, optical coherence tomography and age-related macular degeneration</p></header>
<main><section aria-label="Figures"><nav class="bar" aria-label="Select a figure">BUTTONS</nav><div class="graphic">IMAGES</div></section>
<section><h2>Explore the evidence</h2><nav class="bar" aria-label="Select results"><button data-set="mr" aria-pressed="true">Metabolite MR</button><button data-set="region" aria-pressed="false">FADS variants</button><button data-set="gcl" aria-pressed="false">LIFE-Adult GCL instruments</button></nav>
<div class="bar filter"><input type="search" id="query" aria-label="Search results" placeholder="Search trait, cohort or outcome"><label id="cohortLabel">Cohort <select id="cohort"><option>All cohorts</option></select></label><label id="correctLabel"><input type="checkbox" id="correct"> Holm p &lt; 0.05</label><span id="count" role="status"></span></div>
<div class="scroll"><table><thead id="heads"></thead><tbody id="data"></tbody></table></div><div class="pager"><button id="prev">Previous</button><span id="page"></span><button id="next">Next</button></div><p id="note"></p></section>
<section><h2>Genomic and protein resources</h2><p>Published immune-cell evidence links rs102275 to FADS2 expression. FADS1 catalyses a step producing arachidonate. The Canadian lipid and UKB OCT data give a 34% posterior probability of sharing a variant at this locus.</p>
<a class="source" href="https://www.ensembl.org/Homo_sapiens/Variation/Explore?v=rs102275">Ensembl variant</a>
<a class="source" href="https://www.uniprot.org/uniprotkb/O60427/entry">UniProt FADS1</a>
<a class="source" href="https://www.uniprot.org/uniprotkb/O95864/entry">UniProt FADS2</a>
<a class="source" href="https://doi.org/10.1371/journal.pgen.1005908">Published immune eQTL</a>
<a class="source" href="https://www.eqtlgen.org/sc/index.html">sc-eQTLGen</a>
<a class="source" href="https://pubmed.ncbi.nlm.nih.gov/30742112/">EyeGEx</a>
<a class="source" href="https://pmc.ncbi.nlm.nih.gov/articles/PMC13060246/">Ocular single-cell eQTL</a>
<a class="source" href="https://www.decode.com/summarydata/">deCODE pQTL resources</a></section>
<footer>Summary-level research estimates. The individual cohorts, lipid measures and AMD endpoints can overlap. SNP links open their external Ensembl records.</footer></main>
<script id="records" type="application/json">RECORDS</script><script>
const values=JSON.parse(document.querySelector('#records').textContent),$=id=>document.getElementById(id);
const headers={mr:['Cohort','Exposure','Outcome','SNPs','Beta','Mean F','MR p','Holm p'],region:['SNP','GRCh38 position','Effect allele','Other allele','CLSA lipid p','UKB CSI p'],gcl:['SNP','Chr','GRCh38 position','Effect allele','LIFE F','LIFE SNP–GCL p','Original panel match']};
const notes={mr:'Estimates are on the source GWAS scale. For AMD, beta is a log odds ratio. Holm correction covers all 9,338 forward tests. Rows are ordered by nominal MR p.',region:'All 1,903 harmonized SNPs in the primary ±500 kb FADS window. Both p-values are SNP associations, sorted by lipid p. Effect alleles follow the Canadian file.',gcl:'The broader LIFE sensitivity analysis used all 23 SNPs shown. The primary replication used the 17 exact matches. F is the squared LIFE exposure z-score.'};
let active='mr', page=0, subset=[],perPage=18;
const format=n=>n===0?'0':(Math.abs(n)<0.001?n.toExponential(2):Number(n.toPrecision(4)).toString());
function render(){
 const q=$('query').value.trim().toLowerCase(),co=$('cohort').value;
 subset=values[active].filter(row=>(active!=='mr'||((co==='All cohorts'||row[0]===co)&&(!$('correct').checked||row[7]<.05)))&&row.some(x=>String(x).toLowerCase().includes(q)));
 const pages=Math.max(1,Math.ceil(subset.length/perPage));page=Math.max(0,Math.min(page,pages-1));$('page').textContent=(page+1)+' / '+pages;$('prev').disabled=page===0;$('next').disabled=page+1>=pages;
 $('count').textContent=subset.length.toLocaleString()+' results';$('note').textContent=notes[active];
 $('heads').replaceChildren();const tr=$('heads').insertRow();headers[active].forEach(h=>{const th=document.createElement('th');th.scope='col';th.textContent=h;tr.append(th)});
 $('data').replaceChildren();
 for(const row of subset.slice(page*perPage,(page+1)*perPage)){const tr=$('data').insertRow();row.forEach((v,i)=>{const td=tr.insertCell();
 if(active!=='mr'&&i===0&&/^rs[0-9]+$/.test(v)){const a=document.createElement('a');a.href='https://www.ensembl.org/Homo_sapiens/Variation/Explore?v='+v;a.textContent=v;td.append(a)}
 else if(typeof v==='number'){td.className='num';td.textContent=(active==='region'&&i===1||active==='gcl'&&i===2)?String(v):format(v)}
 else td.textContent=typeof v==='boolean'?(v?'Yes':'No'):v})}
 if(!subset.length){const td=$('data').insertRow().insertCell();td.colSpan=headers[active].length;td.textContent='No matching results.'}
}
for(const v of [...new Set(values.mr.map(row=>row[0]))].sort())$('cohort').add(new Option(v,v));
document.querySelectorAll('[data-fig]').forEach(b=>b.onclick=()=>{document.querySelectorAll('[data-fig]').forEach(x=>x.setAttribute('aria-pressed',String(x===b)));document.querySelectorAll('.figure').forEach((x,i)=>x.hidden=i!==+b.dataset.fig)});
document.querySelectorAll('[data-set]').forEach(b=>b.onclick=()=>{active=b.dataset.set;page=0;$('query').value='';$('query').placeholder=active==='mr'?'Search trait, cohort or outcome':'Search SNP or position';$('cohortLabel').hidden=$('correctLabel').hidden=active!=='mr';document.querySelectorAll('[data-set]').forEach(x=>x.setAttribute('aria-pressed',String(x===b)));render()});
['query','correct','cohort'].forEach(k=>$(k).oninput=()=>{page=0;render()});$('prev').onclick=()=>{page--;render()};$('next').onclick=()=>{page++;render()};render();
</script></html>'''
payload=json.dumps({"mr":mr,"region":region,"gcl":gcl},ensure_ascii=True,separators=(",",":")).replace("<","\\u003c")
(out/"retinal_evidence_explorer.html").write_text(template.replace("BUTTONS",buttons).replace("IMAGES",images).replace("RECORDS",payload),encoding="utf-8")
