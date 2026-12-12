# Use the archived cohort-specific estimates and sensitivity results as the inputs to these figures.
r <- commandArgs(TRUE)[1];.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid)})
source("outputs/read_effect_dosages.R")
o <- function(f)fread(file.path("outputs",paste0(f,".tsv")))
out <- "outputs/retinal_figures";dir.create(out,showWarnings=FALSE)
ink <- "#17324A"; slate <- "#4C6679"; light <- "#DCE6ED"; teal <- "#007E77"; blue <- "#3569AC"; gold <- "#A75818"; pale <- "#F2F6F8"
txt <- function(x,y,s,size=11,col=ink,bold=FALSE,just="left",rot=0)grid.text(s,x,y,just=just,rot=rot,gp=gpar(fontfamily="sans",fontsize=size,col=col,fontface=if(bold)2 else 1))
seg <- function(x,y,X,Y,col=light,lw=1,lt=1)grid.segments(x,y,X,Y,gp=gpar(col=col,lwd=lw,lty=lt))
dot <- function(x,y,col=teal,mm=2.5,shape=16)grid.points(unit(x,"npc"),unit(y,"npc"),pch=shape,size=unit(mm,"mm"),gp=gpar(col=col,fill=col))
rect <- function(x,y,wd,ht,fill,border=NA)grid.rect(x,y,wd,ht,gp=gpar(fill=fill,col=border))
header <- function(title,sub){txt(.054,.941,title,23,bold=TRUE);txt(.055,.884,sub,11.5,slate);seg(.055,.850,.947,.850)}
footer <- function(a,b){seg(.055,.134,.947,.134);txt(.055,.097,a,10,slate);txt(.055,.055,b,10,slate)}
map <- function(x,lo,hi,l,h)l+(x-lo)/(hi-lo)*(h-l)
fmt <- function(p)format.pval(p,digits=3,eps=1e-12)
fwd <- o("multi_cohort_eye_screen");gcl<-o("independent_gcl_dry_amd")
ca <- fwd[cohort=="CLSA" & startsWith(trait,"arachidonate") & outcome=="CSI"]
fi <- fwd[cohort=="METSIM" & startsWith(trait,"arachidonate") & outcome=="CSI"]
forest <- function(){
 header("Two retinal hypotheses across cohorts","Horizontal lines show nominal 95% confidence intervals. Each panel has its own effect scale.")
 block <- function(labels,mid,lo,hi,p,f,k,y,title,rng,ticks,null,logx=FALSE,cols){
  tr<-if(logx)log else identity; fx<-function(v)map(tr(v),tr(rng[1]),tr(rng[2]),.372,.675)
  txt(.055,y[1]+.073,title,14,bold=TRUE); txt(.747,y[1]+.066,"SNPs",9,slate,just="center");txt(.826,y[1]+.066,"Mean F",9,slate,just="center");txt(.932,y[1]+.066,"MR p",9,slate,just="right")
  seg(fx(null),min(y)-.03,fx(null),max(y)+.035,slate,1,2)
  for(i in seq_along(y)){txt(.057,y[i],labels[i],11);seg(fx(lo[i]),y[i],fx(hi[i]),y[i],cols[i],2);dot(fx(mid[i]),y[i],cols[i],3);txt(.747,y[i],k[i],10,just="center");txt(.826,y[i],sprintf("%.1f",f[i]),10,just="center");txt(.932,y[i],fmt(p[i]),10,just="right")}
  yy<-min(y)-.045;seg(.372,yy,.675,yy);for(t in ticks){seg(fx(t),yy,fx(t),yy-.009,slate);txt(fx(t),yy-.027,format(t,trim=TRUE),8.5,slate,just="center")}
 }
 d<-rbind(ca,fi)
 block(c("Canada  /  CLSA","Finland  /  METSIM"),d$beta,d$lower,d$upper,d$p,d$mean_F,d$k,c(.715,.650),"Arachidonate to CSI thickness (beta)",c(-.01,.125),c(0,.04,.08,.12),0,cols=c(blue,teal))
 block(c("UK Biobank  /  original","UK Biobank  /  matched SNPs","LIFE-Adult  /  matched SNPs","LIFE-Adult  /  broader panel"),gcl$OR,gcl$lower_OR,gcl$upper_OR,gcl$p,gcl$mean_F,gcl$k,c(.430,.365,.300,.235),"Ganglion cell layer to dry AMD (odds ratio)",c(.9,1.55),c(1,1.2,1.4),1,TRUE,c(blue,blue,teal,gold))
 footer("The arachidonate estimates share the UK Biobank OCT outcome. The ganglion cell estimates share the FinnGen dry-AMD outcome.","The matched LIFE-Adult panel is the primary external OCT check. The broader panel is a sensitivity analysis.")
}
snps <- function(){
 header("Which SNPs carry the evidence?","Arachidonate Wald estimates on the left. Ganglion cell layer instrument strength in two OCT cohorts on the right.")
 s<-o("metsim_arachidonate_csi_snps"); s<-rbind(data.table(snp="rs102275",ratio=ca$beta,lower=ca$lower,upper=ca$upper,snp_F=ca$mean_F),s[,.(snp,ratio,lower,upper,snp_F)])
 txt(.055,.792,"Arachidonate to CSI thickness",15,bold=TRUE);txt(.548,.792,"Ganglion cell layer strength",15,bold=TRUE)
 txt(.055,.733,"SNP  /  cohort",10,slate);txt(.458,.733,"F",10,slate,just="right")
 fx<-function(v)map(v,-.13,.36,.210,.423);y<-c(.637,.540,.443,.346)
 seg(fx(0),.285,fx(0),.700,slate,1,2)
 for(i in 1:4){cl<-if(i==1)blue else teal;txt(.055,y[i]+.012,s$snp[i],12,bold=TRUE);txt(.055,y[i]-.022,if(i==1)"CLSA" else "METSIM",9,slate);seg(fx(s$lower[i]),y[i],fx(s$upper[i]),y[i],cl,2);dot(fx(s$ratio[i]),y[i],cl,3.3);txt(.46,y[i],round(s$snp_F[i],1),10,just="right")}
 seg(.210,.276,.423,.276);for(v in c(-.1,0,.1,.2,.3)){txt(fx(v),.25,format(v),8.5,slate,just="center")};txt(.308,.204,"Wald estimate (95% CI)",10,just="center")
 z<-o("independent_gcl_snps")[original_matched==TRUE & use==TRUE];pr<-o("corrected_hit_snp_evidence")[trait=="GCL" & outcome=="DRY_AMD"];z<-merge(z,pr[,.(snp,F_UKB=snp_F)],by="snp")
 xx<-function(v)map(log10(v),1,2.6,.613,.912);yy<-function(v)map(log10(v),-2.6,2.1,.27,.706)
 rect(.7625,(yy(.00251)+yy(10))/2,.299,yy(10)-yy(.00251),pale);seg(.613,yy(10),.912,yy(10),gold,1.3,2)
 for(i in seq_len(nrow(z)))dot(xx(z$F_UKB[i]),yy(z$F_LIFE[i]),if(z$F_LIFE[i]<10)gold else teal,3.3)
 for(v in c(.01,.1,1,10,100)){txt(.600,yy(v),format(v,scientific=FALSE,trim=TRUE),8.5,slate,just="right")}
 for(v in c(10,30,100,300))txt(xx(v),.248,v,8.5,slate,just="center")
 txt(.762,.204,"UK Biobank F (log scale)",10,just="center");txt(.550,.480,"LIFE-Adult F (log scale)",10,just="center",rot=90)
 txt(.907,yy(10)+.018,"F = 10",8.5,gold,just="right")
 footer("The three Finnish instruments are in one chromosome 11 region. The Canadian model uses one variant.","Of 17 matched ganglion cell instruments, 11 have F below 10 in LIFE-Adult. Each dot on the right is one SNP.")
}
reg<-fread("work/eye_screen/coloc_harmonized.tsv")[abs(pos38-61790331)<=500000];stopifnot(nrow(reg)==1903)
panel<-file.path(r,"tools/setup_instruments/reference_EUR/EUR");bim<-fread(paste0(panel,".bim"),header=FALSE);bim[,bed_row:=.I]
ld<-merge(reg,bim[V1==11 & V2 %in% reg$id,.(id=V2,pos=V4,a1=V5,a2=V6,bed_row)],by=c("id","pos"))
ld<-ld[(ea==a1&oa==a2)|(ea==a2&oa==a1)]
G<-read_effect_dosages(ld,panel,503);ld[,r2:=as.vector(cor(G,G[,which(ld$id=="rs102275")],use="pairwise.complete.obs")^2)]
reg[,r2:=ld$r2[match(key,ld$key)]]
regional <- function(){
 header("Variant associations across the FADS region","1,903 shared variants within 500 kb of rs102275 on either side. Vertical scales differ between tracks.")
 xl<-c(61.290331,62.290331);fx<-function(v)map(v/1e6,xl[1],xl[2],.145,.935)
 cols<-c("#ACBAC6","#6D99B2","#55A5A0","#D9905C","#A94220");reg[,cl:=cols[1+findInterval(fifelse(is.na(r2),-1,r2),c(0,.2,.5,.8))]]
 xleg<-seq(.425,.915,length.out=5);for(i in 1:5){dot(xleg[i]-.014,.796,cols[i],2.5);txt(xleg[i],.796,c("No LD","< 0.2","0.2-0.5","0.5-0.8",">= 0.8")[i],9)}
 txt(.055,.796,"EUR LD with rs102275 (r-squared)",10,bold=TRUE)
 track<-function(val,bot,top,axismax,breaks,cap,lead){
  yf<-function(v)map(v,0,axismax,bot,top)
  for(t in breaks){seg(.145,yf(t),.935,yf(t));txt(.133,yf(t),t,9,slate,just="right")}
  txt(.054,(bot+top)/2,cap,10,just="center",rot=90)
  ii<-order(reg$r2,na.last=FALSE);dot(fx(reg$pos38[ii]),yf(-log10(reg[[val]][ii])),reg$cl[ii],1.25)
  k<-which(reg$id==lead);dot(fx(reg$pos38[k]),yf(-log10(reg[[val]][k])),ink,3.4,18)
  labx<-fx(reg$pos38[k])+.020;txt(labx,yf(-log10(reg[[val]][k]))+.006,lead,9,ink,bold=TRUE)
 }
 track("px",.552,.744,97,c(0,30,60,90),"CLSA  -log10(p)","rs102275")
 track("py",.307,.505,5,c(0,1,2,3,4,5),"UKB CSI  -log10(p)","rs2924439")
 for(v in seq(61.3,62.2,.1))txt(fx(v*1e6),.277,sprintf("%.1f",v),8,slate,just="center")
 txt(.544,.240,"Chromosome 11 position (Mb, GRCh38)",10,just="center")
 seg(fx(61799627),.191,fx(61817003),.191,blue,4);txt(fx(61799627)-.010,.19,"FADS1  (-)",10,blue,just="right")
 seg(fx(61816203),.165,fx(61867354),.165,teal,4);txt(fx(61867354)+.010,.165,"FADS2  (+)",10,teal)
 footer("The shared-variant posterior was 34.0%. The regional OCT lead had p = 5.40e-5, and SuSiE found no OCT credible set.","LD comes from 503 European reference individuals. The two selected gene spans use NCBI GRCh38.p14 coordinates.")
}
network <- function(){
 header("How the cohorts connect to the eye outcomes","Lines show which datasets entered the analysis. Counts beside each outcome give Holm-positive tests / tests run.")
 xd<-.077; yd<-seq(.743,.332,length.out=5);xm<-.501;ym<-.547;xo<-.725;yo<-c(.718,.547,.376)
 for(i in 1:5)seg(.260,yd[i],xm-.049,ym,light,2)
 for(i in 1:3)seg(xm+.047,ym,xo-.012,yo[i],if(i==3)teal else light,if(i==3)3 else 2)
 nms<-c("Qiang UK Biobank","Finnish METSIM","Canadian CLSA","Cadby lipidomics","Finnish GeneRISK")
 for(i in 1:5){dot(xd,yd[i],if(i==1)blue else teal,3.7);txt(xd+.018,yd[i]+.007,nms[i],12,bold=TRUE);txt(xd+.018,yd[i]-.025,c("313 metabolic measures","4 molecular lipids","2 molecular lipids","2 molecular lipids","1 molecular lipid")[i],9,slate)}
 grid.circle(xm,ym,r=unit(.065,"snpc"),gp=gpar(fill=ink,col=NA));txt(xm,ym+.012,"9,338",14,"white",TRUE,"center");txt(xm,ym-.019,"MR tests",8,"white",just="center")
 for(i in 1:3){dot(xo,yo[i],if(i==3)teal else blue,3.7);txt(xo+.018,yo[i]+.013,c("UKB fundus","UKB OCT","FinnGen AMD")[i],14,bold=TRUE);txt(xo+.018,yo[i]-.025,c("0 / 5,474   (17 traits)","0 / 2,898   (9 measures)","46 / 966   (3 endpoints)")[i],10,if(i==3)teal else slate)}
 txt(.075,.194,"43",18,blue,TRUE);txt(.116,.194,"Qiang-to-AMD hits",11);txt(.338,.194,"3",18,teal,TRUE);txt(.368,.194,"METSIM-to-AMD hits",11);txt(.624,.194,"32 / 46",18,teal,TRUE);txt(.727,.194,"index regions with PP4 >= 0.80",10)
 footer("All five sources were tested against every eye outcome group. The 46 positive tests include repeated lipid fractions and related AMD endpoints.","The 32 shared-signal results cluster in two regions on chromosomes 15 and 16. A line represents an analysis, not participant linkage.")
}
hits <- function(){
 header("Lipid and metabolite associations with AMD","The 24 trait-by-cohort exposures with at least one Holm-positive result. Each cell represents one endpoint.")
 f<-fwd[grepl("AMD",outcome)]; tt<-unique(f[holm_all<.05,.(cohort,trait)]);setorder(tt,cohort,trait)
 co<-o("corrected_hit_index_colocalization")[p12==1e-5]
 f<-merge(f,co[,.(cohort,trait,outcome,h4=PP.H4.abf)],by=c("cohort","trait","outcome"),all.x=TRUE)
 draw<-function(rows,x0){x<-x0+c(.23,.30,.37);for(j in 1:3)txt(x[j],.777,c("Overall","Dry","Wet")[j],10,bold=TRUE,just="center")
  for(i in seq_len(nrow(rows))){y<-.725-(i-1)*.045;z<-f[trait==rows$trait[i] & cohort==rows$cohort[i]][match(c("H7_AMD","DRY_AMD","WET_AMD"),outcome)]
   nm<-if(rows$cohort[i]=="METSIM")"GPE (16:0/22:6)*" else rows$trait[i];txt(x0,y,nm,10,bold=rows$cohort[i]=="METSIM")
   for(j in 1:3){sig<-z$holm_all[j]<.05;v<-z$beta[j];cc<-if(!sig)pale else if(v<0)teal else gold;rect(x[j],y,.061,.037,cc)
     if(sig && z$h4[j]>=.8)txt(x[j],y,"S",10,"white",TRUE,"center")}
  }}
 draw(tt[1:12],.060);draw(tt[13:24],.545)
 footer("Teal = inverse, amber = positive, grey = did not pass Holm. S = index-region shared posterior >= 80%.","* METSIM molecular species. All other labels are Qiang UK Biobank NMR measures. Colocalization was assessed only for corrected hits.")
}
molecules <- function(){
 header("From rs102275 to a protein hypothesis","The observed variant associations and the known enzyme reaction answer different questions.")
 txt(.055,.782,"Evidence",12,bold=TRUE);txt(.361,.782,"Biological connection",12,bold=TRUE);txt(.693,.782,"Basis",12,bold=TRUE)
 lines<-list(
 c("rs102275","Canadian lipid GWAS","Plasma arachidonate","Canadian lead, p = 1.37e-90","Measured variant association","CLSA summary statistics"),
 c("rs102275","Purified immune cells","FADS2 gene expression","Reported across five immune cell types","Published eQTL","Peters et al., PLoS Genetics, Fig. 6B"),
 c("FADS1 protein","Delta-5 desaturase","DGLA to arachidonate","An enzyme-catalysed reaction","Reviewed protein function","UniProt O60427"),
 c("Arachidonate / CSI","Canadian lipid and UKB OCT GWAS","Shared regional variant?","FADS shared posterior = 34.0%","Colocalization remains unresolved","No UKB CSI credible set"))
 for(i in 1:4){y<-.693-(i-1)*.135;cl<-c(blue,teal,slate,gold)[i];u<-lines[[i]]
  seg(.055,y-.065,.945,y-.065);dot(.066,y,cl,3.4);txt(.081,y+.006,u[1],13,bold=TRUE);txt(.082,y-.027,u[2],9.5,slate)
  seg(.267,y,.339,y,cl,1.5,if(i==4)2 else 1);txt(.361,y+.006,u[3],13,bold=TRUE);txt(.362,y-.027,u[4],9.5,slate)
  txt(.693,y+.006,u[5],11,cl,bold=TRUE);txt(.694,y-.027,u[6],9.5,slate)
 }
 footer("sc-eQTLGen and ocular eQTL resources can test cell-specific regulation. Ensembl links a variant to its genomic context.","Protein abundance would require a measured protein and a suitable cis-pQTL. This project has no FADS protein-to-eye estimate.")
}
pages<-list("01_forest"=forest,"02_snp_strength"=snps,"03_fads_region"=regional,"04_cohort_network"=network,"05_amd_associations"=hits,"06_gene_protein"=molecules)
pdf("outputs/retinal_evidence_figures.pdf",width=12,height=7.3,useDingbats=FALSE)
for(fn in pages){grid.newpage();fn()};dev.off()
for(n in names(pages)){png(file.path(out,paste0(n,".png")),width=12,height=7.3,units="in",res=170,type="cairo");grid.newpage();pages[[n]]();dev.off()}
