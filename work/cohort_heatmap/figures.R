# Figures are drawn from the assembled comparison cells so missing cohort coverage remains visible.
library(grid)
w <- "work/cohort_heatmap"
out <- "outputs"
cells <- read.delim(file.path(w,"cells.tsv"))
pair <- read.delim(file.path(out,"retinal_cohort_replication.tsv"))
pair$ok <- pair$nominal_both_same_sign=="True"
source("work/retina_panel/trait_labels.R")
fs <- head(names(label),26)
labs <- unname(label[fs]);labs[fs=="ratio_CRAE_CRVE"]<-"Arteriolar-to-venular equivalent ratio"
labs[fs=="OPL"]<-"Outer plexiform + outer nuclear layers"
ink<-"#142F43";grey<-"#536978";none<-"#ECF1F3";nom<-"#B8DDE5";strong<-"#005B65";missing<-"#F4EADD";amber<-"#836237";same<-"#24698B"
t <- function(x,y,s,size=11,col=ink,bold=FALSE,just="left")grid.text(s,x,y,just=just,gp=gpar(fontsize=size,fontface=if(bold)2 else 1,col=col,fontfamily="sans",lineheight=.96))
l <- function(x,y,X,Y,col="#CDDAE0",lw=1)grid.segments(x,y,X,Y,gp=gpar(col=col,lwd=lw))
box <- function(x,y,wd,ht,color)grid.rect(x,y,wd,ht,gp=gpar(fill=color,col=NA))
headings <- function(s,sub){t(.026,.957,s,23,bold=TRUE);t(.027,.919,sub,11.3,grey)}
yy<- .76-(seq_along(fs)-1)*.02245-ifelse(seq_along(fs)>17,.026,0)
draw_labels<-function(){t(.026,.790,"FUNDUS",9,grey,TRUE);t(.026,yy[18]+.026,"OCT",9,grey,TRUE)
 for(j in seq_along(fs))t(.026,yy[j],labs[j],10)
}
rects<-function(x,y,width,fill,code,cl=ink){box(x,y,width,.0202,fill);if(nzchar(code))t(x,y,code,9.4,cl,TRUE,"center")}
swatch<-function(x,y,fill,code,txt,cl=ink){rects(x,y,.026,fill,code,cl);t(x+.019,y,txt,9.8)}
layoutcols<-function(groups,left,right,gap){n<-sum(groups);wid<-(right-left-(length(groups)-1)*gap)/n
 xs<-numeric();lo<-hi<-numeric();a<-left
 for(k in seq_along(groups)){lo[k]<-a;xs<-c(xs,a+(seq_len(groups[k])-.5)*wid);hi[k]<-a+groups[k]*wid;a<-hi[k]+gap}
 list(xs=xs,lo=lo,hi=hi,width=wid)}
note<-function(y,s)t(.027,y,s,9.8,grey)
primary<-function(){
 headings("Retinal features across lipid and AMD cohorts","Each cell counts associated measures for one retinal feature. The imaging cohort is named above each set of columns.")
 ar<-layoutcols(c(5,5,3,5,3),.272,.982,.012);x<-ar$xs
 headers<-c("Lipids to eye","Eye to lipids","Eye to AMD","Eye to lipids","Eye to AMD")
 ext<-c(rep(c("CLSA","METSIM","GeneRISK","Cadby","Qiang"),2),c("All","Dry","Wet"),c("CLSA","METSIM","GeneRISK","Cadby","Qiang"),c("All","Dry","Wet"))
 for(k in 1:5){a<-ar$lo[k];b<-ar$hi[k];t((a+b)/2,.845,headers[k],11,bold=TRUE,just="center");l(a,.831,b,.831)}
 box((ar$lo[1]+ar$hi[3])/2,.879,ar$hi[3]-ar$lo[1],.026,"#DFEBF2");t((ar$lo[1]+ar$hi[3])/2,.879,"UK BIOBANK IMAGING",11,ink,TRUE,"center")
 box((ar$lo[4]+ar$hi[5])/2,.879,ar$hi[5]-ar$lo[4],.026,"#DCEEE6");t((ar$lo[4]+ar$hi[5])/2,.879,"GERMAN LIFE-ADULT IMAGING",11,ink,TRUE,"center")
 for(i in seq_along(x))t(x[i],.806,ext[i],8.4,grey,TRUE,"center")
 draw_labels()
 for(i in seq_along(x))for(j in seq_along(fs)){
  d<-cells[cells$feature_id==fs[j]&cells$column==sprintf("c%02d",i-1),];stopifnot(nrow(d)==1)
  if(d$tested==0)rects(x[i],yy[j],ar$width*.95,missing,"/",amber)
  else if(d$holm>0)rects(x[i],yy[j],ar$width*.95,strong,paste0(d$holm,"*"),"white")
  else if(d$nominal>0)rects(x[i],yy[j],ar$width*.95,nom,as.character(d$nominal))
  else rects(x[i],yy[j],ar$width*.95,none,"0","#6C7E87")
 }
 swatch(.040,.132,strong,"n*","Number passing Holm correction","white");swatch(.295,.132,nom,"n","Number with nominal p < 0.05 only")
 swatch(.586,.132,none,"0","Tested, none nominal");swatch(.803,.132,missing,"/","Unavailable in LIFE",amber)
 note(.092,"Lipid panel sizes: CLSA 2, METSIM 4, GeneRISK 1, Cadby 2, Qiang UK Biobank 237 lipid-related NMR measures. Larger panels have more chances for nominal hits.")
 note(.064,"AMD columns use the same FinnGen R13 endpoints. Each AMD cell is one test. Qiang and UKB imaging may share participants.")
 note(.036,"Lipid-to-eye models use UKB imaging only. LIFE supplies selected OCT exposure effects. Independent choroidal OCT effects for the four arachidonate SNPs were unavailable.")
 note(.013,"For the LIFE retinal pigment epithelium measure and dry AMD, omitting rs10737680 changed the nominal p-value from 9.06 x 10^-7 to 0.568.")
}
replication<-function(){
 headings("Which signals recur when a cohort changes?","A coloured cell requires the same named measure, retinal feature and MR direction, with matching signs and p < 0.05 in both analyses.")
 ar<-layoutcols(c(2,2,5,3),.275,.982,.018);x<-ar$xs
 hd<-c("Lipids to eye","Eye to lipids","Eye to lipids","Eye to AMD")
 for(k in 1:4){a<-ar$lo[k];b<-ar$hi[k];t((a+b)/2,.842,hd[k],11,bold=TRUE,just="center");l(a,.828,b,.828)}
 for(k in 1:2){a<-ar$lo[if(k==1)1 else 3];b<-ar$hi[if(k==1)2 else 4];box((a+b)/2,.876,b-a,.028,if(k==1)"#DFEBF2" else "#DCEEE6");t((a+b)/2,.876,if(k==1)"CLSA vs METSIM  /  shared UKB eyes" else "UKB vs LIFE-Adult eyes  /  shared outcome GWAS",10,bold=TRUE,just="center")}
 labs2<-c("AA","GPC","AA","GPC","CLSA","METSIM","GeneRISK","Cadby","Qiang","All","Dry","Wet")
 for(i in seq_along(x))t(x[i],.804,labs2[i],9,grey,TRUE,"center")
 draw_labels()
 for(i in seq_along(x))for(j in seq_along(fs)){
  d<-pair[pair$feature_id==fs[j],]
  if(i<=4){d<-d[startsWith(d$comparison,"Lipid cohorts") & d$eye_A=="UKB" & d$direction==(if(i<=2)"Lipid to eye" else "Eye to lipid") &
      startsWith(d$measure,if(i%%2==1)"arachidonate" else "1-stearoyl"),]
  }else{d<-d[startsWith(d$comparison,"Eye cohorts"),]
   if(i<=9)d<-d[d$direction=="Eye to lipid" & d$partner_A==c("CLSA","METSIM","GeneRISK","Cadby","Qiang UKB")[i-4],]
   else d<-d[d$direction=="Eye to AMD" & d$measure==c("H7_AMD","DRY_AMD","WET_AMD")[i-9],]
  }
  n<-sum(d$ok)
  code<-if(!nrow(d))"/" else if(!n)"0" else if(nrow(d)==1)if(d$beta_A>0)"+" else "-" else as.character(n)
  rects(x[i],yy[j],ar$width*.95,if(!nrow(d))missing else if(n)same else none,code,if(n)"white" else if(nrow(d))grey else amber)
 }
 swatch(.04,.133,same,"+ / -","Both nominal, same sign","white");swatch(.314,.133,same,"n","Number agreeing in a lipid panel","white")
 swatch(.625,.133,none,"0","No nominal agreement");swatch(.835,.133,missing,"/","Unavailable",amber)
 note(.093,"AA = arachidonate (20:4n6). GPC = 1-stearoyl-2-arachidonoyl-GPC (18:0/20:4). These are the two exact molecular lipids available in both CLSA and METSIM.")
 note(.064,"No exact comparison passed Holm correction in both analyses. Nominal agreement can arise by chance, particularly across the 237 Qiang measures.")
 note(.036,"Every comparison reuses one side of the MR. An entirely independent replication would require both a new imaging sample and a new sample for the same lipid or AMD endpoint.")
}
pdf(file.path(out,"retinal_cross_cohort_heatmaps.pdf"),width=17,height=11.6,useDingbats=FALSE)
for(fn in list(primary,replication)){grid.newpage();fn()};dev.off()
for(n in c("cohort","replication")){
 png(file.path(out,if(n=="cohort")"retinal_cross_cohort_heatmap.png" else "retinal_replication_heatmap.png"),width=17,height=11.6,units="in",res=145,type="cairo")
 grid.newpage();if(n=="cohort")primary() else replication();dev.off()
}
