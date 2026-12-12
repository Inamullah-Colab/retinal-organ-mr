r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(data.table))
w <- "work/independent_oct"
x <- fread(file.path(w,"candidates.tsv"))
y <- fread(file.path(w,"dry.tsv"))
y <- y[,.(chr=get("#chrom"),pos38=pos,ref,alt,ids=rsids,by0=beta,sy=sebeta,fy0=af_alt)]
d <- merge(x,y,by=c("chr","pos38"))
d <- d[(ea==alt & oa==ref)|(ea==ref & oa==alt)]
d <- d[mapply(function(s,a) s %in% strsplit(a,"[,; ]+")[[1]],snp,ids)]
stopifnot(!anyDuplicated(d$snp),all(is.finite(d$sy)),all(d$sy>0))
d[, `:=`(by=ifelse(ea==alt,by0,-by0),fy=ifelse(ea==alt,fy0,1-fy0),F_LIFE=(bx/sx)^2)]
d[,use:=abs(fy-fref)<=.10]
previous <- fread("outputs/corrected_hit_snp_evidence.tsv")[trait=="GCL" & outcome=="DRY_AMD"]
j <- match(d$snp,previous$snp);sg <- ifelse(previous$ea[j]==d$ea,1,-1)
d[,uk_portal_eq:=previous$bx[j]*sg];d[,uk_portal_se:=previous$sx[j]]
stopifnot(all(abs(d$by[d$original_panel]-previous$by[j[d$original_panel]]*sg[d$original_panel])<1e-10))
fit <- function(d,group){
 den <- sum((d$bx/d$sy)^2); b <- sum(d$bx*d$by/d$sy^2)/den
 k <- nrow(d);q <- sum(((d$by-d$bx*b)/d$sy)^2);s <- sqrt(max(1,q/(k-1))/den)
 f <- (d$bx/d$sx)^2
 data.table(analysis=group,k=k,log_OR=b,se=s,OR=exp(b),lower_OR=exp(b-1.96*s),upper_OR=exp(b+1.96*s),
            p=2*pnorm(-abs(b/s)),Q_p=pchisq(q,k-1,lower.tail=FALSE),mean_F=mean(f),median_F=median(f),min_F=min(f),max_F=max(f),n_F_below_10=sum(f<10))
}
p <- d[original_panel & use];s <- d[published_panel & use]
# Hold the selected SNPs and FinnGen outcome fixed while exchanging UK and LIFE exposure effects.
uk <- copy(p);uk[, `:=`(bx=uk_portal_eq,sx=uk_portal_se)]
t <- rbind(fit(previous,"Original UKB OCT"),fit(uk,"UKB OCT on LIFE-matched SNPs"),fit(p,"LIFE-Adult on original-matched SNPs"),
 fit(s,"LIFE-Adult on LD-pruned published leads"))
loo <- rbindlist(lapply(p$snp,function(id)cbind(omitted=id,fit(p[snp!=id],"LIFE leave one out"))))
fwrite(t,"outputs/independent_gcl_dry_amd.tsv",sep="\t")
fwrite(d[,.(snp,chr,pos38,ea,oa,beta_LIFE=bx,se_LIFE=sx,p_LIFE=p_life,F_LIFE,Finngen_beta=by,Finngen_se=sy,Finngen_EAF=fy,reference_EAF=fref,
 original_matched=original_panel,published_panel,use)],"outputs/independent_gcl_snps.tsv",sep="\t")
fwrite(loo,"outputs/independent_gcl_leave_one_out.tsv",sep="\t")
print(t);print(d[,.N,by=.(original_panel,published_panel,use)]);print(loo[,.(min_p=min(p),max_p=max(p),min_OR=min(OR),max_OR=max(OR))])
