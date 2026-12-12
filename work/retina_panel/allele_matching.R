key <- function(chr,pos,ea,oa) paste(chr,pos,pmin(ea,oa),pmax(ea,oa),sep=":")
aligned <- function(t,x) {
  target <- with(t,key(chr,pos38,ea,oa))
  raw <- with(x,key(chromosome,base_pair_location,effect_allele,other_allele))
  idx <- match(target,raw)
  # Allele order is ignored in the lookup key. Repeated coordinates and allele pairs
  # cannot identify a unique source record; orient the retained effects after matching.
  idx[target %in% raw[duplicated(raw)]] <- NA_integer_
  x <- x[idx]
  sign <- ifelse(x$effect_allele==t$ea,1,-1)
  good_id <- is.na(x$variant_id) | x$variant_id %in% c("",".","NA") | x$variant_id==t$snp
  data.table(b=ifelse(good_id,sign*x$beta,NA_real_),se=x$standard_error,
             f=ifelse(sign==1,x$effect_allele_frequency,1-x$effect_allele_frequency))
}
# The fundus release codes effects on A2. OCT and FinnGen are read with ALT as the effect allele.
readout <- function(path,group) {
  x <- fread(path)
  if(group=="fundus") return(x[,.(chr,pos,ea_y=A2,oa_y=A1,
                  b=beta,s=se,f=af,snp_y=rsid,info,n=N)])
  if(group=="oct") return(x[,.(chr,pos,ea_y=alt,oa_y=ref,
                  b=beta,s=se,f=eaf,snp_y=NA_character_,info=NA_real_,n)])
  x[,.(chr=get("#chrom"),pos,ea_y=alt,oa_y=ref,b=beta,s=sebeta,
       f=af_alt,snp_y=rsids,info=NA_real_,n=NA_real_)]
}
