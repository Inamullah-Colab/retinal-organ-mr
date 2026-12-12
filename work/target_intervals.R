# Report all lifted segments for each retained window so splits between genome builds can be inspected.
args <- commandArgs(TRUE)
.libPaths(c(file.path(args[1], "tools/R_setup/library"), .libPaths()))
suppressPackageStartupMessages(library(rtracklayer))
w <- read.delim("work/retained_coloc/windows.tsv")
gr <- GRanges(as.character(w$chr), IRanges(w$start37,w$end37), strand="+")
ch <- import.chain(file.path(args[1],"tools/genome_chains/GRCh37_to_GRCh38.chain"))
mapped <- liftOver(gr,ch)
for(i in seq_along(mapped)) {
 m <- mapped[[i]]
 print(data.frame(snp=w$snp[i], chr=unique(as.character(seqnames(m))), min38=min(start(m)), max38=max(end(m)), segments=length(m)))
}
