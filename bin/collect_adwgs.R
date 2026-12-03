#!/usr/bin/env Rscript
# Union of ActiveDriverWGS blocks; BH within each element family over the full family.
# Args: dir_with_block_tsvs dir_with_block_ids universe.tsv
suppressPackageStartupMessages({library(ActiveDriverWGS);library(data.table)})
a <- commandArgs(TRUE)
tests <- rbindlist(lapply(list.files(a[1],pattern='\\.tsv$',full.names=TRUE),fread),use.names=TRUE,fill=TRUE)
ids <- unlist(lapply(list.files(a[2],pattern='\\.ids$',full.names=TRUE),readLines))
uni <- fread(a[3])
stopifnot(!anyDuplicated(tests$id),!anyDuplicated(ids),setequal(tests$id,ids),setequal(ids,uni$id))
fit <- tests[fitted==TRUE]
fixed <- as.data.table(ActiveDriverWGS:::.fix_all_results(as.data.frame(fit)))   # pinned P=0 floor etc.
stopifnot(nrow(fixed)==nrow(fit))
all <- rbind(fixed,tests[fitted==FALSE],fill=TRUE)
all[is.na(pp_element),pp_element:=1]
all <- merge(uni,all,by='id')
all[,q_adwgs:=p.adjust(pp_element,'BH'),by=family]
setorder(all,family,pp_element)
fwrite(all,'adwgs_all.tsv',sep='\t')
print(all[,.(elements=.N,fitted=sum(fitted),q_lt_0.1=sum(q_adwgs<.1 & element_enriched %in% TRUE)),by=family])
