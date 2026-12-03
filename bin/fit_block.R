#!/usr/bin/env Rscript
# ActiveDriverWGS 1.2.1 element test for one block of elements on one chromosome
# (vendored from pdac-activedriverwgs-nf 933147d; unmutated elements are not fitted and are
# returned with P = 1, fitted = FALSE).
suppressPackageStartupMessages({library(ActiveDriverWGS);library(BSgenome.Hsapiens.UCSC.hg38);library(GenomicRanges);library(data.table);library(jsonlite)})
setDTthreads(1)
source(Sys.which('validate_observed_counts.R'))
stopifnot(as.character(packageVersion('ActiveDriverWGS'))=='1.2.1',as.character(packageVersion('BSgenome.Hsapiens.UCSC.hg38'))=='1.4.4')
args <- commandArgs(TRUE);mut <- readRDS(args[1]);el <- fread(args[2]);ids <- readLines(args[3]);label <- args[4]
window <- if (length(args)>=5) as.integer(args[5]) else 50000L   # 50 kb SNV/indel; 500 kb SV breakpoints
stopifnot(length(ids)>0L,!anyDuplicated(ids),all(ids %in% el$id),length(unique(el$chr))==1L,
          nrow(mut)==0L || setequal(unique(mut$chr),unique(el$chr)))
g <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
if (nrow(mut)==0L) {   # e.g. a chromosome with no SV breakpoints in this set
  result <- data.table(id=ids,pp_element=1,element_muts_obs=0L,element_muts_exp=NA_real_,element_enriched=FALSE,
                       mutated_donors=0L,native_indel_boundary_excess=0L,fitted=FALSE)
  fwrite(result,paste0(label,'.tsv'),sep='\t')
  write_json(list(block=label,rows=nrow(result),fitted=0L,window=window,donors_on_chromosome=0L),
             paste0(label,'.qc.json'),auto_unbox=TRUE,pretty=TRUE)
  quit(save='no')
}
mut <- format_muts(mut,this_genome=g,filter_hyper_MB=30)
mg <- GRanges(mut$chr,IRanges(mut$pos1,mut$pos2),mcols=mut[,c('patient','tag')])
eg <- GRanges(el$chr,IRanges(el$start+1L,el$end),mcols=el$id)
parts <- split(eg,eg$mcols)
started <- proc.time()[3]
results <- lapply(ids,function(id) {
  element <- parts[[id]]
  donors <- length(unique(mg$mcols.patient[queryHits(findOverlaps(mg,element,ignore.strand=TRUE))]))
  if(donors==0L) return(data.frame(id=id,pp_element=1,element_muts_obs=0L,element_muts_exp=NA_real_,
                                   element_enriched=FALSE,mutated_donors=0L,native_indel_boundary_excess=0L,fitted=FALSE))
  # Official ADWGS_test with one complete element and all chromosome mutations.
  r <- ADWGS_test(id,element,GRanges(),mg,window,g,FALSE)
  stopifnot(!is.na(r$element_muts_obs))
  excess <- r$element_muts_obs-donors
  if(excess!=0L) {
    expected_native <- native_indel_observed_count(element,mg,g,window)
    if(excess<0L || r$element_muts_obs!=expected_native)
      stop(sprintf('Unexplained native observed count: id=%s native=%s donors=%s reconstructed=%s',
                   id,r$element_muts_obs,donors,expected_native))
  }
  r$mutated_donors <- donors
  r$native_indel_boundary_excess <- excess
  r$fitted <- TRUE
  r
})
result <- rbindlist(results,use.names=TRUE,fill=TRUE)
stopifnot(nrow(result)==length(ids),setequal(result$id,ids),!anyDuplicated(result$id))
fwrite(result,paste0(label,'.tsv'),sep='\t')
write_json(list(block=label,rows=nrow(result),fitted=sum(result$fitted),window=window,elapsed_seconds=proc.time()[3]-started,
                donors_on_chromosome=length(unique(mut$patient)),
                native_indel_boundary_exceptions=result$id[result$native_indel_boundary_excess>0L],
                engine_version=as.character(packageVersion('ActiveDriverWGS'))),
           paste0(label,'.qc.json'),auto_unbox=TRUE,pretty=TRUE)
