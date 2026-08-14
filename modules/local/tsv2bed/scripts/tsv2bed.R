#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
# convert tsv file to bed file compatible with IGV
path = args[1]
bedPath = paste0(substr(path, 1, nchar(path)-3), "bed")
if(grepl("variants", path)){
  tsv = read.table(path)
  bed = data.frame(chrom = tsv$V2, chromStart = (tsv$V3-1), chromEnd = (tsv$V3-1), name = tsv$V1, score = tsv$V4, strand = rep("*", nrow(tsv)), thickStart = (tsv$V3-1), thickEnd=(tsv$V3-1), itemRgb = rep("255,0,0", nrow(tsv)))
  write.table(bed, file = bedPath, quote = F, row.names = F, col.names = F)
}else if(grepl("phasedDataSimple", path)){
  tsv = read.table(path)
  bed = data.frame(chrom = tsv$V4, chromStart = (tsv$V2-1), chromEnd = (tsv$V3-1), name = tsv$V1, score = rep(0, nrow(tsv)), strand = rep("*", nrow(tsv)), thickStart = (tsv$V2-1), thickEnd=(tsv$V3-1), itemRgb = rep("255,0,0", nrow(tsv)))
  write.table(bed, file = bedPath, quote = F, row.names = F, col.names = F)
}

message("Written bed file to ", bedPath)
