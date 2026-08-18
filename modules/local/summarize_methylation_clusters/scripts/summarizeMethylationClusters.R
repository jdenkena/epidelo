#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(optparse)
    library(GenomicRanges)
    library(data.table)
})

# ------------------------------------------------------------
# Command-line arguments
# ------------------------------------------------------------
option_list <- list(

    make_option(
        c("-r", "--regions"),
        type = "character",
        help = "BED file containing RVMs (3 columns: chromosome, start, end) [required]"
    ),

    make_option(
        "--variants",
        type = "character",
        help = "Concatenated RVM-tagged nPhase variants TSV [required]"
    ),

    make_option(
        "--phased",
        type = "character",
        help = "Concatenated RVM-tagged nPhase phasedDataSimple TSV [required]"
    ),

    make_option(
        "--reads",
        type = "character",
        help = "Concatenated RVM-tagged nPhase clusterReadNames TSV [required]"
    ),

    make_option(
        c("-o", "--output-dir"),
        type = "character",
        default = ".",
        dest = "output_dir",
        help = "Output directory [default: current directory]"
    )
)

parser <- OptionParser(
    usage = "%prog [options]",
    option_list = option_list,
    description = "Summarize nPhase differential/multi-cluster regions"
)

opt <- parse_args(parser)


# ------------------------------------------------------------
# Validate arguments
# ------------------------------------------------------------

required_args <- c(
    "regions",
    "variants",
    "phased",
    "reads"
)

missing_args <- required_args[
    vapply(required_args, function(x) {
        is.null(opt[[x]]) || opt[[x]] == ""
    }, logical(1))
]
if (length(missing_args) > 0) {
    print_help(parser)
    stop(
        "Missing required argument(s): ",
        paste(missing_args, collapse = ", "),
        call. = FALSE
    )
}

input_files <- c(
    regions = opt$regions,
    variants = opt$variants,
    phased = opt$phased,
    reads = opt$reads
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
    stop(
        "Input file(s) do not exist: ",
        paste(missing_files, collapse = ", "),
        call. = FALSE
    )
}

if (!dir.exists(opt$output_dir)) {
    dir.create(
        opt$output_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )
}

# ------------------------------------------------------------
# Summarize deconvoluted regions
# ------------------------------------------------------------
summarizeDRs = function(regionsFile, variantsFile, phasedFile, readsFile){

    # --------------------------------------------------------
    # Read RVMs
    # --------------------------------------------------------

    regions <- fread(
        regionsFile, col.names = c("seqnames", "start", "end"),
        select = 1:3, header = FALSE
    )

    if (nrow(regions) == 0) {
        stop(
            "Regions BED file is empty.",
            call. = FALSE
        )
    }

    regions <- GRanges(regions)

    regions$idx <- paste0(
        seqnames(regions),
        "_",
        start(regions),
        "_",
        end(regions)
    )
	
    # --------------------------------------------------------
    # Read concatenated RVM-tagged nPhase output once
    # --------------------------------------------------------

    phasedAll <- fread(phasedFile, header = FALSE, select = 1:5,
        col.names = c("cluster", "start", "end", "seqnames", "idx")
    )
    readsAll <- fread(readsFile, header = FALSE, select = 1:2, 
        col.names = c("clusterName","readName")
    )
    variantsAll <- fread(variantsFile, header = FALSE, select = 1:4,
        col.names = c("cluster", "seqnames", "start", "consensus")
    )

    # Process methylation clusters
	grAll <- GRanges()
	grVariants <- GRanges()
	
	for(i in seq_along(regions)){
        rvm <- regions$idx[i]

        # TAG_RVM_TABLES prefixes cluster names as:
        #
        # <RVMID>_<chromosome>_<start>_<end>_<original cluster name>
        #
        # Using the prefix preserves the original association between
        # a cluster and the RVM from which it was generated.
        rvmPrefix <- paste0("_", rvm, "_")
        
        # Extract phased data belonging to this RVM

        tsv <- phasedAll[grep(rvmPrefix, cluster)]

        if (nrow(tsv) == 0) {
            next
        }

	  	# convert to GRanges and summarize by cluster ID
        collapsed <- tsv[,.(seqnames=unique(seqnames),start=min(start),end=max(end),cluster=unique(cluster)),by=idx]
		gr <- GRanges(seqnames = collapsed$seqnames, ranges = IRanges(start = collapsed$start, end = collapsed$end), idx = collapsed$idx)
		gr$cluster <- as.character(collapsed$cluster)
        gr <- gr[unique(findOverlaps(regions[i], gr)@to)]
		gr <- gr[grep("merged", gr$cluster)]

        if(length(gr) == 0){
            next
        }

		# Get read names per cluster
        rn <- readsAll[grep(rvmPrefix, clusterName)]
  		rn <- rn[which(rn$clusterName %in% gr$cluster),]
  		# number of reads per cluster
  		nReadsPerCluster <- as.data.frame(table(rn$clusterName))
  		if(nrow(nReadsPerCluster) > 0){
			nReadsPerCluster$Var1 <- as.character(nReadsPerCluster$Var1)
		    gr$nReads <- nReadsPerCluster$Freq[match(gr$cluster, nReadsPerCluster$Var1)]
  		}else{
  			next
  		}
  		
		grReduce <- reduce(gr)
		grReduce$nCluster <- countOverlaps(grReduce, gr)
		# Median / minimum number of reads per cluster
    	grDT <- as.data.table(gr)
    	grDT$idx <- findOverlaps(gr, grReduce)@to
    	nReadsPerCluster <- grDT[, .(seqnames=unique(seqnames),start=min(start),end=max(end),medianReads=ceiling(median(as.numeric(nReads))),minReads=min(as.numeric(nReads))), by=idx]
    	grReduce$minReadsPerCluster <- nReadsPerCluster$minReads
    	grReduce$medianReadsPerCluster <- nReadsPerCluster$medianReads
		
		## check the number of overlapping variants
		variantsDT <- variantsAll[grep(rvmPrefix, cluster)]
        if (nrow(variantsDT) > 0) {
            variants <- sort(GRanges(seqnames = variantsDT$seqnames, 
                                    ranges = IRanges(start = variantsDT$start, end = variantsDT$start),
                                    cluster = variantsDT$cluster))
            variants <- variants[grep("merged", variants$cluster)]
            variants <- variants[findOverlaps(variants, grReduce)@from]
            if (length(variants) > 0) {
                variantsU <- unique(variants)
                grVariants <- suppressWarnings(c(grVariants, variantsU))
                variantsU$number <- countOverlaps(variantsU, variants)
                variantsU$idx <- findOverlaps(variantsU, grReduce)@to
                variantsU <- as.data.table(variantsU)

                # median number of variants per region
                variantsPerRegion <- variantsU[, .(seqnames=unique(seqnames),start=min(start),end=max(end),number=ceiling(median(as.numeric(number))),minNumber=min(as.numeric(number)),maxNumber=max(as.numeric(number))), by=idx]
                grReduce$nCluster[variantsPerRegion$idx] <- variantsPerRegion$number
            }
        }
		##
		grAll <- suppressWarnings(c(grAll, grReduce))
	}
    grVariants$cluster <- NULL
	return(list(
        grMC = grAll, 
        grMCVariants = grVariants)
        )
}

# ------------------------------------------------------------
# Run
# ------------------------------------------------------------
message(
    "Reading concatenated RVM-tagged nPhase output..."
)

gr <- summarizeDRs(
    regionsFile = opt$regions,
    variantsFile = opt$variants,
    phasedFile = opt$phased,
    readsFile = opt$reads
)

grMC <- gr$grMC
grVariants <- gr$grMCVariants

message("Total summarized regions: ", length(grMC))

if (length(grMC) > 0) {
    message("Cluster distribution:")
    print(table(grMC$nCluster))
}

# Split multi-cluster / one-cluster regions
multi_regions <- grMC[which(grMC$nCluster > 1)]
one_regions <- grMC[which(grMC$nCluster == 1)]

multi_variants <- subsetByOverlaps(
    grVariants,
    grMC[which(grMC$nCluster > 1)]
)

one_variants <- subsetByOverlaps(
    grVariants,
    grMC[which(grMC$nCluster == 1)]
)

# ------------------------------------------------------------
# Write output
# ------------------------------------------------------------

fwrite(
    as.data.frame(multi_regions),
    file = file.path(
        opt$output_dir,
        "MultiClusterRegions.txt"
    ),
    sep = "\t",
    quote = FALSE,
    na = "NA"
)

fwrite(
    as.data.frame(one_regions),
    file = file.path(
        opt$output_dir,
        "OneClusterRegions.txt"
    ),
    sep = "\t",
    quote = FALSE,
    na = "NA"
)

fwrite(
    as.data.frame(multi_variants),
    file = file.path(
        opt$output_dir,
        "MultiClusterVariants.txt"
    ),
    sep = "\t",
    quote = FALSE,
    na = "NA"
)

fwrite(
    as.data.frame(one_variants),
    file = file.path(
        opt$output_dir,
        "OneClusterVariants.txt"
    ),
    sep = "\t",
    quote = FALSE,
    na = "NA"
)

message("Finished successfully.")