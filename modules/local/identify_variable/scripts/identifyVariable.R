#!/usr/bin/env Rscript

suppressPackageStartupMessages(library("optparse"))

option_list <- list(
    make_option(c("-i", "--input"), type = "character",
                help = "Modified-bases input file [required], should be a 0-based bedMethyl format"),
    make_option(c("-o", "--outdir"), type = "character",
                help = "Output directory [required]"),
    make_option("--max-dist-file", type = "character",
                dest = "max_dist_file",
                help = "File containing maximum distance per chromosome [required]"),
    make_option("--min-meth", type = "double",
                dest = "min_meth",
                default = 0.25, 
                help = "Minimum methylation ratio [default: 0.75]"),
    make_option("--max-meth", type = "double",
                dest = "max_meth",
                default = 0.75,
                help = "Maximum methylation ratio [default: 0.75]"),
    make_option("--min-cov", type = "double",
                dest = "min_cov",
                default = 10,
                help = "Minimum coverage [default: 10]"),
    make_option(c("-r", "--reference"), type = "character", default = NULL,
                help = paste(
                    "Reference genome FASTA file.",
                    "Required only when --exclude-context is supplied"
                )),
    make_option(c("-n", "--out-name"), type = "character",
                dest = "out_name",
                help = "Name used in output filenames [required]"),
    make_option("--mix", type = "character", default = NULL,
                help = paste(
                    "Optional tab-separated bedMethyl files to add",
                    "to the in silico mixture"
                )),
    make_option("--exclude", type = "character", default = NULL,
                help = paste(
                    "Optional tab-separated BED file(s) containing genomic",
                    "positions or regions to exclude"
                )),
    make_option(c("--exclude-context"),
                type = "character", default = NULL,
                dest = "exclude_context",
                help = paste(
                    "Optional comma-separated cytosine context(s) to exclude.",
                    "Requires --reference"
                )),
    make_option("--roi", type = "character", default = NULL,
                help = "Optional BED file containing regions of interest"),
    make_option(c("--standard-chromosomes"),
                type = "logical", default = TRUE,
                dest = "standard_chromosomes",
                help = paste(
                    "Restrict all inputs and outputs to chromosomes 1-22, X and Y",
                    "[default: %default]"
                ))
)

parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
opt <- parse_args(parser)

required_options <- c(
    "input", "outdir", "max_dist_file", "out_name"
)
missing_options <- required_options[vapply(
    required_options,
    function(x) is.null(opt[[x]]) || length(opt[[x]]) == 0 || is.na(opt[[x]]),
    logical(1)
)]

if (length(missing_options) > 0) {
    print_help(parser)
    stop(
        "Missing required option(s): ",
        paste(gsub("_", "-", missing_options), collapse = ", "),
        call. = FALSE
    )
}

modified_bases_file <- opt$input
outdir <- opt$outdir
maxDistFile <- opt$max_dist_file
minMeth <- opt$min_meth
maxMeth <- opt$max_meth
minCov <- opt$min_cov
refGenome <- opt$reference
outName <- opt$out_name
ROI <- opt$roi
standardChromosomes <- isTRUE(opt$standard_chromosomes)

split_comma_separated <- function(x) {
    if (is.null(x) || !nzchar(x)) {
        return(NULL)
    }
    values <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
    values[nzchar(values)]
}

mix <- split_comma_separated(opt$mix)
exclude <- split_comma_separated(opt$exclude)
excludeContext <- split_comma_separated(opt$exclude_context)

if (!is.null(excludeContext) && (is.null(refGenome) || !nzchar(refGenome))) {
    print_help(parser)
    stop("--reference is required when --exclude-context is supplied", call. = FALSE)
}

files_to_check <- c(modified_bases_file, maxDistFile, mix, exclude, ROI)
files_to_check <- files_to_check[!is.na(files_to_check) & nzchar(files_to_check)]
missing_files <- files_to_check[!file.exists(files_to_check)]
if (length(missing_files) > 0) {
    stop("Input file(s) not found: ", paste(unique(missing_files), collapse = ", "),
         call. = FALSE)
}

if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
}
if (!grepl("/$", outdir)) {
    outdir <- paste0(outdir, "/")
}

suppressPackageStartupMessages({
    library("GenomicRanges")
    library("data.table")
    library("methimpute")
    library("GenomeInfoDb")
})

has_chr_prefix <- function(x) {
    x <- as.character(x)
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) == 0) {
        stop("Could not determine chromosome naming style from an empty input",
             call. = FALSE)
    }
    mean(grepl("^chr", x, ignore.case = FALSE)) >= 0.5
}

normalize_chromosomes <- function(x, use_chr_prefix) {
    x <- as.character(x)
    core <- sub("^chr", "", x, ignore.case = TRUE)
    if (use_chr_prefix) paste0("chr", core) else core
}

filter_standard <- function(x, use_chr_prefix, standard_core) {
    if (!standardChromosomes) {
        return(rep(TRUE, length(x)))
    }
    allowed <- if (use_chr_prefix) paste0("chr", standard_core) else standard_core
    as.character(x) %in% allowed
}

normalize_granges <- function(gr, use_chr_prefix, standard_core) {
    seqnames(gr) <- normalize_chromosomes(seqnames(gr), use_chr_prefix)
    if (standardChromosomes) {
        gr <- gr[filter_standard(seqnames(gr), use_chr_prefix, standard_core)]
    }
    gr
}

message("Searching for variable positions in ", modified_bases_file, " ...")
# Load input bedmethyl file from modkit or megalodon, should be 0-based
nano_dt <- fread(modified_bases_file, stringsAsFactors = FALSE)
if (ncol(nano_dt) < 11L) {
    stop("The modified-bases input must contain at least 11 columns", call. = FALSE)
}

uniqueChr <- nano_dt$V1
uniqueGR <- GRanges(paste0(uniqueChr, ":", 1))
standard <- standardChromosomes(uniqueGR)

if ( standardChromosomes ){
    inputUsesChr <- has_chr_prefix(standard)
}else{
    inputUsesChr <- has_chr_prefix(uniqueChr)
}

standard_core <- sub("^chr", "", standard, ignore.case = TRUE)

message(
    "Chromosome naming detected in primary input: ",
    if (inputUsesChr) "chr1-style" else "1-style"
)

if (standardChromosomes) {
    nano_dt <- nano_dt[filter_standard(V1, inputUsesChr, standard_core)]
    message("Restricting analysis to chromosomes 1-22, X and Y")
}
if (nrow(nano_dt) == 0L) {
    stop("No records remain in the primary input after chromosome filtering",
         call. = FALSE)
}

maxPos <- nano_dt[, .(maxPos = max(V3, na.rm = TRUE)), by = V1]
strand <- nano_dt$V6
if(any("." %in% strand)){
    strand[which(strand == ".")] <- "*"
}
nano <- GRanges(
    seqnames = nano_dt$V1,
    ranges = IRanges(start = nano_dt$V2, end = nano_dt$V2), # 0-based
    strand = strand,
    coverage = nano_dt$V5,
    ratio = nano_dt$V11 / 100
)
seqlengths(nano)[maxPos$V1] <- maxPos$maxPos

if (!is.null(mix)) {
    for (m in mix) {
        message("   ... adding ", m, " to the search")
        nanoM_dt <- fread(m, stringsAsFactors = FALSE)
        if (ncol(nanoM_dt) < 11L) {
            stop("Mix file must contain at least 11 columns: ", m, call. = FALSE)
        }
        nanoM_dt[, V1 := normalize_chromosomes(V1, inputUsesChr)]
        if (standardChromosomes) {
            nanoM_dt <- nanoM_dt[filter_standard(V1, inputUsesChr, standard_core)]
        }
        strand <- nanoM_dt$V6
        if(any("." %in% strand)){
            strand[which(strand == ".")] <- "*"
        }
        nanoM <- GRanges(
            seqnames = nanoM_dt$V1,
            ranges = IRanges(start = nanoM_dt$V2, end = nanoM_dt$V2), # 0-based
            strand = strand,
            coverage = nanoM_dt$V5,
            ratio = nanoM_dt$V11 / 100
        )
        ind <- findOverlaps(nano, nanoM)
        nano <- nano[queryHits(ind)]
        nanoM <- nanoM[subjectHits(ind)]
        nano$ratio <- rowMeans(cbind(nano$ratio, nanoM$ratio))
        nano$coverage <- nano$coverage + nanoM$coverage
    }
}

if (!is.null(exclude)) {
    excluded_ranges <- GRanges()
    for (bed_file in exclude) {
        message("   ... excluding positions from ", bed_file)
        bed <- fread(
            bed_file, header = FALSE, select = 1:3,
            col.names = c("seqnames", "start", "end")
        )
        if (nrow(bed) == 0L) next
        bed[, seqnames := normalize_chromosomes(seqnames, inputUsesChr)]
        if (standardChromosomes) {
            bed <- bed[filter_standard(seqnames, inputUsesChr, standard_core)]
        }
        bed[, start := as.integer(start)]
        bed[, end := as.integer(end)]
        if (anyNA(bed$start) || anyNA(bed$end) ||
            any(bed$start < 0L) || any(bed$end < bed$start)) {
            stop("Invalid BED coordinates in ", bed_file, call. = FALSE)
        }
        excluded_ranges <- c(
            excluded_ranges,
            GRanges(seqnames = bed$seqnames,
                    ranges = IRanges(start = bed$start, end = bed$end))
        )
    }
    if (length(excluded_ranges) > 0L) {
        nano <- subsetByOverlaps(nano, reduce(excluded_ranges), invert = TRUE)
    }
}

if (!is.null(excludeContext)) {
    cache_file <- paste0(outdir, "cytosines_CG.RData")
    if (file.exists(cache_file)) {
        load(cache_file)
    } else {
        cg <- extractCytosinesFromFASTA(refGenome, context = "CG")
        save(cg, file = cache_file)
    }
    cg <- normalize_granges(cg, inputUsesChr, standard_core)
    start(cg)[strand(cg) == "-"] <- start(cg)[strand(cg) == "-"] - 1L
    end(cg)[strand(cg) == "-"] <- end(cg)[strand(cg) == "-"] - 1L
    strand(cg) <- "*"
    cg <- unique(cg)

    for (context in excludeContext) {
        message("   ... excluding cytosines in context ", context)
        parts <- strsplit(context, ":", fixed = TRUE)[[1]]
        context <- parts[1]
        position = as.integer(parts[2])
        context_ranges <- extractCytosinesFromFASTA(refGenome, context = context, anchor.C = position)
        context_ranges <- normalize_granges(context_ranges, inputUsesChr, standard_core)
        start(context_ranges)[strand(context_ranges) == "-"] <-
            start(context_ranges)[strand(context_ranges) == "-"] - 1L
        end(context_ranges)[strand(context_ranges) == "-"] <-
            end(context_ranges)[strand(context_ranges) == "-"] - 1L
        strand(context_ranges) <- "*"
        context_ranges <- unique(context_ranges)
        cg <- subsetByOverlaps(cg, context_ranges, invert = TRUE)
    }
    # make 0-based as nano is 0-based
    start(cg) <- start(cg) - 1L
    nano <- subsetByOverlaps(nano, cg)
}

if (length(nano) == 0L) {
    stop("No positions remain after exclusions", call. = FALSE)
}

for (chrom in unique(as.character(seqnames(nano)))) {
    seqlengths(nano)[chrom] <- max(start(nano[seqnames(nano) == chrom]))
}

max_dist_dt <- NULL
if (file.exists(maxDistFile)) {
    max_dist_dt <- fread(maxDistFile, header = FALSE)
    if (ncol(max_dist_dt) < 2L) {
        stop("--max-dist-file must contain at least two columns", call. = FALSE)
    }
    max_dist_dt[, V1 := normalize_chromosomes(V1, inputUsesChr)]
    if (standardChromosomes) {
        max_dist_dt <- max_dist_dt[filter_standard(V1, inputUsesChr, standard_core)]
    }
}

ROIC <- NULL
if (!is.null(ROI)) {
    # load 0-based bed file
    roi_dt <- fread(ROI, header = FALSE, select = 1:3,
                    col.names = c("seqnames", "start", "end"))
    roi_dt[, seqnames := normalize_chromosomes(seqnames, inputUsesChr)]
    if (standardChromosomes) {
        roi_dt <- roi_dt[filter_standard(seqnames, inputUsesChr, standard_core)]
    }
    ROIC <- GRanges(
        seqnames = roi_dt$seqnames,
        ranges = IRanges(start = as.integer(roi_dt$start),
                         end = as.integer(roi_dt$end))
    )
}

message("Variable positions with a minimal coverage of ", minCov)
message(" ..... a methylation ratio between ", minMeth, " and ", maxMeth)

bed_list <- list()
vcf_list <- list()
processed_chromosomes <- character()

for (chrom in unique(as.character(seqnames(nano)))) {
    message("Variable regions in chromosome ", chrom)
    variable <- nano[
        nano$ratio >= minMeth & nano$ratio <= maxMeth &
        nano$coverage >= minCov & as.character(seqnames(nano)) == chrom
    ]
    if (length(variable) == 0L) {
        message("   ... no variable positions; skipping")
        next
    }

    maxDist <- 200000
    if (!is.null(max_dist_dt)) {
        chrom_dist <- max_dist_dt[V1 == chrom, V2]
        if (length(chrom_dist) > 0L && !is.na(chrom_dist[1])) {
            maxDist <- as.numeric(chrom_dist[1])
        }
    }

    if (is.null(ROIC)) {
        # make regions by binning and collapsing
        bins <- tileGenome(
                    seqlengths = seqlengths(variable),
                    tilewidth = 1000,
                    cut.last.tile.in.chrom = TRUE
        )
        bins$total <- countOverlaps(bins, variable)
        nonzero <- bins$total[bins$total > 0]
        if (length(nonzero) == 0L) {
            message("   ... no occupied bins; skipping")
            next
        }
        cutoff <- floor(quantile(nonzero, 0.999)[[1]])
        bins <- bins[-length(bins)]
        maxBins <- bins[-seq_len(length(bins))]
        for (i in 0:999) {
            binShift <- GenomicRanges::shift(bins, i)
            binShift <- trim(binShift)
            binShift$total <- countOverlaps(binShift, variable)
            nDiff <- max(binShift$total)
            if (nDiff > cutoff) {
                maxBins <- c(maxBins, binShift[binShift$total >= cutoff])
            }
        }
        maxBins <- reduce(sort(maxBins))
    } else {
        maxBins <- ROIC[as.character(seqnames(ROIC)) == chrom]
    }

    if (length(maxBins) == 0L) {
        message("   ... no regions found; skipping")
        next
    }

    # calculate distances between bins and collapsed those that might be brigded by long reads
    maxBins$distance <- c(start(maxBins)[-1] - end(maxBins)[-length(maxBins)], Inf)
    maxBins$distance[maxBins$distance < 0] <- Inf
    if (any(maxBins$distance < maxDist)) {
        idx <- which(maxBins$distance < maxDist)
        end(maxBins)[idx] <- end(maxBins)[idx + 1L]
        maxBins <- reduce(maxBins)
    }
    maxBins$total <- countOverlaps(maxBins, variable)

    ind <- findOverlaps(variable, maxBins)
    variable <- variable[unique(queryHits(ind))]
    if (length(variable) == 0L) {
        next
    }

    bed_list[[chrom]] <- data.frame(
        chrom = rep(chrom, length(maxBins)),
        chromStart = start(maxBins),
        chromEnd = end(maxBins)
    )

    # adjust coordinates of Cs on the minus strand
    minus <- which(strand(variable) == "-")
    start(variable)[minus] <- start(variable)[minus] - 1L
    end(variable)[minus] <- end(variable)[minus] - 1L
    strand(variable) <- "*"
    variable <- sort(unique(variable))

    AC <- round(variable$ratio * variable$coverage)
    vcf <- data.frame(
        CHROM = rep(chrom, length(variable)),
        POS = start(variable) + 1, # make 1-based
        ID = rep(".", length(variable)),
        REF = rep("C", length(variable)),
        ALT = rep("T", length(variable)),
        QUAL = rep("*", length(variable)),
        FILTER = rep(".", length(variable)),
        INFO = paste0("DP=", variable$coverage, ";AC=", AC),
        FORMAT = rep("GT:DP", length(variable)),
        MIX = paste0("1|0:", variable$coverage)
    )
    colnames(vcf)[1] <- "#CHROM"
    vcf_list[[chrom]] <- vcf
    processed_chromosomes <- c(processed_chromosomes, chrom)
}

bed_output <- paste0(outdir, "regions_", outName, ".bed")
vcf_output <- paste0(outdir, "shortreads_", outName, ".vcf")

if (length(bed_list) > 0L) {
    bed_all <- rbindlist(bed_list, use.names = TRUE)
    write.table(
        bed_all, file = bed_output, sep = "\t",
        row.names = FALSE, quote = FALSE, col.names = FALSE
    )
} else {
    file.create(bed_output)
}

vcf_connection <- file(vcf_output, open = "wt")
writeLines("##fileformat=VCFv4.2", vcf_connection)
writeLines("##FILTER=<ID=PASS,Description=\"All filters passed\">", vcf_connection)
if (!is.null(refGenome) && nzchar(refGenome)) {
    writeLines(paste0("##reference=file://", refGenome), vcf_connection)
}
for (chrom in unique(processed_chromosomes)) {
    writeLines(paste0("##contig=<ID=", chrom, ">"), vcf_connection)
}
writeLines("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">", vcf_connection)
writeLines("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Alternate allele counts\">", vcf_connection)
writeLines("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">", vcf_connection)
close(vcf_connection)

if (length(vcf_list) > 0L) {
    vcf_all <- rbindlist(vcf_list, use.names = TRUE)
    write.table(
        vcf_all, file = vcf_output, sep = "\t", append = TRUE,
        row.names = FALSE, col.names = TRUE, quote = FALSE
    )
}

message("BED output: ", bed_output)
message("VCF output: ", vcf_output)
message("... finished identifying variable CpGs!")