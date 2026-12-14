#!/usr/bin/env Rscript
## Linear fragments on the backsplice ends of each circRNA, for the
## circular-to-linear ratio. Thin wrapper around the ccp2tools package
## (ccp2tools::write_lin_bks_counts()): a fragment is counted at an end of a
## circRNA when one of its reads has an intron (CIGAR N) that ends on the base
## just before the circRNA start, or starts on the base just after the
## circRNA end. With -u, unspliced fragments with an aligned block across a
## circRNA end (read-through/intronic reads) are counted too. Soft-clipped
## backsplice reads and circRNA-internal reads are never counted; mates of a
## pair count once.
##
## Output (ccp2tools stored format, recycled by ccp2tools::combine_ccp2_runs()):
## sample_id, circ_id (BED coordinates: chr:start0-end[:strand]), lin_start,
## lin_end, lin_any (fragments at either end), method, strand_specific,
## count_unspliced; all circRNA x sample pairs, zeros included.

suppressPackageStartupMessages({
    library(optparse)
    library(data.table)
})

option_list <- list(
    make_option(c("-c", "--circrnas"), action = "store", type = "character",
                help = "CirComPara2 unique_circ_ids.gtf(.gz): GTF coordinates (1-based start)"),
    make_option(c("-b", "--bams"), action = "store", type = "character",
                help = "Text file, one line per sample: BAM path<TAB>sample name. BAMs sorted and indexed"),
    make_option(c("-s", "--strand_specific"), action = "store", type = "integer",
                default = 0L,
                help = "Library strandedness: 0 unstranded, 1 forward (F, FR), 2 reverse (R, RF) [default %default]"),
    make_option(c("-n", "--no_strand_in_ids"), action = "store_true", default = FALSE,
                help = "Unstranded circRNA IDs (chr:start-end): count reads of both strands for each circRNA"),
    make_option(c("-u", "--count_unspliced"), action = "store_true", default = FALSE,
                help = "Also count unspliced fragments crossing a backsplice end [default %default]"),
    make_option(c("-t", "--cpus"), action = "store", type = "integer", default = 1L,
                help = "Parallel processes on this machine [default %default]"),
    make_option(c("-o", "--output"), action = "store", type = "character",
                default = "bks_lin_frag_counts.csv",
                help = "Output file [default %default]")
)
arguments <- parse_args(OptionParser(option_list = option_list))
if (is.null(arguments$circrnas) || is.null(arguments$bams))
    stop("-c and -b are required", call. = FALSE)
if (!arguments$strand_specific %in% 0:2)
    stop("--strand_specific must be 0, 1 or 2", call. = FALSE)

if (!requireNamespace("ccp2tools", quietly = TRUE) ||
    !"write_lin_bks_counts" %in% getNamespaceExports("ccp2tools"))
    stop("the ccp2tools R package with write_lin_bks_counts() is required: ",
         "re-run the CirComPara2 installer (src/utils/bash/install_circompara)",
         call. = FALSE)

## circRNA IDs in BED coordinates, as in reliable_circexp.csv
## (an empty gzip'd file is not empty on disk: read one line to check)
con <- gzfile(arguments$circrnas)
has_circs <- length(readLines(con, n = 1L)) > 0L
close(con)
if (has_circs) {
    gtf <- fread(arguments$circrnas, header = FALSE, sep = "\t",
                 select = c(1L, 4L, 5L, 7L),
                 col.names = c("chr", "start", "end", "strand"),
                 colClasses = list(character = c(1L, 7L)))
} else {
    gtf <- data.table(chr = character(), start = integer(),
                      end = integer(), strand = character())
}
circ_ids <- character()
if (nrow(gtf) > 0L) {
    circ_ids <- paste0(gtf$chr, ":", gtf$start - 1L, "-", gtf$end)
    if (!arguments$no_strand_in_ids)
        circ_ids <- paste0(circ_ids, ":", gtf$strand)
    circ_ids <- unique(circ_ids)
}

bams <- fread(arguments$bams, header = FALSE, sep = "\t",
              col.names = c("bam", "sample"), colClasses = "character")
bam_files <- setNames(bams$bam, bams$sample)

if (length(circ_ids) == 0L) {
    ## no circRNA: header only
    fwrite(data.table(sample_id = character(), circ_id = character(),
                      lin_start = integer(), lin_end = integer(),
                      lin_any = integer(), method = character(),
                      strand_specific = integer(),
                      count_unspliced = logical()),
           arguments$output)
} else {
    ## forked processes only: never submit SLURM jobs from a pipeline task
    ccp2tools::write_lin_bks_counts(circ_ids, bam_files,
                                    out_file = arguments$output,
                                    strand_specific = arguments$strand_specific,
                                    count_unspliced = arguments$count_unspliced,
                                    cpus = arguments$cpus,
                                    scheduler = "multicore",
                                    progress = FALSE)
}
