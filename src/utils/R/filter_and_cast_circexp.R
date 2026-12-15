#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(data.table))

ncpus <- as.integer(Sys.getenv('CPUS'))
if (is.na(ncpus)) ncpus <- 1
setDTthreads(threads = ncpus)

option_list <- list(
  make_option(c("-i", "--input"), action = "store", type = "character",
              help = "CircRNA expression table file in 'long' format."),
  make_option(c("-r", "--min_reads"), action = "store", type = "integer",
              default = 2,
              help = "The minimum detection read threshold for a circRNA  (in at least one sample)"),
  make_option(c("-m", "--min_methods"), action = "store", type = "integer",
              default = 2,
              help = "Keep circRNAs commonly detected by >= m circRNA detection methods (in at least one sample)"),
  make_option(c("-s", "--samples"), action = "store", type = "character",
              default = NA,
              help = paste("File with the list of the circular.reads.bed.gz files, each sample and method",
                           "(the input of get_circompara_counts.R): the samples without circRNAs,",
                           "absent from the input table, are reported with 0 counts")),
  make_option(c("-o", "--output"), action = "store", type = "character",
              default = "./",
              help = "Output file name")
)

parser <- OptionParser(usage = paste0("%prog -i bks.counts.union.csv -r 2 -m 2 ",
                                      "-o circexp_count_matrix.csv"),
                       option_list = option_list)
arguments <- parse_args(parser, positional_arguments = F)

input_file <- arguments$input
min_reads <- arguments$min_reads
min_methods <- arguments$min_methods
output_file <- arguments$output

tab <- fread(input_file,
             header = T,
             showProgress = F,
             sep = "\t",
             colClasses = list(character = "sample_id"))

if("strand" %in% colnames(tab)){
  tab[, circ_id := paste0(chr, ":", start, "-", end, ":", strand)]
}else{
  tab[, circ_id := paste0(chr, ":", start, "-", end)]
}

## a circRNA is reliable if it passes both thresholds in at least one sample;
## for reliable circRNAs the read counts of all samples are reported (also
## those of samples where the thresholds were not reached), and 0 only where
## the circRNA was not detected
reliable_ids <- tab[read.count >= min_reads & n_methods >= min_methods,
                    unique(circ_id)]
all_samples <- as.character(tab$sample_id)
if(!is.na(arguments$samples)){
  ## sample names as in get_circompara_counts.R
  all_samples <- c(all_samples,
                   sub(".circular.reads.bed.gz", "",
                       basename(readLines(arguments$samples)), fixed = TRUE))
}
all_samples <- sort(unique(all_samples))
tab <- tab[circ_id %in% reliable_ids]

## TODO: print out some statistics of the filtering

if(nrow(tab) > 0){
  circexp <- dcast(tab, circ_id ~ sample_id, value.var = "read.count", fill = 0)
}else{
  circexp <- data.table(circ_id = character(0))
}
## keep a column for every sample, also those without reliable circRNAs
for(s in setdiff(all_samples, colnames(circexp))){
  set(circexp, j = s, value = rep(0L, nrow(circexp)))
}
setcolorder(circexp, c("circ_id", all_samples))

fwrite(x = circexp,
       file = output_file,
       sep = "\t",
       row.names = F,
       col.names = T)
