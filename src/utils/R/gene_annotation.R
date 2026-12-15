#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(bedr))

ncpus <- as.integer(Sys.getenv('CPUS'))
if (is.na(ncpus)) ncpus <- 1
setDTthreads(threads = ncpus)

option_list <- list(
    make_option(c("-c", "--combined_circrnas"), action = "store", type = "character",
                help = "combined_circrnas.gtf.gz"),
    make_option(c("-d", "--cluster_dist"), action = "store", type = "integer",
                default = 5000L,
                help = "The maximum distance allowed to cluster intergenic circRNAs"),
    make_option(c("-o", "--outdir"), action = "store", type = "character",
                default = "./",
                help = "Output directory were circ_to_genes.tsv and gene_to_circ.tsv will be saved")
)

parser <- OptionParser(usage = "%prog -c circular_expression/circRNA_collection/combined_circrnas.gtf.gz -d 5000 -o ../circular_expression/circRNA_collection",
                       option_list = option_list)
arguments <- parse_args(parser, positional_arguments=F)

gene.annotation.file <- arguments$combined_circrnas
max.dist <- arguments$cluster_dist
## prepare result dir
results.path <- arguments$outdir

dir.create(path = results.path, recursive = T, showWarnings = F)

paste.bar <- function(x){
    sapply(x, function(y){
        paste0(sort(y), collapse = "|")},
        simplify = T, USE.NAMES = F)
}

simplify.gene.region <- function(x){
    label <- "unknown"
    if(grepl("exon", x)){
        label <- "exon"
    }else{
        if(grepl("intron", x)){
            label <- "intron"
        }else{
            if(grepl("intergenic", x)){
                label <- "intergenic"
            }
        }
    }
    label
}

simplify.gene.region.list <- function(x){
    label <- "unknown"
    if("exon" %in% x){
        label <- "exon"
    }else{
        if("intron" %in% x){
            label <- "intron"
        }else{
            if("intergenic" %in% x){
                label <- "intergenic"
            }
        }
    }
    label
}

## function to cluster intergenic circrnas
## intergenic.circs.bed is a data.table in BED format
get.circ.cluster <- function(intergenic.circs.bed, max.dist = 5000L){
    fw.strand.interg.circ <-
        intergenic.circs.bed[, paste0(chr, ":", start, "-", end)]
    circ.clusters <- data.table(cluster.region(fw.strand.interg.circ,
                                               distance = max.dist,
                                               check.chr = F, verbose = F))

    circ.clusters[, .(circ_id = index, cluster = regionIndex)]
}

## no circRNA in any sample: tables with the header only
## (readLines reads also gzipped files)
if(length(readLines(gene.annotation.file, n = 1L)) == 0){
    message("No circRNA to annotate")
    write.header <- function(columns, name){
        writeLines(paste(columns, collapse = "\t"), file.path(results.path, name))
    }
    write.header(c("circ_id", "circ_strand", "gene_ids", "gene_names", "gene_biotypes",
                   "gene_region", "simple_gene_region", "gene_strand"), "circ_to_genes.tsv")
    write.header(c("gene_id", "gene_name", "circ_id", "circ_strand", "simple_gene_region",
                   "gene_biotype", "gene_strand", "gene_region"), "gene_to_circ.tsv")
    quit(save = "no", status = 0)
}

## get gene annotation
if(ncol(fread(gene.annotation.file, showProgress = F, nrows = 1)) == 1){
    ## case: text file listing combined_circrnas.gtf.gz files
    gene.annotation.file <- readLines(gene.annotation.file)
    gene.annotation <- unique(rbindlist(lapply(gene.annotation.file, fread,
                                               showProgress = F),
                                        use.names = T))
}else{
    gene.annotation <- fread(gene.annotation.file)
}

gene.annotation[V12 == ".", V12 := "intergenic"]

gene.annotation[, `:=`(circ_id = sub('.*gene_id "([^"]+)".*', "\\1", V9),
                       gene_id = sub('.*gene_id "([^"]+)".*', "\\1", V18),
                       gene_name = sub('.*gene_name "([^"]+)".*', "\\1", V18))]

## get circ_ids in BED coordinates
gene.annotation[, c("chr", "start", "end",
                    "strand"):=tstrsplit(circ_id,
                                         ":|-",
                                         type.convert = T)][, circ_id := paste0(chr, ":",
                                                                       start-1, "-", end)]

## any row: the first circRNA can be intergenic, with no gene attributes
if(any(grepl("gene_[bio]*type", gene.annotation$V18))){
    gene.annotation[, gene_biotype := sub('.*gene_[bio]*type "([^"]+)".*', "\\1", V18)]
}else{
    gene.annotation[, gene_biotype := "."]
}


# ## collapse/remove circ_id strand
# gene.annotation[, circ_id := sub(":[+-]$", "", circ_id)]

## CIRCRNA TO GENES
## make a table with all circrna ids in one column, one per row, and
## the corresponding genes in a side column, in a bar-separated list.
### first, compose the circ -> gene-list table
circ_to_genelist <-
    unique(gene.annotation[, .(circ_id, gene_id, gene_name,
                               gene_biotype,
                               gene_region = V12,
                               gene_strand = V16,
                               circ_strand = V7)])[, .(gene_ids = list(unique(gene_id)),
                                                       gene_names = list(unique(gene_name)),
                                                       gene_biotypes = list(unique(gene_biotype)),
                                                       gene_region = list(unique(gene_region)),
                                                       gene_strand = list(unique(gene_strand))),
                                                   by = .(circ_id, circ_strand)]
circ_to_genelist[, simple_gene_region := sapply(gene_region, simplify.gene.region.list, USE.NAMES = F)]

## Intergenic clusters:
## save intergenic circrnas in a BED file to be input to bedtools cluster
## which will tell how many cluster (putative new genes) express the circrnas
# intergenic.circs <- circ_to_genelist[simple_gene_region == "intergenic", .(circ_id)]
## do not consider as intergenic the circrnas that have been detected in any gene
## on the opposite strand. This should compensate and fix wrong strand alignments.
intergenic.circs <-
    circ_to_genelist[simple_gene_region == "intergenic" &
                         ! circ_id %in%
                         circ_to_genelist[simple_gene_region != "intergenic",
                                          circ_id]]

## this could be useful to keep track of intergenic circrnas re-assigned
## to genes from the opposite strand
# ambiguously.aligned.circ.ids <-
#     circ_to_genelist[simple_gene_region == "intergenic" &
#                          circ_id %in%
#                          circ_to_genelist[simple_gene_region != "intergenic",
#                                           circ_id], circ_id]

## collapse intergenic circrans aligned in both the strands
## (an empty table would lose its columns here and break the rbindlist below)
if(nrow(intergenic.circs) > 0){
    intergenic.circs <-
        intergenic.circs[,
                         lapply(.SD, function(x)list(unique(unlist(x, use.names = F)))),
                         by = circ_id]

    ## the following works since the original type of simple_gene_region in the circ_to_genelist DT is not a list
    intergenic.circs$simple_gene_region <- unlist(intergenic.circs$simple_gene_region)
}

## remove "false" intergenic and keep only full intergenic circrnas
circ_to_genelist <-
    rbindlist(list(circ_to_genelist[simple_gene_region != "intergenic"],
                   intergenic.circs),
              use.names = T)

if(nrow(intergenic.circs) > 0){
    ## convert into BED format
    intergenic.circs.bed <-
        intergenic.circs[, c("chr", "coords") :=
                             tstrsplit(circ_id,
                                       ":")][, c("start",
                                                 "end") :=
                                                 tstrsplit(coords, "-",
                                                           type.convert = T)][, .(chr,
                                                                                  start,
                                                                                  end,
                                                                                  circ_id)]
    intergenic.circs[, `:=`(chr = NULL, start = NULL, end = NULL, coords = NULL)]

    ## cluster circrnas irrespective of strand
    intergenic.circ.clusters <-
        merge(intergenic.circs.bed,
              get.circ.cluster(intergenic.circs.bed, max.dist = max.dist),
              by = "circ_id")
    intergenic.circ.clusters[, cluster.coords := paste0("CircClust", "_",
                                                        chr, ":", min(start),
                                                        "-", max(end)),
                             by = cluster]

    ## set cluster name as gene_name for intergenic circrnas
    circ_to_genelist <-
        merge(circ_to_genelist,
              intergenic.circ.clusters[, .(circ_id, cluster.coords)],
              by = "circ_id",
              all.x = T)[!is.na(cluster.coords),
                         gene_names := as.list(cluster.coords)][, .(circ_id, circ_strand,
                                                                    gene_ids,
                                                                    gene_names,
                                                                    gene_biotypes,
                                                                    gene_region,
                                                                    simple_gene_region,
                                                                    gene_strand)]
}

### now, convert the gene lists to characters by separating genes with a bar char
# ## faster, perhaps?
# circ_to_genes <-
#     circ_to_genelist[, lapply(.SD, function(x)paste0(unique(unlist(x)),
#                                                      collapse = "|")),
#                      by = circ_id]
circ_to_genes <-
    circ_to_genelist[1:nrow(circ_to_genelist), ## setting the number of rows seems to run faster
                     lapply(.SD, function(x)list(unique(unlist(x, use.names = F)))),
                     by = circ_id]

circ_to_genes[, simple_gene_region := lapply(simple_gene_region,
                                             simplify.gene.region.list)]
circ_to_genes <- circ_to_genes[1:nrow(circ_to_genes), ## setting the number of rows seems to run faster
                               lapply(.SD, paste.bar),
                               by = circ_id]

## remove intergenic notation when a known host genes is listed
remove.point <- function(x)sub("\\|\\.|\\.\\|", "", x)

cols <- c("gene_ids", "gene_names", "gene_biotypes", "gene_strand")
circ_to_genes[simple_gene_region != "intergenic",
              (cols) := lapply(.SD, remove.point), #by = circ_id,
              .SDcols = cols]

## convert circ_id in BED
# circ_to_genes[, c("chr", "start",
#                  "end"):=tstrsplit(circ_id, ":|-",
#                                    type.convert = T)]

## save the table
fwrite(x = circ_to_genes,
       file = file.path(results.path, "circ_to_genes.tsv"),
       quote = F, sep = "\t", row.names = F)

## GENES TO CIRCRNAS
## make a table with all genes in one column and corresponding circrnas in a
## side column, one per row, indeed duplicating gene ids if necessary
gene_to_circ <-
    unique(gene.annotation[, .(circ_id, gene_id,
                               gene_name, gene_biotype,
                               gene_region = V12,
                               gene_strand = V16,
                               circ_strand = V7)])[, .(gene_region = list(gene_region)),
                                                   by = .(circ_id, circ_strand,
                                                          gene_id, gene_name,
                                                          gene_biotype, gene_strand)][gene_region != "intergenic"]

## set simple region labels
## (vapply: a character column also when all the circRNAs are intergenic)
gene_to_circ[, simple_gene_region := vapply(gene_region, simplify.gene.region.list,
                                            character(1))]

## convert lists into strings
gene_to_circ <-
    gene_to_circ[, .(gene_region = paste.bar(gene_region)),
                 by = .(gene_id, gene_name, circ_id, circ_strand,
                        simple_gene_region, gene_biotype, gene_strand)]

gene_to_circ <-
    rbindlist(list(gene_to_circ,
                   circ_to_genes[simple_gene_region == "intergenic",
                                 .(circ_id, circ_strand,
                                   gene_id = gene_ids,
                                   gene_name = gene_names,
                                   gene_biotype = gene_biotypes,
                                   gene_strand, gene_region, simple_gene_region)]),
              use.names = T)

## convert circ_id in BED
# gene_to_circ[, c("chr", "start",
#                   "end"):=tstrsplit(circ_id, ":|-",
#                                     type.convert = T)]

## save table
fwrite(x = gene_to_circ,
       file = file.path(results.path, "gene_to_circ.tsv"),
       quote = F, sep = "\t", row.names = F)
