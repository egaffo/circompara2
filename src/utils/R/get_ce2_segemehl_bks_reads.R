#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(R.utils))

ncpus <- as.integer(Sys.getenv('CPUS'))
if (is.na(ncpus)) ncpus <- 1
setDTthreads(threads = ncpus)

option_list <- list(
    make_option(c("-r", "--chimreads"), action="store", type="character",
                help="sample.sngl.bed plus sample.trns.txt merged bks read as from filter_testrealign.R"),
    make_option(c("-c", "--circrnas"), action="store", type="character",
                help="circularRNA_known.txt as output by CIRCexplorer2 annotate, or back_spliced_junction.bed as output by CIRCexplorer2 parse"),
    make_option(c("-o", "--output"), action="store", type="character",
                help="The circRNA read IDs for each circRNA in compressed BED (circular.reads.bed.gz)"),
    make_option(c("-g", "--range"), action="store", type="integer", default = 10,
                help="Number of basepairs tolerated in realigning circRNAs from CIRCexplorer2 annotate"),
    make_option(c("-s", "--stranded"), action="store_true", default = FALSE,
                help="Stranded library: match reads to circRNAs also by strand. By default (unstranded) the strand of the reads is ignored, as CIRCexplorer2 annotate does when counting the reads of a circRNA"),
    make_option(c("-d", "--discriminate_mates"), action="store_true", default = FALSE,
                help="By default, reads will be collapsed by read ID and position. Enable this option to discriminate paired-end read mates by appending \1 or \2 to read IDs.")
)

parser <-
    OptionParser(usage="%prog -r sample.sngl.bed -c circularRNA_known.txt -o circular.reads.bed.gz",
                 option_list=option_list)
arguments <- parse_args(parser, positional_arguments=F)

switch.strand <- function(s){
    if(s == "+"){
        s <- "-"
    }else{
        s <- "+"
    }
    s
}

orig.file <- arguments$circrnas

if(file.info(orig.file)$size > 0){

    orig.est <- fread(file = orig.file, header = F, sep = "\t")
    annotation <- "bed"
    if(ncol(orig.est) > 6){
        annotation <- "annotated"
    }

    orig.est <- orig.est[, .(V1, V2, V3, V5, V6)]
    orig.est$V1 <- as.character(orig.est$V1)

    bks.reads.file <- arguments$chimreads
    # bks.reads <-
    #     fread(bks.reads.file, showProgress = F,
    #           skip = 1)[grepl(";C|B;", V4)]
    # bks.reads$V1 <- as.character(bks.reads$V1)
    # bks.reads <-
    #     bks.reads[, c("read.group", "type", "read.name",
    #                       "mate.status") :=
    #                       tstrsplit(V4, ";",
    #                                 type.convert = T)]
    bks.reads <- fread(bks.reads.file, showProgress = F, header = F,
                       col.names = c("V1", "V2", "V3", "read.name", "V5", "V6"))
    bks.reads$V1 <- as.character(bks.reads$V1)

    ## Unstranded libraries: the read strand is random, so reads are
    ## matched to the CIRCexplorer2 circRNAs by coordinates only and get the
    ## circRNA strand. Matching also by strand dropped the reads aligned on
    ## the other strand (e.g. 68 of 92 reads of a test circRNA).
    merge.fields <- c("V1", "V2", "V3")
    y.merge.fields <- c("V1", "start", "end")
    if(arguments$stranded){
        merge.fields <- c(merge.fields, "V6")
        y.merge.fields <- c(y.merge.fields, "V6")
    }else{
        bks.reads <- unique(bks.reads[, .(V1, V2, V3, read.name, V5)])
    }

    # if(arguments$discriminate_mates){
    #     bks.reads[, read.name :=
    #                   paste0(read.name, "/",
    #                          mate.status)]
    # }

    # bks.reads <- unique(bks.reads[, `:=`(V4 = NULL,
    #                                      read.group = NULL,
    #                                      mate.status = NULL)])

    if(annotation == "annotated"){

        unfixed.bks.reads <-
            merge(bks.reads,
                  orig.est[V5 == 0],
                  by = merge.fields)[, .(V1, V2, V3,
                                    V4 = read.name, V5 = V5.y,
                                    V6)]

        chimout.slices <- list(unf = unfixed.bks.reads)

        ## circrnas missed
        # nrow(orig.est[V5 == 0]) - nrow(unfixed.bks.reads[, .(ccp = .N), by = .(V1, V2, V3, V6)])

        ## check if the missed circrnas have just a diferent strand
        unmatched <-
            merge(orig.est[V5 == 0],
                  unfixed.bks.reads[, .(ccp = .N), by = .(V1, V2, V3, V6)],
                  by = c("V1", "V2", "V3", "V6"),
                  all = T)[is.na(ccp)]

        if(nrow(unmatched) > 0 && arguments$stranded){

            unmatched$V6 <- sapply(unmatched$V6, switch.strand)
            strand.switched <-
                merge(unmatched,
                      bks.reads,
                      by = c("V1", "V2", "V3", "V6"),
                      all.y = F)[, .(V1, V2, V3,
                                     V4 = read.name, V5 = V5.y,
                                     V6)]

            ## missed circrnas fixed by strand switch
            # nrow(strand.switched[, .(ccp = .N), by = .(V1, V2, V3, V6)])
            if(nrow(strand.switched[, .(ccp = .N), by = .(V1, V2, V3, V6)]) > 0){
                chimout.slices$unf.str.swi <-
                    strand.switched[, .(V1, V2, V3, V4, V5,
                                        V6 = sapply(V6, switch.strand))]
            }
            ## check if now the matched circrnas correspond to the
            ## circexplorer-unmodified circrnas
            # nrow(orig.est[V5 == 0]) == nrow(rbindlist(list(unfixed.bks.reads,
            #                                                strand.switched),
            #                                           use.names = T)[, .(ccp = .N), by = .(V1, V2, V3, V6)])
        }
        ## now, check the circexplorer-MODIFIED circrnas

        ## number of ce2-modified circrnas
        # nrow(orig.est[V5 != 0])

        if(nrow(orig.est[V5 != 0]) > 0){
            ## prepare tolerance intervals for coordinate fix
            ext.range <- c(-arguments$range:arguments$range)
            ext.range <- ext.range[ext.range != 0]
            unfix.orig.est <-
                orig.est[V5 != 0, .(start = V2 + ext.range,
                                    end = V3 + ext.range),
                         by = .(V1, fixed.V2 = V2, fixed.V3= V3, V6)]

            ## search the reads with the extended coordinates
            ## fixed.bks.reads will be the extended coordinates-found reads
            fixed.bks.reads <-
                merge(bks.reads,
                      unfix.orig.est,
                      by.x = merge.fields,
                      by.y = y.merge.fields)[, .(V1, V2 = fixed.V2,
                                                 V3 = fixed.V3, V4 = read.name,
                                                 V5, V6)]

            ## check if some circrna is still missed also after coordinate extension search
            fixed.match <-
                merge(orig.est[V5 != 0],
                      fixed.bks.reads[, .N, by = .(V1, V2, V3, V6)],
                      by = c("V1", "V2", "V3", "V6"),
                      all = T)#[orig - N != 0]

            if(nrow(fixed.match[!is.na(N)]) > 0){
                ## store fixed coordinates for reads
                chimout.slices$fix.coo <-
                    merge(bks.reads,
                          unfix.orig.est,
                          by.x = merge.fields,
                          by.y = y.merge.fields,
                          all = F)[, .(V1, V2 = fixed.V2,
                                       V3 = fixed.V3, V4 = read.name,
                                       V5, V6)]
            }

            still.missed <- fixed.match[is.na(N)]

            if(nrow(still.missed) > 0 && arguments$stranded){
                ## check if the still missed have a different strand in reads
                still.missed$V6 <- sapply(still.missed$V6, switch.strand)

                ## expand interval of still missed
                extended.still.missed <-
                    still.missed[, .(start = V2 + ext.range,
                                     end = V3 + ext.range),
                                 by = .(V1, fixed.V2 = V2, fixed.V3= V3, V6)]

                still.missed.strand.switched <-
                    merge(bks.reads,
                          extended.still.missed,
                          by.x = c("V1", "V2", "V3", "V6"),
                          by.y = c("V1", "start", "end",
                                   "V6"))[, .(V1, V2 = fixed.V2,
                                              V3 = fixed.V3, V4 = read.name,
                                              V5, V6)]

                ## missed circrnas fixed by strand switch
                if(nrow(still.missed.strand.switched[, .(ccp = .N), by = .(V1, V2, V3, V6)]) > 0){
                    ## store fixed coordinates and strand for reads
                    chimout.slices$fix.coo.str <-
                        merge(bks.reads,
                              extended.still.missed,
                              by.x = c("V1", "V2", "V3", "V6"),
                              by.y = c("V1", "start", "end",
                                       "V6"))[, .(V1, V2 = fixed.V2,
                                                  V3 = fixed.V3,
                                                  V4 = read.name, V5,
                                                  V6 = sapply(V6, switch.strand))]
                }
            }
        }


        ## check the number of identified circrnas
        # nrow(annotated.bks.reads[, .(ccp = .N), by = .(V1, V2, V3, V6)]) == nrow(orig.est)
        annotated.chimout.junc <-
            rbindlist(chimout.slices,
                      use.names = T,
                      idcol = "Set")
    }else{

        annotated.chimout.junc <- bks.reads[, .(V1, V2, V3, V4, V6)]
    }

    # ccp.est <- annotated.bks.reads[, .(ccp = .N), by = .(V1, V2, V3, V6)]
    # ccp.est.reads <-
    #     rbindlist(list(unf = unfixed.bks.reads,
    #                    unf.str.swi = strand.switched[, .(V1, V2, V3, V4, V5,
    #                                                      V6 = sapply(V6, switch.strand))],
    #                    fix.coo = merge(bks.reads,
    #                                    unfix.orig.est,
    #                                    by.x = c("V1", "V2", "V3", "V6"),
    #                                    by.y = c("V1", "start", "end",
    #                                             "V6"),
    #                                    all = F)[, .(V1, V2 = fixed.V2,
    #                                                 V3 = fixed.V3, V4 = read.name,
    #                                                 V5, V6)],
    #                    fix.coo.str = merge(bks.reads,
    #                                        extended.still.missed,
    #                                        by.x = c("V1", "V2", "V3", "V6"),
    #                                        by.y = c("V1", "start", "end",
    #                                                 "V6"))[, .(V1, V2 = fixed.V2,
    #                                                            V3 = fixed.V3, V4 = read.name,
    #                                                            V5, V6 = sapply(V6,
    #                                                                            switch.strand))]),
    #               use.names = T,
    #               idcol = "Set")

    splitted.filename <- strsplit(arguments$output, ".", fixed = T)[[1]]
    if(tail(splitted.filename, 1) == "gz"){
        tmp.outfile <- sub(".gz$", "", arguments$output)
    }

    annotated.chimout.junc <- annotated.chimout.junc[, .(V1, V2, V3, V4, V5, V6)]

    fwrite(x = annotated.chimout.junc,
           file = tmp.outfile,
           sep = "\t",
           col.names = F,
           row.names = F)

    if(tail(splitted.filename, 1) == "gz"){
        gzip(tmp.outfile, destname = arguments$output)
    }

}else{
    warning(paste("No circRNAs in input file", orig.file))
    file.create(arguments$output)
}

