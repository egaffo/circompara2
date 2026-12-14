#!/usr/bin/env Rscript

packs <- c("optparse", "data.table", #"BH", "svglite",  
	   "plyr",
           #"scales", "reshape2", "DT",
           #"ggplot2", "ggthemes", "viridis",
           #"RSvgDevice", "rmarkdown", "knitr", "VennDiagram",
	   #"tidyr", "pheatmap", 
           #"stringi",
           "bedr",
           "R.utils") ## needed to read gzip'd files with data.table::fread
## Install into the first library of .libPaths() (the CirComPara2
## tools/R_libs when R_LIBS is set, as in install_circompara), and look up
## dependencies only there and in the R system libraries: with the user's
## personal library visible, install.packages() skips the dependencies
## already installed there (e.g. VennDiagram for bedr), and the installation
## then depends on packages in the home directory. .libPaths() for this
## session, R_LIBS_USER for the R CMD INSTALL child processes.
lib <- .libPaths()[1]
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(lib)
Sys.setenv(R_LIBS_USER = file.path(tempdir(), "no-personal-library"))

ncpus <- as.integer(Sys.getenv('CPUS'))
if(is.na(ncpus)){
    ncpus <- 1
}
## CRAN repository: CCP2_CRAN_REPO can point to a dated snapshot (e.g.
## https://packagemanager.posit.co/cran/2026-12-11) for reproducible installs
cran <- Sys.getenv("CCP2_CRAN_REPO", "https://cloud.r-project.org/")
## dependencies = NA: Depends, Imports and LinkingTo only. Suggested packages
## (testthat, rmarkdown, ...) are not used by CirComPara2 and need more
## system libraries to build (e.g. libuv for fs).
install.packages(packs, lib = lib, repos=cran, dependencies = NA, Ncpus = ncpus)

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install(c("DESeq2", "ReportingTools", "ballgown"))
#BiocManager::install(c("ReportingTools", "ballgown"))
#BiocManager::install(c("ballgown"), Ncpus = ncpus)


## fail if any package could not be installed or does not load from these
## libraries (a missing dependency makes loading fail)
missing <- packs[!sapply(packs, requireNamespace, quietly = TRUE,
                         lib.loc = .libPaths())]
if(length(missing) > 0){
    message("ERROR: could not install R package(s): ", paste(missing, collapse = ", "))
    quit(status = 1)
}
