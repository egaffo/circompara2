#!/usr/bin/env Rscript
## Install the ccp2tools R package from a source directory (a git checkout
## of the pinned commit, prepared by install_tools.py) and its CRAN and
## Bioconductor dependencies into the first library of .libPaths() (the
## CirComPara2 tools/R_libs when R_LIBS is set, as in install_circompara).
##
## Usage: install_ccp2tools.R <ccp2tools source dir>
##
## Dependencies are looked up only in the target library and in the R
## system libraries, not in the user's personal library, so that the
## CirComPara2 installation does not depend on packages that happen to be
## installed in the home directory.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !file.exists(file.path(args[1], "DESCRIPTION")))
    stop("usage: install_ccp2tools.R <ccp2tools source dir>", call. = FALSE)
src <- normalizePath(args[1])

lib <- .libPaths()[1]
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
own_libs <- unique(c(lib, .Library.site, .Library))
## Hide the personal library also from the installers: otherwise
## BiocManager::install() skips the packages already there ("not installed
## when version(s) same as or greater than current"), and the check below,
## which ignores that library, fails. .libPaths() for this session,
## R_LIBS_USER for the R CMD INSTALL child processes.
.libPaths(lib)
Sys.setenv(R_LIBS_USER = file.path(tempdir(), "no-personal-library"))

ncpus <- suppressWarnings(as.integer(Sys.getenv("CPUS")))
if (is.na(ncpus)) ncpus <- 1L
## CRAN repository: CCP2_CRAN_REPO can point to a dated snapshot (see
## install_R_libs.R); Bioconductor packages come from the Bioconductor
## release matching the R version (BiocManager)
options(repos = c(CRAN = Sys.getenv("CCP2_CRAN_REPO", "https://cloud.r-project.org")),
        Ncpus = ncpus)

installed <- function() rownames(installed.packages(lib.loc = own_libs))

if (!"BiocManager" %in% installed())
    install.packages("BiocManager", lib = lib)

## direct dependencies from DESCRIPTION (Depends/Imports/LinkingTo), plus
## optparse for the command-line wrappers
desc <- read.dcf(file.path(src, "DESCRIPTION"))
fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(desc))
deps <- unlist(strsplit(desc[, fields], ","))
deps <- trimws(sub("\\(.*", "", deps))
deps <- setdiff(c(deps[nzchar(deps)], "optparse"),
                c("R", rownames(installed.packages(priority = "base"))))
## all their dependencies too (recursively): a package already in the target
## library may have been installed while its own dependencies came from the
## user's library (e.g. bedr without VennDiagram)
db <- available.packages(repos = BiocManager::repositories())
all_deps <- unique(c(deps, unlist(tools::package_dependencies(
    deps, db = db, which = c("Depends", "Imports", "LinkingTo"),
    recursive = TRUE))))
all_deps <- setdiff(all_deps, c("R", rownames(installed.packages(priority = "base"))))
missing <- setdiff(all_deps, installed())
if (length(missing)) {
    message("Installing ccp2tools dependencies: ", paste(missing, collapse = ", "))
    BiocManager::install(missing, lib = lib, update = FALSE, ask = FALSE,
                         Ncpus = ncpus)
}

install.packages(src, repos = NULL, type = "source", lib = lib)

## fail if the package or a dependency is not usable
still_missing <- setdiff(c(all_deps, "ccp2tools"), installed())
if (length(still_missing)) {
    message("ERROR: could not install R package(s): ",
            paste(still_missing, collapse = ", "))
    quit(status = 1)
}
ok <- tryCatch({
    loadNamespace("ccp2tools", lib.loc = own_libs)
    "write_lin_bks_counts" %in% getNamespaceExports("ccp2tools")
}, error = function(e) {
    message("ERROR: ", conditionMessage(e))
    FALSE
})
if (!ok) {
    message("ERROR: ccp2tools does not load or has no write_lin_bks_counts()")
    quit(status = 1)
}
message("ccp2tools ", utils::packageDescription("ccp2tools", lib.loc = lib)$Version,
        " installed in ", lib)
