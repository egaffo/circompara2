# syntax=docker/dockerfile:1
##
## CirComPara2 Docker image
##
## Build (from the root of a clean checkout; see README, "Docker image"):
##   docker build --build-arg INSTALL_THREADS=8 \
##       --build-arg VCS_REF=$(git rev-parse --short HEAD) \
##       --build-arg BUILD_DATE=$(date -u +%Y-%m-%dT%H:%M:%SZ) \
##       --build-arg IMAGE_TAG=circompara2:$(cat VERSION) \
##       -t circompara2:$(cat VERSION) .
## Run (project directory with vars.py and meta.csv mounted on /data):
##   docker run --rm -u $(id -u):$(id -g) -v $PWD:/data circompara2:<version> -j4
##
## Stages:
##   runtime-base      Ubuntu 22.04 (pinned digest) + the packages needed to run
##   ccp2tools-public  clone of the ccp2tools R package at the pinned commit
##   ccp2tools         the ccp2tools source used by the build. Defaults to the
##                     public clone; a local clone can replace it with a
##                     BuildKit named context, without changing this file:
##                       --build-context ccp2tools=/path/to/ccp2tools
##                     (the clone must contain the commit to install, see
##                     CCP2TOOLS_COMMIT below)
##   build             compilers and -dev packages; runs install_circompara
##   (final)           runtime-base + /circompara2 from the build stage

ARG BASE_IMAGE=ubuntu:22.04@sha256:b000e69a50ff940390233025e7a337fb8469b509e2334fa4d018ac30f3e18cdb

################################################################################
FROM ${BASE_IMAGE} AS runtime-base

## R from the CRAN Ubuntu repository (Ubuntu 22.04 ships R 4.1; ccp2tools
## needs R >= 4.6 / Bioconductor 3.23). The repository key is checked
## against its published fingerprint.
ARG R_VERSION=4.6.2-2.2204.0
ARG CRAN_APT_SIGNER_FPR=E298A3A825C0D65DFD57CBB651716619E084DAB9

ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    TZ=Etc/UTC

## Run-time packages only: Python 2.7 (CirComPara2, SCons, CIRCexplorer2, DCC,
## TopHat2), Python 3 (bowtie2-build, bowtie2-inspect, FastQC launcher), R, Java (Trimmomatic, FastQC), Perl (CIRI2, circRNA_finder, GNU
## parallel), gawk (as on the systems where the pipeline is tested), pigz,
## unzip, and the shared libraries of the compiled tools and R packages.
## tini forwards docker stop / Ctrl-C to the whole pipeline (-g) and reaps
## zombie processes also when it is not PID 1, e.g. in Singularity (-s).
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates gnupg wget \
    && wget -q -O /tmp/cran.asc https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc \
    && fpr=$(gpg --show-keys --with-colons /tmp/cran.asc | awk -F: '$1 == "fpr" {print $10; exit}') \
    && [ "$fpr" = "$CRAN_APT_SIGNER_FPR" ] \
    && gpg --dearmor < /tmp/cran.asc > /usr/share/keyrings/cran-ubuntu.gpg \
    && rm -f /tmp/cran.asc \
    && echo "deb [signed-by=/usr/share/keyrings/cran-ubuntu.gpg] https://cloud.r-project.org/bin/linux/ubuntu jammy-cran40/" \
        > /etc/apt/sources.list.d/cran.list \
    && apt-get update \
    && apt-get install -y --no-install-recommends \
        r-base-core=${R_VERSION} \
        python2 \
        python3 \
        default-jre-headless \
        perl \
        gawk \
        pigz \
        unzip \
        procps \
        tini \
        libcurl4 \
        libxml2 \
        libssl3 \
        zlib1g \
        libbz2-1.0 \
        liblzma5 \
        libncurses6 \
        libuv1 \
    && apt-mark hold r-base-core \
    && apt-get purge -y --auto-remove gnupg \
    && rm -rf /var/lib/apt/lists/* /root/.gnupg

################################################################################
FROM ${BASE_IMAGE} AS ccp2tools-public

## ccp2tools source at the commit pinned in install_tools.py (or the
## CCP2TOOLS_COMMIT build argument). A git commit hash identifies the
## content, so the clone needs no further checksum.
ARG CCP2TOOLS_GIT=https://github.com/egaffo/ccp2tools.git
ARG CCP2TOOLS_COMMIT=
COPY src/sconstructs/install_tools.py /tmp/install_tools.py
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates git \
    && rm -rf /var/lib/apt/lists/* \
    && commit=${CCP2TOOLS_COMMIT:-$(grep -A1 '^CCP2TOOLS_COMMIT' /tmp/install_tools.py | grep -oE '[0-9a-f]{40}' | head -1)} \
    && git clone -q "$CCP2TOOLS_GIT" /ccp2tools \
    && git -C /ccp2tools checkout -q "$commit"

FROM scratch AS ccp2tools
COPY --from=ccp2tools-public /ccp2tools/ /

################################################################################
FROM runtime-base AS build

ARG R_VERSION=4.6.2-2.2204.0
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        r-base-dev=${R_VERSION} \
        build-essential \
        python2-dev \
        git \
        pkgconf \
        wget \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        libncurses-dev \
    && rm -rf /var/lib/apt/lists/*

ENV CIRCOMPARA_HOME=/circompara2 \
    VIRTUAL_ENV=/circompara2/py2.7venv
ENV PATH=$VIRTUAL_ENV/bin:$CIRCOMPARA_HOME/bin:$PATH

## The Posit Package Manager serves binary R packages for Ubuntu only to
## clients that send this User-Agent (build stage only)
RUN echo 'options(HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version["platform"], R.version["arch"], R.version["os"])))' \
        >> /usr/lib/R/etc/Rprofile.site

## Python 2.7 virtualenv. virtualenv 16.7.12 is the last release that creates
## Python 2 environments without extra build dependencies; the wheel is
## checked against its PyPI SHA-256 and the bundled pip/setuptools are used
## (--no-download).
ARG VIRTUALENV_WHL=virtualenv-16.7.12-py2.py3-none-any.whl
ARG VIRTUALENV_URL=https://files.pythonhosted.org/packages/85/d8/9dbb4d0fc19f029a43f4b5290b91da87f86572585f5c9b3ed345c6d9b8d7/virtualenv-16.7.12-py2.py3-none-any.whl
ARG VIRTUALENV_SHA256=9180ce4102c388073bac71ecd041f7f31f9ef8c528edb205d75ae6144d08106e
RUN mkdir -p /tmp/venvtool $CIRCOMPARA_HOME \
    && wget -q -O /tmp/venvtool/$VIRTUALENV_WHL $VIRTUALENV_URL \
    && echo "$VIRTUALENV_SHA256  /tmp/venvtool/$VIRTUALENV_WHL" | sha256sum -c - \
    && unzip -q -d /tmp/venvtool/pkg /tmp/venvtool/$VIRTUALENV_WHL \
    && PYTHONPATH=/tmp/venvtool/pkg python2 -m virtualenv --no-download $VIRTUAL_ENV \
    && $VIRTUAL_ENV/bin/python --version 2>&1 | grep -q 'Python 2\.7' \
    && rm -rf /tmp/venvtool

## Tools, Python and R packages. Only the files the installer needs are
## copied first, so that this (long) step is cached as long as they do not
## change. CRAN packages come from a dated snapshot of the Posit Package
## Manager (binary packages for Ubuntu 22.04); Bioconductor packages from the
## Bioconductor release of the R version (3.23).
ARG INSTALL_THREADS=4
ARG CRAN_SNAPSHOT=https://packagemanager.posit.co/cran/__linux__/jammy/2026-12-11
ARG CCP2TOOLS_COMMIT=
COPY src/sconstructs/install_tools.py src/sconstructs/python2_constraints.txt $CIRCOMPARA_HOME/src/sconstructs/
COPY src/utils/bash/install_circompara $CIRCOMPARA_HOME/src/utils/bash/
COPY src/utils/R/install_R_libs.R src/utils/R/install_ccp2tools.R $CIRCOMPARA_HOME/src/utils/R/
COPY src/utils/python/DCC_patch_CombineCounts.py $CIRCOMPARA_HOME/src/utils/python/
COPY --from=ccp2tools / /tmp/ccp2tools_src/
RUN cd $CIRCOMPARA_HOME \
    && export CPUS=$INSTALL_THREADS CCP2_CRAN_REPO=$CRAN_SNAPSHOT \
              CCP2TOOLS_GIT=/tmp/ccp2tools_src \
    && if [ -n "$CCP2TOOLS_COMMIT" ]; then export CCP2TOOLS_COMMIT; else unset CCP2TOOLS_COMMIT; fi \
    && src/utils/bash/install_circompara -j$INSTALL_THREADS

## The whole CirComPara2 source; the second installer run only links the
## helper scripts into bin/ and writes BUILD_INFO (every tool is up to date).
## Then remove what is not needed to run: downloaded archives, object files,
## the ccp2tools sources, caches, and (trim_install) tool sources, debug
## binaries, test data, R headers and help pages.
ARG VCS_REF=unknown
COPY . $CIRCOMPARA_HOME/
RUN cd $CIRCOMPARA_HOME \
    && export CPUS=$INSTALL_THREADS CCP2_CRAN_REPO=$CRAN_SNAPSHOT \
              CCP2TOOLS_GIT=/tmp/ccp2tools_src CCP2_VCS_REF=$VCS_REF \
    && if [ -n "$CCP2TOOLS_COMMIT" ]; then export CCP2TOOLS_COMMIT; else unset CCP2TOOLS_COMMIT; fi \
    && src/utils/bash/install_circompara -j$INSTALL_THREADS \
    && ln -sfn src/utils/bash/circompara circompara2 \
    && rm -f tools/*.zip tools/*.tar.gz tools/*.tar.bz2 \
    && rm -rf tools/ccp2tools_src /tmp/ccp2tools_src tools/__MACOSX \
    && find tools -name '*.o' -delete \
    && find $CIRCOMPARA_HOME -name '*.pyc' -delete \
    && src/utils/bash/trim_install $CIRCOMPARA_HOME \
    && rm -rf /root/.cache \
    && chmod -R a+rX $CIRCOMPARA_HOME

################################################################################
FROM runtime-base

COPY --from=build /circompara2 /circompara2

ARG VCS_REF=unknown
ARG BUILD_DATE=unknown
ARG IMAGE_TAG=circompara2
ARG CCP2_VERSION=0.2.0
ARG BASE_IMAGE

## Read by the circompara2 wrapper into run_info/<run>/invocation.tsv
ENV CIRCOMPARA_HOME=/circompara2 \
    VIRTUAL_ENV=/circompara2/py2.7venv \
    R_LIBS=/circompara2/tools/R_libs \
    PYTHONDONTWRITEBYTECODE=1 \
    CCP2_IMAGE_TAG=$IMAGE_TAG \
    CCP2_VCS_REF=$VCS_REF \
    CCP2_BUILD_DATE=$BUILD_DATE \
    TRIMMOMATIC=/circompara2/tools/Trimmomatic-0.39/trimmomatic-0.39.jar
ENV PATH=/circompara2/py2.7venv/bin:/circompara2/bin:/circompara2/src/utils/bash:$PATH

LABEL org.opencontainers.image.title="CirComPara2" \
      org.opencontainers.image.description="CirComPara2: circRNA detection and quantification from RNA-seq by combining multiple methods" \
      org.opencontainers.image.version=$CCP2_VERSION \
      org.opencontainers.image.revision=$VCS_REF \
      org.opencontainers.image.created=$BUILD_DATE \
      org.opencontainers.image.source="https://github.com/egaffo/circompara2" \
      org.opencontainers.image.url="https://github.com/egaffo/circompara2" \
      org.opencontainers.image.documentation="https://github.com/egaffo/circompara2#readme" \
      org.opencontainers.image.licenses="GPL-3.0-or-later" \
      org.opencontainers.image.authors="Enrico Gaffo" \
      org.opencontainers.image.base.name=$BASE_IMAGE

RUN for c in circompara2 make_indexes make_circrna_html ccp2_versions; do \
        src=/circompara2/src/utils/bash/$c; [ $c = circompara2 ] && src=/circompara2/src/utils/bash/circompara; \
        ln -s $src /usr/local/bin/$c; \
    done \
    && ln -s /circompara2/src/utils/bash/ccp2_docker_entrypoint /usr/local/bin/ccp2_docker_entrypoint \
    && mkdir -p /data && chmod 1777 /data \
## every shared library needed by the tools and R packages is installed
## (numpy/scipy load their bundled libgfortran themselves)
    && missing=$(find /circompara2 -type f \( -name '*.so*' -o -perm -u+x \) ! -path '*/site-packages/numpy/*' ! -path '*/site-packages/scipy/*' \
        -exec sh -c 'head -c4 "$1" | grep -q ELF && ldd "$1" 2> /dev/null | grep "not found" | sed "s|^|$1: |"' _ {} \; | sort -u) \
    && if [ -n "$missing" ]; then echo "missing shared libraries:"; echo "$missing"; exit 1; fi

WORKDIR /data
ENTRYPOINT ["/usr/bin/tini", "-s", "-g", "--", "ccp2_docker_entrypoint"]
CMD []
