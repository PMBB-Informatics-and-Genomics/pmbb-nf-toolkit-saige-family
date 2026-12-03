# Build context is docker/ only (CI builds it with `docker build docker/`). Never COPY pipeline
# code here: Nextflow stages bin/ itself.
#
# build: Python packages (micromamba), PLINK 1.9/2, NEAT-Plots
FROM mambaorg/micromamba:1.5.10 AS build
WORKDIR /app

# NEAT-Plots commit (manhattan-plot package used by the GWAS plots)
ARG NEAT_PLOTS_COMMIT=4032a482fdf4e85488b92bce41fb38f6fb4cea94
# activate micromamba env
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# Switch to root user for installation since default micromamba is $MAMBA_USER
USER root
# Install essential build dependencies only
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        git \
        wget \
        unzip \
        ca-certificates \
        libtiff5-dev \
    && apt-get clean \
    # cleanup
    && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/* \
    # Configure wget to retry downloads
    && echo "retry_connrefused = on" >> /etc/wgetrc \
    && echo "tries = 5" >> /etc/wgetrc && \
    # Create work directory with proper permissions
    mkdir -p /app && chown -R $MAMBA_USER:$MAMBA_USER /app

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml

# Switch to mambauser for conda operations
USER $MAMBA_USER

# Install all packages from environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes

# Set USER to ROOT
USER root

# Handle libtiff separately as it's problematic
RUN export MAMBA_ROOT_PREFIX=/opt/conda && \
    LIBTIFF_PATH=$(find $MAMBA_ROOT_PREFIX -name "libtiff.so.*" -type f | sort -V | tail -n 1) && \
    if [ -n "$LIBTIFF_PATH" ]; then \
        ln -sf $LIBTIFF_PATH $MAMBA_ROOT_PREFIX/lib/libtiff.so.5; \
    else \
        echo "WARNING: Could not find libtiff.so.* files to link" && exit 1; \
    fi


# PLINK: Download and install tools with retries in parallel and keep in separate layer
RUN wget --tries=5 --retry-connrefused https://s3.amazonaws.com/plink2-assets/alpha5/plink2_linux_x86_64_20240526.zip -O plink2.zip & \
    wget --tries=5 --retry-connrefused https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_20231211.zip -O plink.zip & \
    wait && \
    if [ ! -f plink2.zip ] || [ ! -f plink.zip ]; then \
        echo "ERROR: Failed to download PLINK files" && exit 1; \
    fi && \
    unzip -o plink2.zip && \
    unzip -o plink.zip && \
    if [ ! -f plink ] || [ ! -f plink2 ]; then \
        echo "ERROR: PLINK extraction failed" && exit 1; \
    fi && \
    chmod +x plink plink2 && \
    rm -rf plink2.zip plink.zip

# Install NEAT-Plots at a pinned commit: the neat_plots package into the conda env
# (its deps come from environment.yml), plus the manhattan-plot/ shim that the
# scripts import as `from manhattan_plot import ManhattanPlot`.
RUN git clone https://github.com/PMBB-Informatics-and-Genomics/NEAT-Plots.git \
    && git -C NEAT-Plots checkout ${NEAT_PLOTS_COMMIT} \
    && /opt/conda/bin/python -m pip install --no-deps --no-cache-dir ./NEAT-Plots \
    && mv NEAT-Plots/manhattan-plot/ /app/ \
    && rm -rf /app/manhattan-plot/__pycache__ NEAT-Plots

# Create a package with necessary Python files - dynamically get python version
RUN mkdir -p /python-dist/bin && \
    mkdir -p /python-dist/lib && \
    # copy all of conda environment
    cp -a /opt/conda/. /python-dist/ && \
    # Clean up unnecessary files
    rm -rf /python-dist/pkgs/* && \
    rm -rf /python-dist/conda-meta/* && \
    # Determine Python version dynamically
    find /python-dist -name "__pycache__" -type d -exec rm -rf {} +  2>/dev/null || true

# DEV STAGE FOR R AND SAIGE
# ------------------------------------------------------------------------------
# dev: official SAIGE 1.5.1 image used as copy source for pre-built R libraries
#      and SAIGE scripts. No installation steps needed.
# NOTE: SAIGE 1.4.5-1.5.2 step 2 defaults to --is_noadjCov=TRUE, which deflates
#      p-values when the effect allele is major (saigegit/SAIGE#206). The pipeline
#      works around it with params.is_noadjCov = false on every step 2 call.
# TODO: bump to wzhou88/saige:1.5.3 once a stable tag is released (only
#      1.5.3-test-noadjCov* pre-release tags existed as of 2026-11-18).
FROM wzhou88/saige:1.5.1 AS dev

# MAIN STAGE FINAL
# ------------------------------------------------------------------------------
# main: final image with only necessary packages and scripts
FROM ubuntu:22.04 AS main
# FROM rocker/tidyverse:4.2.3 AS main
# FROM rocker/r-ver:4.2.3 AS main
WORKDIR /app

# Set non-interactive installation
ENV R_VERSION=4.4.3 \
    DEBIAN_FRONTEND=noninteractive

# Install additional system dependencies
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        ca-certificates \
        libtiff5-dev \
        libgomp1 \
        libopenblas-base \
        wget \
        unzip \
        locales \
        tzdata \
        build-essential \
        # add R build dependencies
        gfortran \
        libbz2-dev \
        libpcre2-dev \
        libreadline-dev \
        libx11-dev \
        libxt-dev \
        xorg-dev \
        liblzma-dev \
        zlib1g-dev \
        libcurl4 \
        # Add R package dependencies
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        libcairo2-dev \
        libpng-dev \
        libjpeg-dev \
        libicu-dev \
        liblapack-dev \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/* \
    && locale-gen en_US.UTF-8

# Download and install R
RUN wget -c https://cran.r-project.org/src/base/R-4/R-${R_VERSION}.tar.gz \
    && tar -xf R-${R_VERSION}.tar.gz \
    && cd R-${R_VERSION} \
    && ./configure \
    && make -j$(nproc) \
    && make install \
    && cd .. \
    && rm -rf R-${R_VERSION} R-${R_VERSION}.tar.gz

# Copy the entire Python distribution from build stage
COPY --from=build /python-dist /opt/conda

# copy needed binaries from the build stage
COPY --from=build /app/manhattan-plot/ /app/manhattan-plot/
COPY --from=build /app/plink /app/plink2 /usr/bin/

# Copy R shared libraries and packages from pixi env in SAIGE image
COPY --from=dev /app/.pixi/envs/default/lib/R/lib/ /usr/local/lib/R/lib/
COPY --from=dev /app/.pixi/envs/default/lib/R/library/ /usr/local/lib/R/library/

# Copy SAIGE and ALL installed libararies from dev stage
# COPY --from=dev /usr/local/lib/R/site-library/ /usr/local/lib/R/site-library/

# # Copy SAIGE and only required R libraries rather than all of them
# COPY --from=dev /usr/local/lib/R/site-library/SAIGE/ /usr/local/lib/R/site-library/SAIGE/
# COPY --from=dev /usr/local/lib/R/site-library/SPAtest/ /usr/local/lib/R/site-library/SPAtest/
# COPY --from=dev /usr/local/lib/R/site-library/SKAT/ /usr/local/lib/R/site-library/SKAT/
# COPY --from=dev /usr/local/lib/R/site-library/MetaSKAT/ /usr/local/lib/R/site-library/MetaSKAT/
# COPY --from=dev /usr/local/lib/R/site-library/Rcpp*/ /usr/local/lib/R/site-library/
# COPY --from=dev /usr/local/lib/R/site-library/Matrix/ /usr/local/lib/R/site-library/Matrix/
# COPY --from=dev /usr/local/lib/R/site-library/BH/ /usr/local/lib/R/site-library/BH/
# COPY --from=dev /usr/local/lib/R/site-library/RhpcBLASctl/ /usr/local/lib/R/site-library/RhpcBLASctl/
# COPY --from=dev /usr/local/lib/R/site-library/data.table/ /usr/local/lib/R/site-library/data.table/
# COPY --from=dev /usr/local/lib/R/site-library/R.utils/ /usr/local/lib/R/site-library/R.utils/
# COPY --from=dev /usr/local/lib/R/site-library/optparse/ /usr/local/lib/R/site-library/optparse/

# COPY SAIGE scripts
COPY --from=dev /usr/local/bin/step*.R /usr/local/bin/
COPY --from=dev /usr/local/bin/createSparseGRM.R /usr/local/bin/

# Scripts from wzhou88/saige:1.5.1 use a pixi shebang; rewrite to plain Rscript
# since we've already set up all required libraries via LD_LIBRARY_PATH
RUN sed -i '1s|.*|#!/usr/bin/env Rscript|' \
    /usr/local/bin/step1_fitNULLGLMM.R \
    /usr/local/bin/step2_SPAtests.R \
    /usr/local/bin/step3_LDmat.R \
    /usr/local/bin/createSparseGRM.R

# Copy shared libraries from pixi env required by R packages (libiconv, libicu, libsuperlu,
# libstdc++ with CXXABI_1.3.15, etc.) — these are not available in Ubuntu 22.04 apt
COPY --from=dev /app/.pixi/envs/default/lib/ /opt/pixi-lib/

# Set up environment variables (THESE AREN'T TRANSLATED TO SINGULARITY!!!!)
ENV LANG=en_US.UTF-8 \
    LANGUAGE=en_US:en \
    LC_ALL=en_US.UTF-8 \
    EDITOR=nano \
    PATH="/usr/bin:/usr/local/bin:/opt/conda/bin:${PATH}" \
    PYTHONPATH="/app/manhattan-plot" \
    LD_LIBRARY_PATH="/opt/pixi-lib:/usr/local/lib/R/lib:/usr/lib/x86_64-linux-gnu:/usr/lib64:/usr/lib" \
    OMP_NUM_THREADS=1

USER root

# Create symbolic links for Python to ensure it's in the PATH
RUN ln -sf /opt/conda/bin/python /usr/bin/python && \
    ln -sf /opt/conda/bin/python3 /usr/bin/python3 && \
    ln -sf /opt/conda/bin/bgenix /usr/bin/bgenix && \
    echo "/opt/pixi-lib" > /etc/ld.so.conf.d/pixi.conf && \
    ldconfig

# Smoke test: every tool and Python package the pipeline uses must load (fails the build if not)
RUN python --version && Rscript --version && plink --version && plink2 --version \
    && (bgenix -help 2>&1 | grep -q bgenix) \
    && python -c "import numpy, pandas, scipy, matplotlib, seaborn, adjustText, dominate, neat_plots; from manhattan_plot import ManhattanPlot" \
    && Rscript -e "library(SAIGE)" \
    && createSparseGRM.R --help >/dev/null \
    && step1_fitNULLGLMM.R --help >/dev/null \
    && step2_SPAtests.R --help >/dev/null \
    && step3_LDmat.R --help >/dev/null \
    && ps --version

# Build (context is docker/):
#   docker build -t pennbiobank/saige:<version> docker/
