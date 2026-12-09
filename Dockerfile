FROM rocker/r-ver:4.4.3@sha256:b3c4e97b910f1eda5411c17be7e20b6d76861259376b42cbdf2c9b9d68053f1b

ENV CRAN=https://p3m.dev/cran/__linux__/noble/2025-04-10 \
    TZ=Etc/UTC \
    OMP_NUM_THREADS=1 \
    OPENBLAS_NUM_THREADS=1 \
    MKL_NUM_THREADS=1
ARG QUARTO_VERSION=1.6.43
ARG NCPUS=2
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates curl git make g++ gfortran cmake pkg-config \
    libcurl4-openssl-dev libssl-dev libxml2-dev libgit2-dev \
    libcairo2-dev libfontconfig1-dev libfreetype6-dev libharfbuzz-dev \
    libfribidi-dev libpng-dev libjpeg-dev libtiff-dev libicu-dev \
    libglpk-dev libgsl-dev libnlopt-dev libudunits2-dev \
    libgdal-dev libgeos-dev libproj-dev libmagick++-dev \
    libblas-dev liblapack-dev libx11-dev libxt-dev libomp-dev \
    zlib1g-dev libbz2-dev liblzma-dev fonts-dejavu-core fonts-liberation \
    && rm -rf /var/lib/apt/lists/*
RUN curl -fL --retry 3 "https://github.com/quarto-dev/quarto-cli/releases/download/v${QUARTO_VERSION}/quarto-${QUARTO_VERSION}-linux-amd64.deb" -o /tmp/quarto.deb \
    && apt-get update && apt-get install -y --no-install-recommends /tmp/quarto.deb \
    && rm -f /tmp/quarto.deb && rm -rf /var/lib/apt/lists/*
RUN mkdir -p /opt/herg && printf '\noptions(repos = c(CRAN = Sys.getenv("CRAN")))\n' >> "$(R RHOME)/etc/Rprofile.site"
COPY environment/packages.txt environment/install_packages.R /opt/herg/

RUN Rscript /opt/herg/install_packages.R ${NCPUS}

COPY environment/snapshot_environment.R /opt/herg/

RUN Rscript /opt/herg/snapshot_environment.R

COPY environment/check_environment.R /opt/herg/
COPY R/shared/figure_style.R /opt/herg/figure_style.R

RUN Rscript /opt/herg/check_environment.R

RUN quarto --version \
    && dpkg-query -W > /opt/herg/system-packages.tsv

WORKDIR /project
CMD ["Rscript", "/opt/herg/check_environment.R"]
