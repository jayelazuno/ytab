# YTAB Shiny app runtime.
#
# The image carries the environment only - R, Shiny, Bioconductor, Python and the aligner tools from
# environment.local.yml - and no YTAB code or data. The repository is bind-mounted at /opt/ytab when the container
# runs, so testers see their own clone (including the demo projects under output/) and pick up code fixes with
# `git pull` instead of a rebuild. Copying the code in as well would only shadow the mount and add ~800 MB.
#
#   docker run --rm -p 3838:3838 -v "$PWD:/opt/ytab" ghcr.io/jayelazuno/ytab-app:v0.3
#
# Built for linux/amd64: several Bioconductor and bioconda packages this environment needs have no linux-aarch64
# build, so Apple Silicon runs it under emulation (slower to start, fine for the interface).
FROM mambaorg/micromamba:1.5.10

LABEL org.opencontainers.image.title="YTAB Shiny app"
LABEL org.opencontainers.image.description="Yeast Transposon Analysis Browser Shiny runtime (environment only; mount the repository at /opt/ytab)"
LABEL org.opencontainers.image.source="https://github.com/jayelazuno/ytab"

USER root
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
      ca-certificates \
      fonts-dejavu-core \
      libcurl4-openssl-dev \
      libssl-dev \
      libxml2-dev \
      procps \
        chromium \
    && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER

# Only the environment file is copied, so editing YTAB code never invalidates this layer.
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.local.yml /tmp/ytab-environment.local.yml
# r-base depends on the conda-forge compiler toolchain, because R can build packages from source. A container
# never does that, so the toolchain is deleted once the environment exists: it cannot be left out of the
# specification without breaking r-base's dependencies. About 1 GB of gcc, headers, sysroot, static libraries
# and R help files that nothing here reads.
RUN micromamba create -y -f /tmp/ytab-environment.local.yml \
    && micromamba clean --all --yes \
    && ENV_DIR="$MAMBA_ROOT_PREFIX/envs/ytab-local" \
    && rm -rf "$ENV_DIR/x86_64-conda-linux-gnu" "$ENV_DIR/libexec" "$ENV_DIR/include" \
    && { find "$ENV_DIR" -name "*.a" -type f -delete || true; } \
    && { find "$ENV_DIR/lib/R" -type d \( -name html -o -name doc -o -name help \) -prune -exec rm -rf {} + || true; } \
    && { find "$ENV_DIR" -name __pycache__ -type d -prune -exec rm -rf {} + || true; } \
    && rm -rf "$MAMBA_ROOT_PREFIX/pkgs"

COPY --chown=$MAMBA_USER:$MAMBA_USER containers/app-entrypoint.sh /usr/local/bin/ytab-app
RUN chmod +x /usr/local/bin/ytab-app

WORKDIR /opt/ytab
ENV YTAB_DOCKER=1
ENV PYTHONUNBUFFERED=1
# `ytab figure` renders a plotly figure by driving a headless browser; chromote reads this to find one.
# Chromium's defaults work in this image, so no sandbox flags are set: if a stricter host ever needs them,
# chromote::set_chrome_args() is the way, not an environment variable, which chromote does not read.
ENV CHROMOTE_CHROME=/usr/bin/chromium
EXPOSE 3838

ENTRYPOINT ["/usr/local/bin/ytab-app"]
