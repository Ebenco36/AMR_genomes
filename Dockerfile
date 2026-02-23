# syntax=docker/dockerfile:1.6

############################
# builder
############################
FROM condaforge/mambaforge:23.11.0-0 AS builder

ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    PATH=/opt/conda/bin:$PATH

RUN mamba config --set channel_priority strict

# Minimal OS tools for building environment + pip wheels
RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates \
      curl \
      wget \
      git \
      build-essential \
      procps \
      file \
      jq \
      rsync \
      pigz \
      parallel \
      unzip \
    && rm -rf /var/lib/apt/lists/*

COPY environment.yml /tmp/environment.yml
RUN mamba env create -f /tmp/environment.yml -n pipeline \
    && mamba clean -afy \
    && rm -rf /opt/conda/pkgs/*

COPY requirements.txt /tmp/requirements.txt
RUN /opt/conda/envs/pipeline/bin/python -m pip install --no-cache-dir -r /tmp/requirements.txt


############################
# runtime
############################
FROM debian:bullseye-slim AS runtime

ARG TARGETARCH
ARG UID=1000
ARG GID=1000

# BV-BRC CLI controls:
ARG BV_BRC_CLI_REPO="BV-BRC/BV-BRC-CLI"
ARG BV_BRC_CLI_VERSION=1.040
ARG REQUIRE_BVBRC_CLI=1

ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8

# Runtime OS deps + BV-BRC CLI deps (MUST be here)
RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates \
      curl \
      procps \
      tini \
      jq \
      rsync \
      pigz \
      parallel \
      openssh-client \
      libgomp1 \
      # BV-BRC install helpers
      gdebi-core \
      perl \
      # BV-BRC CLI Perl deps (fixes libanyevent-perl issue)
      libanyevent-perl \
      libwww-perl \
      liblwp-protocol-https-perl \
      libjson-perl \
      libtext-csv-perl \
      libdatetime-perl \
      libipc-run-perl \
      libterm-readkey-perl \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /opt/conda /opt/conda

ENV PATH="/opt/conda/envs/pipeline/bin:/usr/local/bin:/usr/bin:$PATH" \
    CONDA_DEFAULT_ENV="pipeline" \
    CONDA_PREFIX="/opt/conda/envs/pipeline"

# Install BV-BRC CLI (amd64 only, optional on arm64)
ARG TARGETARCH
ARG BV_BRC_CLI_REPO="BV-BRC/BV-BRC-CLI"
ARG BV_BRC_CLI_VERSION="1.040"
ARG REQUIRE_BVBRC_CLI=0

RUN set -eux; \
    if [ "${TARGETARCH}" = "amd64" ] && [ "${REQUIRE_BVBRC_CLI}" = "1" ]; then \
        api="https://api.github.com/repos/${BV_BRC_CLI_REPO}/releases/tags/${BV_BRC_CLI_VERSION}"; \
        echo "BV-BRC CLI: installing pinned version ${BV_BRC_CLI_VERSION}"; \
        deb_url="$(curl -fsSL "$api" | jq -r '.assets[] | select(.name|test("\\.deb$")) | .browser_download_url' | head -n 1)"; \
        if [ -z "$deb_url" ] || [ "$deb_url" = "null" ]; then \
            echo "BV-BRC CLI: no .deb asset found for tag ${BV_BRC_CLI_VERSION}"; \
            exit 1; \
        fi; \
        echo "Downloading: $deb_url"; \
        curl -fsSL -o /tmp/bvbrc-cli.deb "$deb_url"; \
        dpkg -i /tmp/bvbrc-cli.deb || true; \
        apt-get update; \
        apt-get install -y -f; \
        dpkg -i /tmp/bvbrc-cli.deb; \
        rm -f /tmp/bvbrc-cli.deb; \
        command -v p3-all-genomes; \
    else \
        echo "Skipping BV-BRC CLI installation on ${TARGETARCH} (REQUIRE_BVBRC_CLI=${REQUIRE_BVBRC_CLI})"; \
    fi

RUN groupadd -g ${GID} pipeline && useradd -m -u ${UID} -g ${GID} -s /bin/bash pipeline

WORKDIR /work
USER pipeline

ENTRYPOINT ["/usr/bin/tini","--"]
CMD ["snakemake","--version"]
