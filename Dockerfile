FROM python:3.15-slim AS basis

# set environment varibles
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1


FROM basis AS builder
COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /usr/local/bin/

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       build-essential \
       fasttree \
       libxml2 \
       mafft \
    && rm -rf /var/lib/apt/lists/*

ENV UV_PROJECT_ENVIRONMENT=/app \
    UV_PYTHON_DOWNLOADS=never \
    UV_LOCKED=1

WORKDIR /src

# Install dependencies only, before copying the source, so this (slow) layer
# is cached across source-only changes.
COPY pyproject.toml uv.lock ./
RUN uv sync --no-install-project --all-extras

# Install the project itself. --no-editable is required: /app is copied into
# the runtime image while /src is discarded, so the venv must be self-contained.
COPY . .
RUN uv sync --no-editable --all-extras


# The clustering tools come from bioconda, not Debian: Debian lags far behind (mmseqs 15, diamond
# 2.1.11) and bioconda has current builds for both platforms of the image (amd64, arm64). The
# versions are pinned here and in environment-conda.yml, so all profiles cluster identically.
FROM mambaorg/micromamba:2-debian13-slim AS tools
ARG MMSEQS_VERSION=20.ae60e
ARG DIAMOND_VERSION=2.2.9
# the image runs as a non-root user; only this stage, the runtime image does not inherit it
USER root
RUN micromamba create -y -p /opt/tools --override-channels -c conda-forge -c bioconda \
       "mmseqs2=${MMSEQS_VERSION}" "diamond=${DIAMOND_VERSION}" \
    && micromamba clean -afy


FROM basis AS runtime
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       fasttree \
       libxml2 \
       mafft \
       procps \
       time \
    && apt-get -y autoremove \
    && apt-get -y autoclean \
    && rm -rf /var/lib/apt/lists/*

COPY --from=tools /opt/tools /opt/tools
COPY --from=builder /app /app
# /opt/tools/bin last: it also holds the conda dependencies (e.g. gawk), which must not shadow the system tools
ENV PATH="/app/bin:$PATH:/opt/tools/bin"

RUN python -c "import FastOMA; print(FastOMA.__version__)" \
    && mmseqs version && diamond version