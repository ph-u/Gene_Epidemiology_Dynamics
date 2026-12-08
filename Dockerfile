FROM mambaorg/micromamba:2.0.5
ARG MAMBA_DOCKERFILE_ACTIVATE=1
USER root

# ── System dependencies (via conda) ───────────────────────────────────────────
COPY env.yaml /tmp/env.yaml
RUN micromamba install -y -n base -f /tmp/env.yaml && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH

# ── BRREWABC (ABC-SMC engine of the R models v1 and v2_r) ─────────────────────
# Not on conda-forge; pinned to the commit both R models were developed with.
# Its R dependencies come from env.yaml, so nothing is compiled here.
RUN Rscript -e "remotes::install_github('GaelBn/BRREWABC@2dd5077', upgrade='never')" \
    && Rscript -e "library(BRREWABC); library(data.table)"

# ── Julia 1.11 ────────────────────────────────────────────────────────────────
# Installed directly from julialang.org to guarantee the pinned version.
# conda-forge's Julia package is typically one minor version behind.
ENV JULIA_VERSION=1.11.1
RUN curl -fsSL \
      "https://julialang-s3.julialang.org/bin/linux/x64/1.11/julia-${JULIA_VERSION}-linux-x86_64.tar.gz" \
    | tar xz -C /opt \
    && ln -s /opt/julia-${JULIA_VERSION}/bin/julia /usr/local/bin/julia \
    && julia --version

# ── Julia depot in a fixed, user-independent path ─────────────────────────────
# ROOT CAUSE OF THE SINGULARITY BUG:
# Docker builds run as root, so Pkg.instantiate() writes packages to /root/.julia/.
# Singularity runs containers as the HOST USER (e.g. ph17), so inside the container
# ~ resolves to that user's NFS home (/nfs/users/nfs_p/ph17) — not /root/.
# The host home has no Julia packages, so every `using` statement fails immediately.
#
# Fix: redirect the entire Julia depot to a fixed path that any user can read.
# JULIA_DEPOT_PATH is inherited by Singularity from the Docker ENV, so the same
# path is used at build time and at runtime regardless of who runs the container.
ENV JULIA_DEPOT_PATH=/opt/julia-depot

# ── Julia packages ────────────────────────────────────────────────────────────
# Instantiate from Project.toml so the exact versions from [compat] are locked.
# Precompiling here means zero compilation time at first run on the cluster.
# (2026-12-01) the Julia model moved from src/ to src_v2_julia/ (→ /src_j);
# Project.toml must sit in the same folder that --project points to.
COPY src_v2_julia/Project.toml /src_j/Project.toml
ENV JULIA_CPU_TARGET="generic"
RUN mkdir -p /opt/julia-depot && \
    julia --project=/src_j -e ' \
    using Pkg; \
    Pkg.instantiate(); \
    Pkg.precompile(); \
    println("Julia packages installed OK — depot: " * ENV["JULIA_DEPOT_PATH"]) \
    '

# ── Repository contents ───────────────────────────────────────────────────────
# All three model versions live side by side in one image:
#   /src_v1  baseline R model     (src_v1/*.1.r renamed to the names they source)
#   /src_r   expanded R model     (src_v2_r/)
#   /src_j   expanded Julia model (src_v2_julia/, default; holds run.sh)
#   /src_c   shared C simulation core used by BOTH v2 models (src_v2_c/)
COPY raw /raw
COPY src_v1/model.1.r /src_v1/model.r
COPY src_v1/setup.1.r /src_v1/setup.r
COPY src_v1/nfds.1.r  /src_v1/nfds.r
COPY src_v1/src.1.r   /src_v1/src.r
COPY src_v2_r /src_r
COPY src_v2_julia /src_j

# ── Shared C simulation core (2026-12-08) ─────────────────────────────────────
# src_v2_c/nfds_core.c holds the monthly simulation for v2_r AND v2_julia.
# build.sh compiles it twice: lib/libnfds.so (Julia, ccall) and lib/nfds_r.so
# (R, .Call), with -O3 and no -march=native so it runs on every farm node.
# Any library copied from a developer machine is removed first.
# NFDS_C_SRC tells nfds.jl and nfds.r where the core lives inside the image.
COPY src_v2_c /src_c
RUN rm -rf /src_c/lib && bash /src_c/build.sh /src_c/lib && ls -l /src_c/lib
ENV NFDS_C_SRC=/src_c
# /data is created empty; mount real data at run time, e.g.
#   docker run -v /host/data:/data gdyn bash /src_j/run.sh v2_julia 1
RUN mkdir -p /data

# Thread control: let the caller set JULIA_NUM_THREADS at runtime.
# OMP/BLAS flags prevent accidental over-subscription with BLAS threads.
ENV JULIA_NUM_THREADS=auto
ENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ENV PATH=/src_r:/src_j:${PATH}
WORKDIR /src_j

# Smoke test
CMD ["julia", "--version"]
# Build:  podman build --tag gdyn .
# Run:    podman run --rm -v $PWD/data:/data -e NFDS_THREADS=7 -w /src_j gdyn \
#           bash run.sh [v2_julia|v2_r|v1] <seed entry>
