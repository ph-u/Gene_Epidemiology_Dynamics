#!/usr/bin/env bash
# build.sh — compile the shared NFDS simulation core for both version-2 models.
#
#   bash build.sh [out_dir]          (default out_dir: <this folder>/lib)
#
# Produces
#   libnfds.<so|dylib>   plain C library, loaded by src_v2_julia/nfds.jl (ccall)
#   nfds_r.so            R extension (core + R glue), loaded by src_v2_r/nfds.r (dyn.load)
#
# Both are built from the SAME nfds_core.c, so the two models run identical code.
# Flags: -O3 (full optimisation) and -fno-math-errno (lets the compiler inline
# log/exp); no -march=native, so a library built in the Docker image runs on
# every farm node.  The R and Julia wrappers call this script automatically
# when a library is missing or older than its sources.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/lib}"
mkdir -p "$out"
cc="${CC:-cc}"
case "$(uname -s)" in Darwin) ext=dylib ;; *) ext=so ;; esac

# 1. Plain C library for Julia.
"$cc" -O3 -fno-math-errno -std=c11 -fPIC -shared \
      -o "$out/libnfds.$ext" "$here/nfds_core.c" -lm

# 2. R extension (needs R's headers; skipped with a note when R is absent).
if command -v R >/dev/null 2>&1; then
  tmp="$(mktemp -d)"
  cp "$here/nfds_core.c" "$here/nfds_core.h" "$here/nfds_r.c" "$tmp/"
  ( cd "$tmp" && PKG_CFLAGS="-O3 -fno-math-errno" R CMD SHLIB -o nfds_r.so nfds_r.c nfds_core.c >/dev/null )
  cp "$tmp/nfds_r.so" "$out/nfds_r.so"
  rm -rf "$tmp"
else
  echo "build.sh: R not found — R extension not built" >&2
fi
echo "built: $(ls "$out" | tr '\n' ' ')"
