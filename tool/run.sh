#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 5 ]; then echo 'usage: run.sh contigs.fna depth.tsv bams out.tsv threads' >&2; exit 2; fi
D="$(cd "$(dirname "$0")" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ ! -x "$D/features" ]; then "$D/build.sh"; fi
exec python3 "$D/bin.py" "$@"
