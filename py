#!/bin/sh
# python wrapper keeping all caches inside this folder
D="$(cd "$(dirname "$0")" && pwd)"
export XDG_CACHE_HOME="$D/.cache" XDG_CONFIG_HOME="$D/.config" MPLCONFIGDIR="$D/.mpl" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
exec nice -n 15 "$D/venv/bin/python" "$@"
