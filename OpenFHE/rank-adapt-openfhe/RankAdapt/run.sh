#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
bench=./build-rankadapt/bin/examples/pke/rank-adapt-benchmark
if [[ ! -x "$bench" ]]; then echo "Build rank-adapt-benchmark first (see RankAdapt/README.md)." >&2; exit 1; fi
results="RankAdapt/results-$(date -u +%Y%m%dT%H%M%SZ)-$$"
mkdir -p "$results"
{
  date -u
  uname -a
  lscpu || cat /proc/cpuinfo
  free -h
  c++ --version
  cmake --version
  if [[ -e .git ]]; then
    git rev-parse HEAD
    git status --short
  else
    printf "Source folder has no Git metadata; record the downloaded branch/commit separately.\n"
  fi
  sha256sum openfhe-development/src/pke/examples/rank-adapt.h openfhe-development/src/pke/examples/rank-adapt-benchmark.cpp
} > "$results/environment.txt"
cp build-rankadapt/CMakeCache.txt "$results/CMakeCache.txt"
# Same n and scaling parameters for all rows. OpenMP is disabled at build time.
for depth in 0 2; do
  for rank in 2 4 8; do
    "$bench" --n 16384 --rank "$rank" --depth "$depth" --digits 1 \
      --setups 3 --trials 20 --warmup 3 \
      --csv "$results/n16384-r${rank}-d${depth}.csv" \
      2> "$results/n16384-r${rank}-d${depth}.log"
  done
done
python3 RankAdapt/summarize.py "$results"/n*.csv --out "$results/summary.csv"
printf 'Results saved to %s\n' "$results"
