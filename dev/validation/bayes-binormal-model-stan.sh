#!/bin/bash
# Stan as an independent MCMC beside the quadrature (report only): builds the model with CmdStan's command line and
# runs 4 chains of 25,000 draws (1,000 warm-up) per data set. The data come from bayes-binormal-model-stan.R "data";
# the draws are read by its "analyse" step. CmdStan runs on the host (it needs a C++ compiler, which the JASP Flatpak
# does not have); no R runs on the host.
#
# Usage, from the repository root: dev/validation/bayes-binormal-model-stan.sh <CmdStan folder> <work folder> [adapt delta]
# The default adapt delta is CmdStan's 0.8; a second run at 0.99 (in <work folder>, its own subfolder) checks whether
# the divergent transitions bias the quantiles.
set -euo pipefail
cmdstan=$(realpath "$1")
work=$(realpath "$2")
delta=${3:-0.8}
here=$(pwd)
if [ ! -x "$work/binormal" ]; then
  cp dev/validation/bayes-binormal-model-stan.stan "$work/binormal.stan"
  make -C "$cmdstan" "$work/binormal" > "$work/build.log" 2>&1
fi
for set in t10x10 t5x15 t15x15 t2x18 sep10x10; do
  for chain in 1 2 3 4; do
    [ -s "$work/$set-$chain.csv" ] && continue
    "$work/binormal" sample num_samples=25000 num_warmup=1000 adapt delta=$delta \
      data file="$work/$set.json" random seed=$((20261204 + chain)) id=$chain \
      output file="$work/$set-$chain.csv.tmp" refresh=0 > "$work/$set-$chain.log" 2>&1 &
  done
  wait
  for chain in 1 2 3 4; do
    [ -s "$work/$set-$chain.csv.tmp" ] && mv "$work/$set-$chain.csv.tmp" "$work/$set-$chain.csv"
  done
  echo "$set done"
done
cd "$here"
