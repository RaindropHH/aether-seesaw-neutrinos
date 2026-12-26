#!/bin/bash
# usage: b2_run.sh <number of processes>. Needs PRyMordial in ext/PRyMordial (see cosmology/README.md)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for n in 0 1; do for w in .02229 .02226 .02237; do for c in 0 2.47e-3 3.09e-3 5e-3; do echo "$c $w 0 $n"; done; done; done > out/b2_jobs
echo "0 .02229 .2 0" >> out/b2_jobs; echo "0 .02229 -.2 0" >> out/b2_jobs; echo "5e-2 .02229 0 0" >> out/b2_jobs; echo "0.095 .02229 0 0">>out/b2_jobs
xargs -P $1 -L1 ${PYTHON:-python} b1_bbn.py < out/b2_jobs > out/b2_bbn.jsonl 2> out/b2.err
