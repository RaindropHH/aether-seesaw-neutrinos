#!/bin/bash
# first make the copies and set the inputs:  for v in old BUT HZ; do for M in 2.4e18 2.4353e18; do mkdir -p ../rerun/${v}_$M/gl; cp -r ../../../gravity_leakage/. ../rerun/${v}_$M/gl/; ln -sfn ../../../../code ../rerun/${v}_$M/code; ln -sfn ../../../../cosmology ../rerun/${v}_$M/cosmology; done; done; python setup_rerun.py
# reruns transfer factors and all Lambda tables for each input set; 4 at a time
W=$(cd $(dirname $0)/..; pwd); export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; PY=${PY:-python}
run(){ cd $W/rerun/$1/gl; rm -f combined/transfer.npz; nice -n 10 $PY calc_hidden/rge.py > calc_hidden/rge.out 2>&1; nice -n 10 $PY fast_mode/tables_fm.py > fast_mode/tables_fm.out 2>&1; echo "$1 done $?"; }
export -f run; export W PY; ls $W/rerun | xargs -P 4 -I{} bash -c 'run {}'; echo ALLDONE
