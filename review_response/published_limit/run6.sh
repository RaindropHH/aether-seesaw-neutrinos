#!/bin/bash
cd "$(dirname "$0")"; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY="nice -n 10 ${PY:-python}"
for N in 30 60 120 250; do for m in mnu_late mnu_early massless_earlyfix massless_late_ massless_early_; do case $m in massless_*fix) S="${m}_BKP_hor ${m}_BKP+lens+DES+Pth_hor_desfull";; *) q=${m%_}; S="${q}_BKP_hor ${q}_BKP+lens+DES+Pth_hor_desfull ${q}_BKP+lens+DES+JLA_hor_desfull";; esac; echo $N $S; done; done | xargs -P 14 -L 1 sh -c 'N=$0; '"$PY"' simchains.py $N 300 "$@" > logs/sim_${1}_$N.out 2>&1'
