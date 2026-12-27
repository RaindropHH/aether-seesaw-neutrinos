#!/bin/bash
cd "$(dirname "$0")"; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY="nice -n 10 ${PY:-python}"
A="BKP:hor:-:0 Pth:hor:-:1"
$PY batch.py massless earlyfix 4500 $A Pth:eta0:-:0 > logs/b_earlyfix.log 2>&1 &
$PY batch.py massless latefix 4500 $A Pth:eta0:-:0 > logs/b_latefix.log 2>&1 &
$PY batch.py massless mid 4500 $A > logs/b_mid.log 2>&1 &
for w in late early; do $PY batch.py mnu $w 5000 BKP:hor:-:0 Pth:hor:-:1 > logs/b_mnu_$w.1.log 2>&1 & $PY batch.py mnu $w 5000 JLA:hor:-:1 JLA:gr:-:1 > logs/b_mnu_$w.2.log 2>&1 & $PY batch.py mnu $w 5000 BKP:gr:-:0 Pth:gr:-:1 > logs/b_mnu_$w.3.log 2>&1 & done
$PY t_direct.py massless late BKP+lens+DES+Pth 24 3 > t_direct_late.out 2>&1
$PY t_direct.py massless early BKP+lens+DES+Pth 24 3 > t_direct_early.out 2>&1
wait
