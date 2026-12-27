#!/bin/bash
cd "$(dirname "$0")"; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for w in late early; do nice -n 10 ${PY:-python} emdesign2.py massless $w 140 14; done
