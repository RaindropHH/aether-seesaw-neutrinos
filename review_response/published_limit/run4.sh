#!/bin/bash
cd "$(dirname "$0")"; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=${PY:-python}
for w in late early; do nice -n 10 $PY emdesign2.py mnu $w 140 14; done
nice -n 10 $PY emdesign.py massless mid 200 14
