#!/bin/bash
cd "$(dirname "$0")"; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python}
nice -n 10 $PY emdesign.py massless late 400 14; nice -n 10 $PY emdesign.py massless early 400 14
nice -n 10 $PY emdesign.py mnu late 380 14; nice -n 10 $PY emdesign.py mnu early 380 14
