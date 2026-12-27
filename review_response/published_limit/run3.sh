#!/bin/bash
cd "$(dirname "$0")"; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=${PY:-python}
nice -n 10 $PY emdesign.py massless earlyfix 400 14; nice -n 10 $PY emdesign.py massless latefix 400 14
for w in earlyfix latefix; do for d in BKP BKP+lens+DES+Pth; do nice -n 10 $PY posts.py massless $w $d hor - 1500; done; nice -n 10 $PY emdesign2.py massless $w 140 14; done
