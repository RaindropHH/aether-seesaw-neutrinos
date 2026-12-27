PY=${PY:-python}
export OMP_NUM_THREADS=${2:-2}
nice -n 10 $PY n3_crossing.py $1 $3 > n3_crossing_$1$3.out 2>&1
