# PRyMordial with extra radiation; same settings as cosmology/fit_external/b1_bbn.py. order: c2 omega_b dNeff nacre
export OMP_NUM_THREADS=1; cd "$(dirname "$0")/../../cosmology/fit_external"
for d in 0 .094 .141; do for n in 0 1; do ${PY:-python} -B b1_bbn.py 2.47e-3 .02229 $d $n; done; done
