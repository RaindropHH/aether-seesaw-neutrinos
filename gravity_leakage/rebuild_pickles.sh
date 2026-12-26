#!/bin/bash
# Makes the small intermediate sympy pickles that are not kept in the repository. Usage: gravity_leakage/rebuild_pickles.sh
# Uses up to 8 processes; takes a few minutes. Set PYTHON to choose the interpreter.
set -e
PY=${PYTHON:-python}; cd "$(dirname "$0")"
( cd calc_physical && for a in S F V; do $PY matter.py $a & done; wait; $PY trace.py; $PY analytic.py; $PY integrals.py ) > /dev/null
( cd calc_covariant && $PY kernels.py && for m in v2 m2 e2; do $PY integrand.py $m & done; wait; $PY closed.py ) > /dev/null
ls calc_physical/*.pkl calc_covariant/*.pkl
