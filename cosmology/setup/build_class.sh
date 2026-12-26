#!/bin/bash
# usage: build_class.sh <class_dir>   : builds ./class, libclass.a and the classy wrapper in <class_dir>/build/lib.*
# Uses the python found first in PATH (or $PYTHON); it needs numpy, Cython, setuptools, PyYAML and the Python C headers.
set -e
PY=${PYTHON:-python}
cd "$1"
make -j${JOBS:-4} class libclass.a PYTHON=$PY
$PY setup.py build
ls -d build/lib*/
