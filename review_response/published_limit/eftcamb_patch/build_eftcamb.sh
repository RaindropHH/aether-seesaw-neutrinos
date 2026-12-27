#!/bin/bash
# builds the public EFTCAMB of commit $1's checkout with gfortran 11 (only flag changes: argument mismatch allowed, no -ffast-math)
cd "$1"; nice -n 10 make -j12 camb FFLAGS="-O3 -llapack -lblas -fopenmp -fmax-errors=4 -ffree-line-length-none -funroll-loops -cpp -ffpe-summary=none -march=native -fallow-argument-mismatch -fallow-invalid-boz -std=legacy -w"
