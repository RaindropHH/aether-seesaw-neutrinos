#!/bin/bash
cd "$(dirname "$0")" && gcc -O3 -march=native -ffast-math -fno-finite-math-only -shared -fPIC -Wall -Wno-unused -o libnboltz.so nboltz.c -lm
