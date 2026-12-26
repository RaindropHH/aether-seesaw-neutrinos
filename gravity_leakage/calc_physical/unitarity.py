from strong3 import *
import numpy as np
M=2.4e18
def cm(cos,c1,c14,c2):
    # nearly centre-of-mass (P ~ 1e-9 k); total in units k^2/M^2 c2^.5 c14^-1.5
    th=mp.acos(mpf(cos)); return float(run([0,0,1],[mpf('1e-9'),0,-1],(th,0.3),c1,c14,c2)[4])
x,wt=np.polynomial.legendre.leggauss(8)
print('s-wave unitarity |a0|=M0/(32 pi)=1/2 -> k_sc (wave number) and w_sc=s0 k_sc, GeV')
for nm,c14,c2 in (('A',2e-7,2.8e-4),('B',2e-7,2.4e-3),('A, c14=1e-9',1e-9,2.8e-4),('A, c14=1e-11',1e-11,2.8e-4)):
    for lab,c1 in (('c1=1.01c14',1.01*c14),('c1=10c14',10*c14),('c1=c2',c2),('c1=0.1',.1),('c1->oo',1e4)):
        v=[cm(a,mpf(c1),mpf(c14),mpf(c2)) for a in x]; a0=0.5*float(np.dot(wt,v))
        k=M*np.sqrt(16*np.pi/abs(a0))*c14**.75*c2**-.25
        print(f'{nm:14s}{lab:11s} M0={a0:12.5g}  M0*(c1/c2)={a0*c1/c2:9.3g}  k_sc={k:9.3g}  w_sc={k*np.sqrt(c2/c14):9.3g}')
