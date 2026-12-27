"""Effect of the energy-dependent logarithm on the atmospheric limit on delta and on E_LV (paper: 0.059 and 3.6 TeV)"""
import numpy as np
from scipy.optimize import brentq
from loop import ell
for E in(1e3,3e3,1e4,1.8e4): print('E=%.0e GeV: delta < %.3f'%(E,brentq(lambda d:4.6e-27*d*ell(E,d)/18.2-2.7e-28,.01,.3)))
f=lambda E:174*np.sqrt(8*np.pi**2/(.01*ell(E,.01))); E=3.6e3
for _ in range(20): E=f(E)
print('E_LV(delta=0.01) = %.2f TeV'%(E/1e3), ' ratio aligned/mass at 100 TeV: %.0f'%(2*1e5**2*.01*ell(1e5,.01)/(16*np.pi**2*174**2)))
