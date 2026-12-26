"""Leading (linear) dependence on all four c_i with O(4) cut-off, by the independent homogenisation code (scalar xi=0, photon, fermion).
Also checks that vector-pole enhancement by 1/c14 is absent/present when c13 != 0."""
import numpy as np
from check_homog import angular
G=(1,1,1)
def A(c13,c14,c2,c1,n=300):
    r=angular((c1,c2,c13-c1,c14-c1),G,n); return r[0]-r[1],r[2]-r[1]
print('small-coupling, hierarchy scan: (c13,c14,c2,c1) -> A_H, A_f, and ratio to c14')
for c in [(0,1e-3,1e-3,1e-3),(0,1e-3,1e-2,1e-3),(0,1e-3,1e-1,1e-3),(0,1e-3,1e-1,1e-1),(1e-4,1e-3,1e-1,1e-3),(1e-3,1e-3,1e-1,1e-3),(1e-3,1e-3,1e-1,1e-1),(-1e-3,1e-3,1e-1,1e-1),
          (1e-3,1e-5,1e-1,1e-1),(1e-3,1e-5,1e-2,1e-1),(1e-3,1e-5,1e-1,1e-3)]:
    h,f=A(*c); print(c,f'{h:+.4e} {f:+.4e}   /c14: {h/c[1]:+.4f} {f/c[1]:+.4f}',f'  c13 part/c13: {(h-A(0,*c[1:])[0])/c[0]:+.3f} {(f-A(0,*c[1:])[1])/c[0]:+.3f}' if c[0] else '',flush=True)
