"""Check 9. k-dependent stability threshold: c2 k^2/c + 3 c2 a^2|Hdot| = a^2 W/M^2 maximised over a (frozen relics, gravity eliminated)."""
import numpy as np
from mini import *
a=np.geomspace(3e-6,1,1500); out=[]
for nm,m in (('A',mp_bench(.01,0.)),('B',mp_bench(.01,.1))):
    for k in (0,1e-4,2.26e-4,5e-4,1e-3,2e-3,3e-3,5e-3,1e-2,2e-2,5e-2,.1):
        c=3e-3
        for _ in range(6):
            C=Cosmo(m,c2=c,nq=24,xmax=30.); b=np.array([C.bg(x)[:3] for x in a]); q=3*a*a*b[:,2]/(k*k/C.c+3*a*a*b[:,1]); c=q.max()
        print(f'{nm} k={k:8.2e}/Mpc: c2_crit(k)={c:.4e}  worst z={1/a[q.argmax()]-1:7.1f}',flush=True)
# dependence on cosmology and T
for kw in (dict(),dict(wc=.115),dict(wc=.125),dict(h=.70),dict(Neff=3.0),dict(wb=.0228)):
    c=2.4e-3
    for _ in range(5): C=Cosmo(mp_bench(.01,.1),c2=c,**kw); c=max(C.ratio(x) for x in np.geomspace(1/600,1/120,400))
    print('B',kw,f'c2_crit={c:.4e}',flush=True)
