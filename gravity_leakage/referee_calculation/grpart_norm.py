import numpy as np
# GR part normalisation: L=(M^2/2)R -> <hh>=2 x (de Donder structure)/(M^2K^2); subtract the p-independent mass term xi^2<R1^2>/K^2
for l in open('grpart.out'):
    if not l.startswith('y='): continue
    q=l.replace('(',' ').replace(')',' ').split(); xi=float(q[1][3:]); vf=float(q[3]); sf=float(q[7]); xi=1/6 if abs(xi-.167)<1e-3 else xi; m=1.5e6*xi*xi
    print(q[0],q[1],'2(V-F)=%.5f theirs %s | 2(S-F-mass)=%.5f theirs %s | 2(S-V)=%.5f'%(2*vf,q[6].lstrip('b='),2*(sf-m),q[9],2*(sf-m-vf)))
